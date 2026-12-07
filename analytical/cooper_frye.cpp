#include "cooper_frye.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#include "globals.h"

// ============================================================
//  d^3N / (dy pT dpT dphi) on the (pT, phi) grid at rapidity y
// ============================================================
std::vector<std::vector<double>> CooperFrye::spectrum(const Species& sp, double y) const
{
    const std::vector<double>& pT_grid  = opt_.pT_grid;
    const std::vector<double>& phi_grid = opt_.phi_grid;
    // dimension 2: boost-invariant cells, integrated over eta_s on a trapezoid grid;
    // dimension 3: each cell sits at its own eta_s.
    const std::vector<double>& eta_grid = opt_.eta_grid;
    const std::vector<double> eta_w = trapezoid_weights(eta_grid);

    const double pref = sp.g / std::pow(2.0 * M_PI * HBARC, 3);

    std::vector<std::vector<double>> out(
        pT_grid.size(), std::vector<double>(phi_grid.size(), 0.0));

    const long long total = (long long)pT_grid.size() * (long long)phi_grid.size();
    const long long progress_step = opt_.progress_step > 0
        ? opt_.progress_step : std::max(1LL, total / 100);
    std::atomic<long long> done{0};
    const auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel for collapse(2) schedule(dynamic, 1)
    for (int ipt = 0; ipt < (int)pT_grid.size(); ++ipt) {
    for (int iph = 0; iph < (int)phi_grid.size(); ++iph) {

        const double pT  = pT_grid[ipt];
        const double mT  = std::sqrt(sp.m*sp.m + pT*pT);
        const double phi = phi_grid[iph];
        const double px  = pT * std::cos(phi);
        const double py  = pT * std::sin(phi);

        // p.dsigma * f for a cell at space-time rapidity eta_s
        auto cooper_frye = [&](const Cell& c, double eta_s) -> double {
            const Vec4 p = momentum_at(eta_s - y, mT, px, py, c.tau);
            const double pdsig = dot_vc(p, c.dsig);
            if (!opt_.include_negative && pdsig < 0.0) return 0.0;
            return pdsig * distribution(c, sp, p, opt_);
        };

        double sum = 0.0;
        for (const Cell& c : cells_) {
            if (opt_.dimension == 3) sum += cooper_frye(c, c.eta);
            else for (size_t k = 0; k < eta_grid.size(); ++k)
                sum += eta_w[k] * cooper_frye(c, eta_grid[k]);
        }
        out[ipt][iph] = pref * sum;

        const long long n = ++done;
        if (n == total || n % progress_step == 0) {
            const double sec = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
            #pragma omp critical(progress)
            std::cout << std::fixed << std::setprecision(2)
                      << "Progress: " << 100.0*n/total << "%  (" << n << "/" << total
                      << ")  elapsed " << sec << " s" << std::endl;
        }
    }}

    return out;
}

// ============================================================
//  Spatial (x,y) map of inward/outward Cooper-Frye flux per cell
//
//  For each cell, integrate p.dSigma * f0 over the full particle momentum
//  (pT, phi, and particle rapidity on the y_min..y_max, n_y grid), split into the
//  outward (p.dSigma > 0) and inward (< 0) parts. Equilibrium f0 only.
//
//  Output (one row per cell):
//    x  y  tau  T  mu  dSigma.dSigma  outward  inward  net  neg_fraction
//  where dSigma.dSigma = g^{munu} dSigma_mu dSigma_nu (< 0 => spacelike normal, the
//  geometric precondition for negative contributions), net = outward - inward,
//  neg_fraction = inward / (outward + inward).
// ============================================================
void CooperFrye::write_flux_map(const Species& sp, const std::string& outname) const
{
    const std::vector<double>& pT_grid  = opt_.pT_grid;
    const std::vector<double>& phi_grid = opt_.phi_grid;
    const std::vector<double>& w_grid   = opt_.map_y_grid;
    const int n_w = (int)w_grid.size();
    const int ncells = (int)cells_.size();

    const double pref = sp.g / std::pow(2.0 * M_PI * HBARC, 3);

    const std::vector<double> w_wt  = trapezoid_weights(w_grid);
    const std::vector<double> pT_wt = trapezoid_weights(pT_grid);
    const double dphi = 2.0 * M_PI / double(phi_grid.size());  // uniform periodic

    std::vector<double> outward(ncells, 0.0);
    std::vector<double> inward (ncells, 0.0);

    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < ncells; ++i) {
        const Cell& c = cells_[i];
        double out_cell = 0.0, in_cell = 0.0;
        for (size_t ipt = 0; ipt < pT_grid.size(); ++ipt) {
            const double pT = pT_grid[ipt];
            const double mT = std::sqrt(sp.m * sp.m + pT * pT);
            for (size_t iph = 0; iph < phi_grid.size(); ++iph) {
                const double px = pT * std::cos(phi_grid[iph]);
                const double py = pT * std::sin(phi_grid[iph]);
                for (int k = 0; k < n_w; ++k) {
                    const Vec4 p = momentum_at(c.eta - w_grid[k], mT, px, py, c.tau);
                    const double pdsig = dot_vc(p, c.dsig);
                    // measure d^3p/p0 = pT dpT dphi dy
                    const double wgt = pref * pT * pT_wt[ipt] * dphi * w_wt[k]
                                     * distribution(c, sp, p, opt_, false);
                    if (pdsig > 0.0) out_cell += wgt * pdsig;
                    else             in_cell  += wgt * (-pdsig);
                }
            }
        }
        outward[i] = out_cell;
        inward[i]  = in_cell;
    }

    std::ofstream out(outname);
    out << std::setprecision(16);
    out << "# spatial inward/outward Cooper-Frye flux map (equilibrium f0 only)\n";
    out << "# columns: x y tau T mu dSigma.dSigma outward inward net neg_fraction\n";
    double tot_out = 0.0, tot_in = 0.0;
    for (int i = 0; i < ncells; ++i) {
        const Cell& c = cells_[i];
        const Vec4& d = c.dsig;
        const double dS2 = d.t*d.t - d.x*d.x - d.y*d.y - d.n*d.n/c.tau_sq;
        const double mu  = sp.B*c.muB + sp.S*c.muS + sp.Q*c.muQ;
        const double den = outward[i] + inward[i];
        out << c.x << " " << c.y << " " << c.tau << " "
            << c.T << " " << mu << " " << dS2 << " "
            << outward[i] << " " << inward[i] << " " << outward[i] - inward[i] << " "
            << (den > 0.0 ? inward[i] / den : 0.0) << "\n";
        tot_out += outward[i];
        tot_in  += inward[i];
    }
    std::cout << "Wrote spatial map: " << outname << "  (" << ncells << " cells)\n";
    std::cout << "Surface totals: outward=" << tot_out << "  inward=" << tot_in
              << "  net=" << (tot_out - tot_in)
              << "  inward/outward=" << (tot_out > 0.0 ? tot_in / tot_out : 0.0) << "\n";
}
