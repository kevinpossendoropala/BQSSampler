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
Spectrum CooperFrye::spectrum(const Species& sp, double y) const
{
    const std::vector<double>& pT_grid  = opt_.pT_grid;
    const std::vector<double>& phi_grid = opt_.phi_grid;
    // dimension 2: boost-invariant cells, integrated over eta_s on a trapezoid grid;
    // dimension 3: each cell sits at its own eta_s.
    const std::vector<double>& eta_grid = opt_.eta_grid;
    const std::vector<double> eta_w = trapezoid_weights(eta_grid);

    const double pref = sp.g / std::pow(2.0 * M_PI * HBARC, 3);

    Spectrum out;
    out.pos.assign(pT_grid.size(), std::vector<double>(phi_grid.size(), 0.0));
    out.neg = out.pos;

    const long long total = (long long)pT_grid.size() * (long long)phi_grid.size();
    const long long progress_step = opt_.progress_step > 0
        ? opt_.progress_step : std::max(1LL, total / 10);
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

        // |p.dsigma| f of a cell at space-time rapidity eta_s, added with weight w to
        // the positive or the negative part
        double pos = 0.0, neg = 0.0;
        auto add = [&](const Cell& c, double eta_s, double w) {
            const Vec4 p = momentum(c, eta_s, y, mT, px, py);
            const double pdsig = dot_mixed(p, c.dsig);
            const double gas = sp.gas_factor.empty() ? 1.0 : sp.gas_factor[c.index];
            const double v = w * (gas * (std::abs(pdsig) * distribution(c, sp, p, pdsig, opt_)));
            if (pdsig < 0.0) neg += v; else pos += v;
        };

        for (const Cell& c : cells_) {
            if (opt_.dimension == 3) add(c, c.eta, 1.0);
            else for (size_t k = 0; k < eta_grid.size(); ++k) add(c, eta_grid[k], eta_w[k]);
        }
        out.pos[ipt][iph] = pref * pos;
        out.neg[ipt][iph] = pref * neg;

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

Yield CooperFrye::integrate(const Spectrum& s) const
{
    // measure pT dpT dphi; phi is uniform and periodic
    const std::vector<double> pT_w = simpson_weights(opt_.pT_grid);
    const double dphi = 2.0 * M_PI / double(opt_.phi_grid.size());
    Yield yld;
    double pT_sum = 0.0;
    for (size_t ipt = 0; ipt < opt_.pT_grid.size(); ++ipt) {
        const double pT = opt_.pT_grid[ipt];
        for (size_t iph = 0; iph < opt_.phi_grid.size(); ++iph) {
            const double w = pT * pT_w[ipt] * dphi;
            yld.dNdy_pos += w * s.pos[ipt][iph];
            yld.dNdy_neg += w * s.neg[ipt][iph];
            pT_sum       += w * pT * s.pos[ipt][iph];
        }
    }
    if (yld.dNdy_pos > 0.0) yld.mean_pT_pos = pT_sum / yld.dNdy_pos;
    return yld;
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
                    const Vec4 p = momentum(c, c.eta, w_grid[k], mT, px, py);
                    const double pdsig = dot_mixed(p, c.dsig);
                    // measure d^3p/p0 = pT dpT dphi dy
                    const double wgt = pref * pT * pT_wt[ipt] * dphi * w_wt[k]
                                     * distribution(c, sp, p, pdsig, opt_, false);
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
        const double dS2 = dot_lower(c.g_nn, d, d);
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
