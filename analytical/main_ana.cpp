// main_ana.cpp
// Cooper-Frye analytical integrator for d^3N/(dy pT dpT dphi)
// with shear, bulk, and diffusion delta-f corrections in Milne coordinates.
//
// Metric: g_{munu} = diag(1, -1, -1, -tau^2)
// All stored 4-vectors (u, p, V) and tensors (pi) are fully contravariant.
// dsigma_mu is covariant.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
  #include <omp.h>
#endif

#include "settings.h"
#include "surface.h"
#include "particle_system.h"
#include "tables.h"

// ============================================================
//  Config and grid helpers
// ============================================================

static double get_or(const Settings& cfg, const std::string& key, double def)
{ return cfg.has_key(key) ? cfg.get_double(key) : def; }
static int get_or(const Settings& cfg, const std::string& key, int def)
{ return cfg.has_key(key) ? cfg.get_int(key) : def; }
static bool get_or(const Settings& cfg, const std::string& key, bool def)
{ return cfg.has_key(key) ? cfg.get_bool(key) : def; }

// n uniformly spaced points from a to b inclusive (n >= 2).
static std::vector<double> linspace(double a, double b, int n)
{
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i) v[i] = a + (b - a) * double(i) / double(n - 1);
    return v;
}

// Trapezoid weights for a uniform grid.
static std::vector<double> trapezoid_weights(const std::vector<double>& grid)
{
    const double h = (grid.back() - grid.front()) / double(grid.size() - 1);
    std::vector<double> w(grid.size(), h);
    w.front() = w.back() = 0.5 * h;
    return w;
}

// ============================================================
//  Milne geometry
// ============================================================

/// Contravariant components of a 4-vector in (tau, x, y, eta).
struct Vec4 { double t, x, y, n; };

/// Independent components of a contravariant symmetric rank-2 tensor.
struct Sym4 { double tt, tx, ty, tn, xx, xy, xn, yy, yn, nn; };

// g_{munu} A^mu B^nu = At*Bt - Ax*Bx - Ay*By - tau^2 * An*Bn
static inline double dot_vv(double tau_sq, const Vec4& A, const Vec4& B)
{
    return A.t*B.t - A.x*B.x - A.y*B.y - tau_sq*A.n*B.n;
}

// p^mu dsigma_mu: one index up, one down, so no metric is needed.
static inline double dot_vc(const Vec4& p, const Vec4& dsig)
{
    return p.t*dsig.t + p.x*dsig.x + p.y*dsig.y + p.n*dsig.n;
}

// T^{munu} p_mu p_nu with p_mu = g_{mu alpha} p^alpha = (pt, -px, -py, -tau^2 pn).
static inline double contract_t2_pp(double tau_sq, const Sym4& T, const Vec4& p)
{
    const double tau4 = tau_sq * tau_sq;
    return   T.tt * p.t*p.t
           + T.xx * p.x*p.x
           + T.yy * p.y*p.y
           + tau4 * T.nn * p.n*p.n
           - 2.0 * T.tx * p.t*p.x
           - 2.0 * T.ty * p.t*p.y
           - 2.0 * tau_sq * T.tn * p.t*p.n
           + 2.0 * T.xy * p.x*p.y
           + 2.0 * tau_sq * T.xn * p.x*p.n
           + 2.0 * tau_sq * T.yn * p.y*p.n;
}

// Particle 4-momentum at a space-time rapidity eta_s, for particle rapidity y and
// d = eta_s - y:  p^tau = mT cosh(d),  p^eta = -mT sinh(d) / tau.
static inline Vec4 momentum_at(double d, double mT, double px, double py, double tau)
{
    return Vec4{mT * std::cosh(d), px, py, -mT * std::sinh(d) / tau};
}

// f_eq(x, sign):  sign = +1 fermions, -1 bosons,  x = (p.u - mu) / T
static inline double feq(double x, double sign)
{
    const double ex = std::exp(x);
    if (ex + sign <= 0.0) return 0.0;
    return 1.0 / (ex + sign);
}

// ============================================================
//  The species, the cell, and the delta-f options
// ============================================================

struct Species { int pid; double m, g, sign, B, S, Q; };

struct DeltaFOptions {
    bool shear = false, bulk = false, diff = false;
    bool normalize = false;          // clamp |delta_f| <= f0
    bool include_negative = false;   // keep p.dsigma < 0 contributions
};

/// One freeze-out cell as the integrand sees it, in GeV / fm units.
struct Cell {
    double tau, tau_sq;
    double T, E, P;                 // temperature, energy density, pressure
    double muB, muQ, muS;
    double Pi;                      // bulk pressure (0 unless bulk delta-f is on)
    Vec4 u, dsig;                   // flow (contravariant), surface element (covariant)
    Sym4 pi;                        // shear stress (contravariant)
    Vec4 VB, VQ, VS;                // diffusion currents (contravariant)
    // Grad delta-f coefficients at this cell's (T, mu), grad_coeffs.dat columns 0..13.
    // Left at zero outside the table's grid: no bulk/diffusion correction there.
    double A_T = 0, A_E = 0, A_b = 0, A_q = 0, A_s = 0;                           // bulk
    double A_V_bb = 0, A_V_bq = 0, A_V_bs = 0, A_V_qq = 0, A_V_qs = 0, A_V_ss = 0; // diffusion
    double A_q_b = 0, A_q_q = 0, A_q_s = 0;
};

// The coefficient table covers T in [0.1, 0.3] GeV and |mu| <= 2 GeV
// (the same guard as the sampler's df_bulk / df_diffusion).
static inline bool in_table_grid(double T, double muB, double muQ, double muS)
{
    return T >= 0.1 && T <= 0.3 &&
           std::abs(muB) <= 2.0 && std::abs(muQ) <= 2.0 && std::abs(muS) <= 2.0;
}

static std::vector<Cell> load_cells(const Surface& s, const Settings& cfg,
                                    const DeltaFOptions& df, const Table4D& table)
{
    const bool   force_T  = get_or(cfg, "force_temperature", false);
    const double forced_T = force_T ? get_or(cfg, "temperature", 0.0) : 0.0;
    if (force_T) std::cout << "force_temperature: T=" << forced_T << " GeV\n";

    std::vector<Cell> cells(s.npoints);
    for (int i = 0; i < s.npoints; ++i) {
        Cell& c = cells[i];
        c.tau = s.tau[i];
        c.tau_sq = c.tau * c.tau;
        c.T = force_T ? forced_T : s.T[i];
        c.E = s.E[i];
        c.P = s.P[i];
        c.muB = s.muB[i]; c.muS = s.muS[i]; c.muQ = s.muQ[i];
        c.Pi = df.bulk ? s.bulk[i] : 0.0;
        c.u    = {s.ut[i], s.ux[i], s.uy[i], s.ueta[i]};
        c.dsig = {s.dsigma_t[i], s.dsigma_x[i], s.dsigma_y[i], s.dsigma_eta[i]};
        c.pi   = {s.shv_tt[i], s.shv_tx[i], s.shv_ty[i], s.shv_teta[i],
                  s.shv_xx[i], s.shv_xy[i], s.shv_xeta[i],
                  s.shv_yy[i], s.shv_yeta[i], s.shv_etaeta[i]};
        c.VB = {s.diff_B0[i], s.diff_Bx[i], s.diff_By[i], s.diff_Beta[i]};
        c.VQ = {s.diff_Q0[i], s.diff_Qx[i], s.diff_Qy[i], s.diff_Qeta[i]};
        c.VS = {s.diff_S0[i], s.diff_Sx[i], s.diff_Sy[i], s.diff_Seta[i]};

        if (!in_table_grid(c.T, c.muB, c.muQ, c.muS)) continue;
        auto A = [&](int k) { return table.interpolate(c.muB, c.muQ, c.muS, c.T, k); };
        if (df.bulk) {
            c.A_T = A(0); c.A_E = A(1); c.A_b = A(2); c.A_q = A(3); c.A_s = A(4);
        }
        if (df.diff) {
            c.A_V_bb = A(5); c.A_V_bq = A(6); c.A_V_bs = A(7);
            c.A_V_qq = A(8); c.A_V_qs = A(9); c.A_V_ss = A(10);
            c.A_q_b  = A(11); c.A_q_q = A(12); c.A_q_s = A(13);
        }
    }
    return cells;
}

// ============================================================
//  Delta-f correction factors: delta_f = f0 * fbar * R
// ============================================================

// Shear: R = pi^{munu} p_mu p_nu / (2 T^2 (e+P))
static inline double deltaf_shear_factor(const Cell& c, const Vec4& p)
{
    return contract_t2_pp(c.tau_sq, c.pi, p) / (2.0 * c.T*c.T * (c.E + c.P));
}

// Bulk (Grad / 14-moment): R = Pi [ A_T m^2 + A_E E_p^2 + E_p (A_b b + A_q q + A_s s) ]
static inline double deltaf_bulk_factor(const Cell& c, const Species& sp, double E_p)
{
    return c.A_T * c.Pi * sp.m * sp.m
         + c.A_E * c.Pi * E_p * E_p
         + c.A_b * c.Pi * E_p * sp.B
         + c.A_q * c.Pi * E_p * sp.Q
         + c.A_s * c.Pi * E_p * sp.S;
}

// Diffusion: R = b (CV_b.p) + q (CV_q.p) + s (CV_s.p) + E_p (CQ.p),
// CV_a.p = sum_b A_{V,ab} (V_b.p),  CQ.p = sum_b A_{q,b} (V_b.p).
// V.p is the covariant Milne contraction, as in the sampler's df_diffusion (no extra sign).
static inline double deltaf_diffusion_factor(const Cell& c, const Species& sp, double E_p, const Vec4& p)
{
    const double vBp = dot_vv(c.tau_sq, c.VB, p);
    const double vQp = dot_vv(c.tau_sq, c.VQ, p);
    const double vSp = dot_vv(c.tau_sq, c.VS, p);

    const double CVb_p = c.A_V_bb*vBp + c.A_V_bq*vQp + c.A_V_bs*vSp;
    const double CVq_p = c.A_V_bq*vBp + c.A_V_qq*vQp + c.A_V_qs*vSp;
    const double CVs_p = c.A_V_bs*vBp + c.A_V_qs*vQp + c.A_V_ss*vSp;
    const double CQ_p  = c.A_q_b *vBp + c.A_q_q *vQp + c.A_q_s *vSp;

    return (sp.B*CVb_p + sp.Q*CVq_p + sp.S*CVs_p + E_p*CQ_p);
}

/// Phase-space density f0 + delta_f of species `sp` at momentum `p` in cell `c`,
/// clamped at zero.
static inline double distribution(const Cell& c, const Species& sp, const Vec4& p,
                                  const DeltaFOptions& df)
{
    const double p_dot_u = dot_vv(c.tau_sq, p, c.u);
    const double mu = sp.B*c.muB + sp.S*c.muS + sp.Q*c.muQ;
    if (p_dot_u <= mu) return 0.0;

    const double f0 = feq((p_dot_u - mu) / c.T, sp.sign);

    double R = 0.0;
    if (df.shear) R += deltaf_shear_factor(c, p);
    if (df.bulk)  R += deltaf_bulk_factor(c, sp, p_dot_u);
    if (df.diff)  R += deltaf_diffusion_factor(c, sp, p_dot_u, p);

    double deltaf = f0 * (1.0 - sp.sign * f0) * R;
    if (df.normalize) deltaf = std::clamp(deltaf, -f0, f0);
    const double f = f0 + deltaf;
    return (f > 0.0) ? f : 0.0;
}

// ============================================================
//  d^3N / (dy pT dpT dphi) on the (pT, phi) grid at rapidity y
// ============================================================
static std::vector<std::vector<double>> compute_dN_dy_pTdpT_dphi(
    const Surface& surface,
    const std::vector<Cell>& cells,
    const Species& sp,
    const DeltaFOptions& df,
    const Settings& cfg,
    double y,
    const std::vector<double>& pT_grid,
    const std::vector<double>& phi_grid)
{
    // dimension 2: boost-invariant cells, integrated over eta_s on a trapezoid grid;
    // dimension 3: each cell sits at its own surface.eta[i].
    const int dim = get_or(cfg, "dimension", 2);
    const std::vector<double> eta_grid = linspace(get_or(cfg, "eta_min", -5.0),
                                                  get_or(cfg, "eta_max", +5.0),
                                                  get_or(cfg, "n_eta_trap", 40) + 1);
    const std::vector<double> eta_w = trapezoid_weights(eta_grid);

    const double pref = sp.g / std::pow(2.0 * M_PI * HBARC, 3);

    std::vector<std::vector<double>> out(
        pT_grid.size(), std::vector<double>(phi_grid.size(), 0.0));

    const long long total = (long long)pT_grid.size() * (long long)phi_grid.size();
    const long long progress_step = get_or(cfg, "progress_step", 0) > 0
        ? get_or(cfg, "progress_step", 0) : std::max(1LL, total / 100);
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
            if (!df.include_negative && pdsig < 0.0) return 0.0;
            return pdsig * distribution(c, sp, p, df);
        };

        double sum = 0.0;
        for (int i = 0; i < surface.npoints; ++i) {
            if (dim == 3) sum += cooper_frye(cells[i], surface.eta[i]);
            else for (size_t k = 0; k < eta_grid.size(); ++k)
                sum += eta_w[k] * cooper_frye(cells[i], eta_grid[k]);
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
static void write_spatial_map(
    const Surface& surface,
    const std::vector<Cell>& cells,
    const Species& sp,
    const Settings& cfg,
    const std::vector<double>& pT_grid,
    const std::vector<double>& phi_grid,
    const std::string& outname)
{
    const double pref = sp.g / std::pow(2.0 * M_PI * HBARC, 3);

    const int n_w = get_or(cfg, "n_y", 81);
    if (n_w < 2) throw std::runtime_error("spatial_map needs n_y >= 2");
    const std::vector<double> w_grid = linspace(get_or(cfg, "y_min", -5.0),
                                                get_or(cfg, "y_max",  5.0), n_w);
    const std::vector<double> w_wt  = trapezoid_weights(w_grid);
    const std::vector<double> pT_wt = trapezoid_weights(pT_grid);
    const double dphi = 2.0 * M_PI / double(phi_grid.size());  // uniform periodic
    const DeltaFOptions equilibrium;

    std::vector<double> outward(surface.npoints, 0.0);
    std::vector<double> inward (surface.npoints, 0.0);

    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < surface.npoints; ++i) {
        const Cell& c = cells[i];
        double out_cell = 0.0, in_cell = 0.0;
        for (size_t ipt = 0; ipt < pT_grid.size(); ++ipt) {
            const double pT = pT_grid[ipt];
            const double mT = std::sqrt(sp.m * sp.m + pT * pT);
            for (size_t iph = 0; iph < phi_grid.size(); ++iph) {
                const double px = pT * std::cos(phi_grid[iph]);
                const double py = pT * std::sin(phi_grid[iph]);
                for (int k = 0; k < n_w; ++k) {
                    const Vec4 p = momentum_at(surface.eta[i] - w_grid[k], mT, px, py, c.tau);
                    const double pdsig = dot_vc(p, c.dsig);
                    // measure d^3p/p0 = pT dpT dphi dy
                    const double wgt = pref * pT * pT_wt[ipt] * dphi * w_wt[k]
                                     * distribution(c, sp, p, equilibrium);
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
    for (int i = 0; i < surface.npoints; ++i) {
        const Cell& c = cells[i];
        const Vec4& d = c.dsig;
        const double dS2 = d.t*d.t - d.x*d.x - d.y*d.y - d.n*d.n/c.tau_sq;
        const double mu  = sp.B*c.muB + sp.S*c.muS + sp.Q*c.muQ;
        const double den = outward[i] + inward[i];
        out << surface.x[i] << " " << surface.y[i] << " " << c.tau << " "
            << c.T << " " << mu << " " << dS2 << " "
            << outward[i] << " " << inward[i] << " " << outward[i] - inward[i] << " "
            << (den > 0.0 ? inward[i] / den : 0.0) << "\n";
        tot_out += outward[i];
        tot_in  += inward[i];
    }
    std::cout << "Wrote spatial map: " << outname << "  (" << surface.npoints << " cells)\n";
    std::cout << "Surface totals: outward=" << tot_out << "  inward=" << tot_in
              << "  net=" << (tot_out - tot_in)
              << "  inward/outward=" << (tot_out > 0.0 ? tot_in / tot_out : 0.0) << "\n";
}

// ============================================================
//  main
// ============================================================
int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " config.cfg\n";
        return 1;
    }

    Settings cfg(argv[1]);
    const std::string tables_path = cfg.get_string("tables_path");

    Surface surface(cfg.get_string("input_file"), cfg);
    surface.read_data();
    std::cout << "Surface loaded: npoints=" << surface.npoints << "\n";

    ParticleSystem ps;
    ps.read_particle_list(tables_path + "/pdg.dat");

    // --- species (default: pi+, 211) ---
    const int pid = get_or(cfg, "pid", 211);
    int ipart = -1;
    for (int i = 0; i < ps.nparticles; ++i)
        if (ps.pid[i] == pid) { ipart = i; break; }
    if (ipart < 0) throw std::runtime_error("PID " + std::to_string(pid) + " not found in pdg.dat");

    const Species sp{pid, ps.mass[ipart], ps.spin_degeneracy[ipart], ps.theta[ipart],
                     ps.baryon[ipart], ps.strange[ipart], ps.charge[ipart]};
    std::cout << "Particle PID=" << sp.pid
              << "  m=" << sp.m << "  g=" << sp.g << "  B=" << sp.B << "  S=" << sp.S << "  Q=" << sp.Q
              << "  sign=" << sp.sign << "\n";

    // --- delta-f options ---
    DeltaFOptions df;
    df.shear            = get_or(cfg, "delta_f_shear",     false);
    df.bulk             = get_or(cfg, "delta_f_bulk",      false);
    df.diff             = get_or(cfg, "delta_f_diffusion", false);
    df.normalize        = get_or(cfg, "normalize_deltaf",  false);
    df.include_negative = get_or(cfg, "include_negative",  false);
    std::cout << "dimension=" << get_or(cfg, "dimension", 2)
              << "  delta_f: shear=" << df.shear << "  bulk=" << df.bulk << "  diffusion=" << df.diff << "\n";

    // Grad coefficients for bulk and diffusion delta-f, interpolated once per cell.
    Table4D coeff_table;
    if (df.bulk || df.diff) coeff_table.load_from_file(tables_path + "/grad_coeffs.dat", 14);
    const std::vector<Cell> cells = load_cells(surface, cfg, df, coeff_table);

#ifdef _OPENMP
    const int nthreads = get_or(cfg, "omp_threads", 0);
    if (nthreads > 0) omp_set_num_threads(nthreads);
    std::cout << "OpenMP enabled. max_threads=" << omp_get_max_threads() << "\n";
#endif

    // --- momentum grid ---
    const std::vector<double> pT_grid = linspace(get_or(cfg, "pT_min", 0.0),
                                                 get_or(cfg, "pT_max", 3.0),
                                                 get_or(cfg, "n_pT", 60));
    const int n_phi = get_or(cfg, "n_phi", 48);
    std::vector<double> phi_grid(n_phi);
    for (int i = 0; i < n_phi; ++i)
        phi_grid[i] = 2.0 * M_PI * double(i) / double(n_phi);

    // --- spatial_map=true: write the per-cell inward/outward flux map and exit ---
    if (get_or(cfg, "spatial_map", false)) {
        const std::string mapname = cfg.has_key("output_file")
            ? cfg.get_string("output_file")
            : "spatial_map_pid" + std::to_string(pid) + ".dat";
        write_spatial_map(surface, cells, sp, cfg, pT_grid, phi_grid, mapname);
        return 0;
    }

    // --- rapidity slices ---
    // Default: one slice at "y", written to output_file. With y_scan=true, sweep
    // y_min..y_max over n_y points, one file per slice tagged "_y{+value}".
    const bool y_scan = get_or(cfg, "y_scan", false);
    std::vector<double> y_grid{get_or(cfg, "y", 0.0)};
    if (y_scan) {
        const int n_y = get_or(cfg, "n_y", 13);
        if (n_y < 2) throw std::runtime_error("y_scan needs n_y >= 2");
        y_grid = linspace(get_or(cfg, "y_min", -3.0), get_or(cfg, "y_max", 3.0), n_y);
    }

    const std::string outbase = cfg.has_key("output_file")
        ? cfg.get_string("output_file")
        : "dN_dy_pTdpT_dphi_pid" + std::to_string(pid) + ".dat";
    auto make_outname = [&](double yval) -> std::string {
        if (!y_scan) return outbase;
        std::ostringstream tag;
        tag << "_y" << std::showpos << std::fixed << std::setprecision(3) << yval;
        const auto dot = outbase.find_last_of('.');
        if (dot == std::string::npos) return outbase + tag.str();
        return outbase.substr(0, dot) + tag.str() + outbase.substr(dot);
    };

    for (size_t iy = 0; iy < y_grid.size(); ++iy) {
        const double y = y_grid[iy];
        std::cout << "=== y = " << y << "  (" << (iy + 1) << "/" << y_grid.size() << ") ===\n";

        const auto dN = compute_dN_dy_pTdpT_dphi(surface, cells, sp, df, cfg, y, pT_grid, phi_grid);

        const std::string outname = make_outname(y);
        std::ofstream out(outname);
        out << std::setprecision(16);
        out << "# pid " << pid << "  y " << y << "\n";
        out << "# columns: pT  phi  d3N_dy_pTdpT_dphi\n";
        for (size_t ipt = 0; ipt < pT_grid.size(); ++ipt) {
            for (size_t iph = 0; iph < phi_grid.size(); ++iph)
                out << pT_grid[ipt] << " " << phi_grid[iph] << " " << dN[ipt][iph] << "\n";
            out << "\n";
        }
        std::cout << "Wrote: " << outname << "\n";
    }
    return 0;
}
