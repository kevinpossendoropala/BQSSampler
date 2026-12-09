// The analytical Cooper-Frye code (analytical/): grids and weights, the
// contractions of geometry.h, and the spectrum of a single cell, which has a
// closed form.
#include <gtest/gtest.h>

#include <cmath>
#include <random>

#include "cooper_frye.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

AnaOptions options(const std::string& name, const std::string& text)
{
    const fs::path dir = fresh_dir(name);
    write_text(dir / "ana.cfg", text);
    return AnaOptions(Settings((dir / "ana.cfg").string()));
}

double fermi_bose(double x, double sign) { return 1.0 / (std::exp(x) + sign); }

}  // namespace

TEST(Analytical, Linspace)
{
    const std::vector<double> v = linspace(-1.0, 2.0, 7);
    ASSERT_EQ(v.size(), 7u);
    EXPECT_EQ(v.front(), -1.0);
    EXPECT_EQ(v.back(), 2.0);
    EXPECT_NEAR(v[3], 0.5, 1e-15);
}

TEST(Analytical, TrapezoidAndSimpsonWeights)
{
    // trapezoid: exact for linear functions; Simpson (odd number of points): exact for cubics
    const std::vector<double> g = linspace(0.0, 2.0, 9);
    const std::vector<double> wt = trapezoid_weights(g), ws = simpson_weights(g);
    double lin = 0.0, cub = 0.0, w_sum = 0.0;
    for (size_t i = 0; i < g.size(); ++i) {
        lin += wt[i] * (3.0 * g[i] - 1.0);
        cub += ws[i] * (g[i] * g[i] * g[i] - 2.0 * g[i]);
        w_sum += ws[i];
    }
    EXPECT_NEAR(lin, 4.0, 1e-14);
    EXPECT_NEAR(cub, 0.0, 1e-14);   // 16/4 - 4
    EXPECT_NEAR(w_sum, 2.0, 1e-14);
    // an even number of points falls back to the trapezoid
    const std::vector<double> g4 = linspace(0.0, 1.0, 4);
    EXPECT_EQ(simpson_weights(g4), trapezoid_weights(g4));
}

TEST(Analytical, ContractionsMatchTheMetric)
{
    // g_{munu} = diag(1, -1, -1, -g_nn); lowering with it and contracting by hand
    std::mt19937 rng(31);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    for (int n = 0; n < 100; ++n) {
        const double g_nn = 0.5 + 3.0 * (1 + d(rng));
        const double g[4] = {1.0, -1.0, -1.0, -g_nn};
        const Vec4 A{d(rng), d(rng), d(rng), d(rng)}, B{d(rng), d(rng), d(rng), d(rng)};
        const double a[4] = {A.t, A.x, A.y, A.n}, b[4] = {B.t, B.x, B.y, B.n};
        double upper = 0, mixed = 0, lower = 0;
        for (int m = 0; m < 4; ++m) {
            upper += g[m] * a[m] * b[m];
            mixed += a[m] * b[m];
            lower += a[m] * b[m] / g[m];
        }
        EXPECT_NEAR(dot_upper(g_nn, A, B), upper, 1e-14);
        EXPECT_NEAR(dot_mixed(A, B), mixed, 1e-14);
        EXPECT_NEAR(dot_lower(g_nn, A, B), lower, 1e-13);
        const Sym4 T{d(rng), d(rng), d(rng), d(rng), d(rng), d(rng), d(rng), d(rng), d(rng), d(rng)};
        const double t[4][4] = {{T.tt, T.tx, T.ty, T.tn}, {T.tx, T.xx, T.xy, T.xn},
                                {T.ty, T.xy, T.yy, T.yn}, {T.tn, T.xn, T.yn, T.nn}};
        double tpp = 0.0;
        for (int m = 0; m < 4; ++m)
            for (int k = 0; k < 4; ++k) tpp += t[m][k] * g[m] * a[m] * g[k] * a[k];
        EXPECT_NEAR(contract_pp(g_nn, T, A), tpp, 1e-12);
    }
}

TEST(Analytical, MomentumComponents)
{
    // on the mass shell in both coordinate systems; p^tau, p^eta at eta_s = y are (mT, 0)
    const double m = 0.494, px = 0.3, py = -0.7, mT = std::sqrt(m * m + px * px + py * py), tau = 2.2;
    const Vec4 pm = momentum_milne(0.4, mT, px, py, tau);
    EXPECT_NEAR(dot_upper(tau * tau, pm, pm), m * m, 1e-14);
    const Vec4 pc = momentum_cartesian(-0.8, mT, px, py);
    EXPECT_NEAR(dot_upper(1.0, pc, pc), m * m, 1e-14);
    const Vec4 p0 = momentum_milne(0.0, mT, px, py, tau);
    EXPECT_EQ(p0.t, mT);
    EXPECT_EQ(p0.n, 0.0);
}

TEST(Analytical, OneCellAtRest3D)
{
    // d^3N/(dy pT dpT dphi) = g/(2 pi hbar c)^3 V mT cosh(y - eta_s) f0(mT cosh(y - eta_s) / T)
    const AnaOptions opt = options("ana_cell3d",
        "dimension 3\npid 2212\npT_min 0\npT_max 2\nn_pT 11\nn_phi 4\ny 0.3\n");
    Cell c{};
    c.tau = 1.5; c.g_nn = c.tau * c.tau; c.eta = 0.1;
    c.T = 0.145; c.E = 0.4; c.P = 0.12;
    c.u = {1, 0, 0, 0};
    const double V = 3.7;
    c.dsig = {V, 0, 0, 0};
    c.dsig_envelope = V;
    const Species p{2212, 0, 0.938, 2, 1, 1, 0, 1, {}};
    const std::vector<Cell> cells = {c};
    const CooperFrye cf(cells, opt);
    const Spectrum s = cf.spectrum(p, 0.3);
    const double pref = p.g / std::pow(2.0 * M_PI * kHbarc, 3);
    for (size_t i = 0; i < opt.pT_grid.size(); ++i) {
        const double mT = std::sqrt(p.m * p.m + opt.pT_grid[i] * opt.pT_grid[i]);
        const double E = mT * std::cosh(0.3 - c.eta);
        const double exact = pref * V * E * fermi_bose(E / c.T, 1.0);
        for (size_t j = 0; j < opt.phi_grid.size(); ++j) {
            EXPECT_NEAR(s.pos[i][j] / exact, 1.0, 1e-13) << i << ' ' << j;
            EXPECT_EQ(s.neg[i][j], 0.0);
        }
    }
}

TEST(Analytical, OneCellAtRest2DIsTheTrapezoidOverEta)
{
    const AnaOptions opt = options("ana_cell2d",
        "dimension 2\npid 211\npT_min 0.1\npT_max 1.1\nn_pT 5\nn_phi 3\neta_min -2\neta_max 2\nn_eta_trap 8\n");
    Cell c{};
    c.tau = 1.0; c.g_nn = 1.0;
    c.T = 0.15; c.E = 0.4; c.P = 0.12;
    c.u = {1, 0, 0, 0};
    c.dsig = {2.0, 0, 0, 0};
    c.dsig_envelope = 2.0;
    const Species pi{211, 0, 0.138, 1, -1, 0, 0, 1, {}};
    const std::vector<Cell> cells = {c};
    const CooperFrye cf(cells, opt);
    const Spectrum s = cf.spectrum(pi, 0.0);
    const std::vector<double> w = trapezoid_weights(opt.eta_grid);
    const double pref = pi.g / std::pow(2.0 * M_PI * kHbarc, 3);
    for (size_t i = 0; i < opt.pT_grid.size(); ++i) {
        const double mT = std::sqrt(pi.m * pi.m + opt.pT_grid[i] * opt.pT_grid[i]);
        double sum = 0.0;
        for (size_t k = 0; k < opt.eta_grid.size(); ++k) {
            const double E = mT * std::cosh(opt.eta_grid[k]);
            sum += w[k] * 2.0 * E * fermi_bose(E / c.T, -1.0);
        }
        EXPECT_NEAR(s.pos[i][0] / (pref * sum), 1.0, 1e-13) << i;
    }
}

TEST(Analytical, YieldOfAConstantSpectrum)
{
    // dN/dy = int pT dpT dphi C = C pi pT_max^2 (Simpson is exact for pT), <pT> = 2/3 pT_max
    const AnaOptions opt = options("ana_yield", "pT_min 0\npT_max 2\nn_pT 21\nn_phi 8\n");
    const std::vector<Cell> none;
    const CooperFrye cf(none, opt);
    Spectrum s;
    s.pos.assign(21, std::vector<double>(8, 1.5));
    s.neg.assign(21, std::vector<double>(8, 0.5));
    const Yield y = cf.integrate(s);
    EXPECT_NEAR(y.dNdy_pos, 1.5 * M_PI * 4.0, 1e-12);
    EXPECT_NEAR(y.dNdy_neg, 0.5 * M_PI * 4.0, 1e-12);
    EXPECT_NEAR(y.mean_pT_pos, 4.0 / 3.0, 1e-13);
}

TEST(Analytical, OptionsAndOutputNames)
{
    const AnaOptions opt = options("ana_opts", "pids 211, -211 2212\noutput_file /tmp/x/run.dat\n");
    EXPECT_EQ(opt.pids, (std::vector<int>{211, -211, 2212}));
    EXPECT_EQ(opt.output_name("pid211"), "/tmp/x/run_pid211.dat");
    const AnaOptions noext = options("ana_opts2", "ana_output_file out\n");
    EXPECT_EQ(noext.output_name("yields"), "out_yields");
    EXPECT_THROW(options("ana_opts3", "coordinate_system cartesian\ndimension 2\n"), std::runtime_error);
}
