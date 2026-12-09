// delta-f: the sampler's version (include/deltaf_corrections.h, written in the
// local rest frame) against the analytical code's (analytical/distribution.h,
// written covariantly). The two are independent implementations of the same
// formulas, so for a shear tensor and diffusion currents orthogonal to u (and a
// traceless shear tensor) they agree to round-off at any momentum.
#include <gtest/gtest.h>

#include <cmath>
#include <random>

#include "deltaf_corrections.h"
#include "distribution.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

using V4 = std::array<double, 4>;

struct CellSetup {
    std::string coord;
    double tau, g_nn;
    double T, muB, muQ, muS, E, P, Pi;
    V4 u;
    double pi[4][4];        // contravariant
    V4 V[3];                // B, S, Q contravariant
};

CellSetup random_setup(std::mt19937& rng, const std::string& coord, bool traceless = true)
{
    std::uniform_real_distribution<double> d(-1.0, 1.0), t(0.6, 3.0);
    CellSetup s;
    s.coord = coord;
    s.tau = t(rng);
    s.g_nn = coord == "hyperbolic" ? s.tau * s.tau : 1.0;
    s.u = {0.0, 0.8 * d(rng), 0.8 * d(rng), 0.6 * d(rng) / std::sqrt(s.g_nn)};
    s.u[0] = std::sqrt(1.0 + s.u[1] * s.u[1] + s.u[2] * s.u[2] + s.g_nn * s.u[3] * s.u[3]);
    s.T = 0.12 + 0.15 * (0.5 + 0.5 * d(rng));
    s.muB = 0.6 * d(rng); s.muQ = 0.05 * d(rng); s.muS = 0.2 * d(rng);
    s.E = 0.4 + 0.3 * (1 + d(rng)); s.P = s.E / 3.2; s.Pi = -0.02 * (1 + d(rng));
    // tensors built from the rest-frame basis of the sampler's LRF (whose
    // orthonormality lrf_test checks)
    const LRF l(coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
    const V4 e[3] = {{l.xt, l.xx, l.xy, l.xeta}, {0.0, l.yx, l.yy, 0.0}, {l.zt, 0.0, 0.0, l.zeta}};
    double P[3][3];
    P[0][0] = 0.05 * d(rng); P[1][1] = 0.05 * d(rng);
    P[2][2] = traceless ? -(P[0][0] + P[1][1]) : 0.05 * d(rng);
    P[0][1] = P[1][0] = 0.03 * d(rng); P[0][2] = P[2][0] = 0.03 * d(rng); P[1][2] = P[2][1] = 0.03 * d(rng);
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu) {
            s.pi[mu][nu] = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) s.pi[mu][nu] += P[a][b] * e[a][mu] * e[b][nu];
        }
    for (int c = 0; c < 3; ++c) {
        const double v[3] = {0.01 * d(rng), 0.01 * d(rng), 0.01 * d(rng)};
        s.V[c] = {0, 0, 0, 0};
        for (int mu = 0; mu < 4; ++mu)
            for (int a = 0; a < 3; ++a) s.V[c][mu] += v[a] * e[a][mu];
    }
    return s;
}

Cell analytical_cell(const CellSetup& s, const DeltaFCoefficients& coeffs)
{
    Cell c{};
    c.tau = s.tau; c.g_nn = s.g_nn;
    c.T = s.T; c.E = s.E; c.P = s.P;
    c.muB = s.muB; c.muQ = s.muQ; c.muS = s.muS;
    c.Pi = s.Pi;
    c.u = {s.u[0], s.u[1], s.u[2], s.u[3]};
    c.pi = {s.pi[0][0], s.pi[0][1], s.pi[0][2], s.pi[0][3], s.pi[1][1], s.pi[1][2], s.pi[1][3],
            s.pi[2][2], s.pi[2][3], s.pi[3][3]};
    c.VB = {s.V[0][0], s.V[0][1], s.V[0][2], s.V[0][3]};
    c.VS = {s.V[1][0], s.V[1][1], s.V[1][2], s.V[1][3]};
    c.VQ = {s.V[2][0], s.V[2][1], s.V[2][2], s.V[2][3]};
    c.grad_bulk = coeffs.grad_bulk(s.T, s.muB, s.muQ, s.muS);
    if (coeffs.bulk_is_ce()) c.ce_bulk = coeffs.ce_bulk(s.T, s.muB, s.muQ, s.muS);
    c.grad_diffusion = coeffs.diffusion(s.T, s.muB, s.muQ, s.muS);
    return c;
}

ThermalParams thermal(const CellSetup& s, const Species& sp)
{
    ThermalParams p{};
    p.T = s.T;
    p.alphaB = s.muB / s.T; p.alphaQ = s.muQ / s.T; p.alphaS = s.muS / s.T;
    p.mbar = sp.m / s.T;
    p.baryon = sp.B; p.strange = sp.S; p.charge = sp.Q;
    p.sign = sp.sign;
    p.spin_degeneracy = sp.g;
    return p;
}

DeltaFCoefficients load_coeffs(const std::string& name, const std::string& form)
{
    const fs::path dir = fresh_dir(name);
    make_tables(dir / "tables");
    write_text(dir / "c.cfg", "delta_f_bulk_form " + form + "\n");
    DeltaFCoefficients c;
    c.load(Settings((dir / "c.cfg").string()), (dir / "tables").string());
    return c;
}

// proton, antiproton, K-, pi+, Omega-: every sign of B, S, Q and both statistics
const Species kSpecies[] = {
    {2212, 0, 0.938, 2, 1, 1, 0, 1, {}},   {-2212, 0, 0.938, 2, 1, -1, 0, -1, {}},
    {-321, 0, 0.494, 1, -1, 0, -1, -1, {}}, {211, 0, 0.138, 1, -1, 0, 0, 1, {}},
    {3334, 0, 1.672, 4, 1, 1, -3, -1, {}},
};

struct Momenta {
    double lrf[4];
    Vec4 lab;
};

Momenta random_momentum(std::mt19937& rng, const CellSetup& s, double m, LRF& l)
{
    std::uniform_real_distribution<double> pm(-2.5, 2.5);
    Momenta k;
    k.lrf[1] = pm(rng); k.lrf[2] = pm(rng); k.lrf[3] = pm(rng);
    k.lrf[0] = std::sqrt(m * m + k.lrf[1] * k.lrf[1] + k.lrf[2] * k.lrf[2] + k.lrf[3] * k.lrf[3]);
    l.boost_momentum_to_lab(s.tau * s.tau, k.lrf);
    k.lab = {l.pLab_tau, l.pLab_x, l.pLab_y, l.pLab_eta};
    return k;
}

/// |a - b| relative to the larger of the two (absolute below 1e-300)
double rel(double a, double b)
{
    const double scale = std::max({std::abs(a), std::abs(b), 1e-300});
    return std::abs(a - b) / scale;
}

class DeltaF : public ::testing::TestWithParam<std::string> {};

}  // namespace

TEST_P(DeltaF, ShearAgreesWithTheCovariantForm)
{
    const DeltaFCoefficients coeffs = load_coeffs("df_shear", "grad");
    std::mt19937 rng(21);
    for (int n = 0; n < 200; ++n) {
        const CellSetup s = random_setup(rng, GetParam());
        const Cell c = analytical_cell(s, coeffs);
        LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
        for (const Species& sp : kSpecies) {
            const Momenta k = random_momentum(rng, s, sp.m, l);
            const double sampler = df_shear(l, s.tau * s.tau, k.lrf, s.T, s.E, 0.0, s.P, s.pi[0][0], s.pi[0][1],
                                            s.pi[0][2], s.pi[0][3], s.pi[1][1], s.pi[1][2], s.pi[1][3],
                                            s.pi[2][2], s.pi[2][3], s.pi[3][3]);
            const double covariant = deltaf_shear_factor(c, k.lab);
            EXPECT_LT(rel(sampler, covariant), 1e-10) << sampler << " vs " << covariant;
        }
    }
}

TEST_P(DeltaF, BulkAgreesWithTheCovariantForm)
{
    for (const char* form : {"grad", "ce"}) {
        const DeltaFCoefficients coeffs = load_coeffs(std::string("df_bulk_") + form, form);
        std::mt19937 rng(22);
        for (int n = 0; n < 200; ++n) {
            const CellSetup s = random_setup(rng, GetParam());
            const Cell c = analytical_cell(s, coeffs);
            LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
            for (const Species& sp : kSpecies) {
                const Momenta k = random_momentum(rng, s, sp.m, l);
                const ThermalParams tp = thermal(s, sp);
                const double E_p = dot_upper(c.g_nn, k.lab, c.u);   // u.p, covariantly
                const double sampler = coeffs.bulk_is_ce() ? df_bulk_ce(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi)
                                                           : df_bulk(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi);
                const double covariant = coeffs.bulk_is_ce() ? deltaf_bulk_ce_factor(c, sp, E_p)
                                                             : deltaf_bulk_grad_factor(c, sp, E_p);
                EXPECT_LT(rel(sampler, covariant), 1e-10) << form << ' ' << sp.pid;
            }
        }
    }
}

TEST_P(DeltaF, DiffusionAgreesWithTheCovariantForm)
{
    const DeltaFCoefficients coeffs = load_coeffs("df_diffusion", "grad");
    std::mt19937 rng(23);
    for (int n = 0; n < 200; ++n) {
        const CellSetup s = random_setup(rng, GetParam());
        const Cell c = analytical_cell(s, coeffs);
        LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
        for (const Species& sp : kSpecies) {
            const Momenta k = random_momentum(rng, s, sp.m, l);
            const ThermalParams tp = thermal(s, sp);
            const double sampler = df_diffusion(l, coeffs, k.lrf, s.tau * s.tau, s.E, s.T, tp,
                                                s.V[0][0], s.V[0][1], s.V[0][2], s.V[0][3],
                                                s.V[1][0], s.V[1][1], s.V[1][2], s.V[1][3],
                                                s.V[2][0], s.V[2][1], s.V[2][2], s.V[2][3]);
            const double E_p = dot_upper(c.g_nn, k.lab, c.u);
            const double covariant = deltaf_diffusion_factor(c, sp, E_p, k.lab);
            EXPECT_LT(rel(sampler, covariant), 1e-10) << sp.pid << ' ' << sampler << ' ' << covariant;
        }
    }
}

TEST_P(DeltaF, NoBulkOrDiffusionOutsideTheTable)
{
    const DeltaFCoefficients coeffs = load_coeffs("df_outside", "grad");
    std::mt19937 rng(24);
    CellSetup s = random_setup(rng, GetParam());
    s.T = 0.095;   // below the table
    LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
    const Species& sp = kSpecies[0];
    const Momenta k = random_momentum(rng, s, sp.m, l);
    const ThermalParams tp = thermal(s, sp);
    EXPECT_EQ(df_bulk(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi), 0.0);
    EXPECT_EQ(df_bulk_ce(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi), 0.0);
    EXPECT_EQ(df_diffusion(l, coeffs, k.lrf, s.tau * s.tau, s.E, s.T, tp, s.V[0][0], s.V[0][1], s.V[0][2],
                           s.V[0][3], s.V[1][0], s.V[1][1], s.V[1][2], s.V[1][3], s.V[2][0], s.V[2][1],
                           s.V[2][2], s.V[2][3]),
              0.0);
}

TEST_P(DeltaF, NoBulkOrDiffusionNextToNaNPoints)
{
    // tables with NaN at muQ = +2: at muQ > 0 the coefficients interpolate to NaN, and
    // the corrections are 0, never NaN
    const fs::path dir = fresh_dir("df_nan");
    make_tables(dir / "tables");
    write_tables_with_nan(dir / "tables");
    std::mt19937 rng(27);
    for (const char* form : {"grad", "ce"}) {
        write_text(dir / "c.cfg", std::string("delta_f_bulk_form ") + form + "\n");
        DeltaFCoefficients coeffs;
        coeffs.load(Settings((dir / "c.cfg").string()), (dir / "tables").string());
        CellSetup s = random_setup(rng, GetParam());
        for (double muQ : {-0.05, 0.05}) {
            s.muQ = muQ;
            LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
            const Species& sp = kSpecies[0];
            const Momenta k = random_momentum(rng, s, sp.m, l);
            const ThermalParams tp = thermal(s, sp);
            const double bulk = coeffs.bulk_is_ce() ? df_bulk_ce(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi)
                                                    : df_bulk(coeffs, s.T, k.lrf[0], sp.m, tp, s.Pi);
            const double diff = df_diffusion(l, coeffs, k.lrf, s.tau * s.tau, s.E, s.T, tp, s.V[0][0], s.V[0][1],
                                             s.V[0][2], s.V[0][3], s.V[1][0], s.V[1][1], s.V[1][2], s.V[1][3],
                                             s.V[2][0], s.V[2][1], s.V[2][2], s.V[2][3]);
            EXPECT_TRUE(std::isfinite(bulk)) << form << " muQ " << muQ;
            EXPECT_TRUE(std::isfinite(diff)) << form << " muQ " << muQ;
            if (muQ > 0) {
                EXPECT_EQ(bulk, 0.0) << form;
                EXPECT_EQ(diff, 0.0) << form;
            } else {
                EXPECT_NE(bulk, 0.0) << form;
                EXPECT_NE(diff, 0.0) << form;
            }
        }
    }
}

TEST_P(DeltaF, CorrectionsAddTheSwitchedOnTerms)
{
    const fs::path dir = fresh_dir("df_sum");
    make_tables(dir / "tables");
    std::mt19937 rng(25);
    const CellSetup s = random_setup(rng, GetParam());
    const Species& sp = kSpecies[0];
    DissipativeParams dp{};
    dp.shv_tt = s.pi[0][0]; dp.shv_tx = s.pi[0][1]; dp.shv_ty = s.pi[0][2]; dp.shv_teta = s.pi[0][3];
    dp.shv_xx = s.pi[1][1]; dp.shv_xy = s.pi[1][2]; dp.shv_xeta = s.pi[1][3];
    dp.shv_yy = s.pi[2][2]; dp.shv_yeta = s.pi[2][3]; dp.shv_etaeta = s.pi[3][3];
    dp.bulk = s.Pi;
    dp.q_B0 = s.V[0][0]; dp.q_Bx = s.V[0][1]; dp.q_By = s.V[0][2]; dp.q_Beta = s.V[0][3];
    dp.q_S0 = s.V[1][0]; dp.q_Sx = s.V[1][1]; dp.q_Sy = s.V[1][2]; dp.q_Seta = s.V[1][3];
    dp.q_Q0 = s.V[2][0]; dp.q_Qx = s.V[2][1]; dp.q_Qy = s.V[2][2]; dp.q_Qeta = s.V[2][3];
    const ThermalParams tp = thermal(s, sp);
    LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
    const Momenta k = random_momentum(rng, s, sp.m, l);
    const double t2 = s.tau * s.tau;
    double parts[3];
    const char* keys[3] = {"delta_f_shear", "delta_f_bulk", "delta_f_diffusion"};
    DeltaFCoefficients coeffs;
    write_text(dir / "none.cfg", "x 1\n");
    coeffs.load(Settings((dir / "none.cfg").string()), (dir / "tables").string());
    for (int i = 0; i < 3; ++i) {
        std::string text;
        for (int j = 0; j < 3; ++j) text += std::string(keys[j]) + (i == j ? " true\n" : " false\n");
        write_text(dir / "one.cfg", text);
        parts[i] = df_corrections(Settings((dir / "one.cfg").string()), coeffs, l, t2, k.lrf, s.T, s.E, 0.0, s.P,
                                  sp.m, tp, dp);
    }
    write_text(dir / "all.cfg", "delta_f_shear true\ndelta_f_bulk true\ndelta_f_diffusion true\n");
    const double all = df_corrections(Settings((dir / "all.cfg").string()), coeffs, l, t2, k.lrf, s.T, s.E, 0.0,
                                      s.P, sp.m, tp, dp);
    EXPECT_NEAR(all, parts[0] + parts[1] + parts[2], 1e-15 * (std::abs(parts[0]) + std::abs(parts[1]) + std::abs(parts[2])));
    EXPECT_NE(parts[0], 0.0);
    EXPECT_NE(parts[1], 0.0);
    EXPECT_NE(parts[2], 0.0);
    write_text(dir / "off.cfg", "delta_f_shear false\ndelta_f_bulk false\ndelta_f_diffusion false\n");
    EXPECT_EQ(df_corrections(Settings((dir / "off.cfg").string()), coeffs, l, t2, k.lrf, s.T, s.E, 0.0, s.P, sp.m,
                             tp, dp),
              0.0);
}

// Measured, not judged: for a shear tensor with a trace the sampler drops it in
// the LRF (zz = -(xx + yy)) while the covariant form contracts it as given.
TEST_P(DeltaF, ShearWithATraceIsMeasured)
{
    std::mt19937 rng(26);
    const DeltaFCoefficients coeffs = load_coeffs("df_trace", "grad");
    double worst = 0.0;
    for (int n = 0; n < 200; ++n) {
        const CellSetup s = random_setup(rng, GetParam(), false);
        const Cell c = analytical_cell(s, coeffs);
        LRF l(s.coord, s.u[0], s.u[1], s.u[2], s.u[3], 1, 0, 0, 0, s.tau);
        const Momenta k = random_momentum(rng, s, 0.938, l);
        const double a = df_shear(l, s.tau * s.tau, k.lrf, s.T, s.E, 0.0, s.P, s.pi[0][0], s.pi[0][1], s.pi[0][2],
                                  s.pi[0][3], s.pi[1][1], s.pi[1][2], s.pi[1][3], s.pi[2][2], s.pi[2][3], s.pi[3][3]);
        worst = std::max(worst, rel(a, deltaf_shear_factor(c, k.lab)));
    }
    std::printf("%s: largest relative difference with a non-zero trace: %.3e\n", GetParam().c_str(), worst);
    RecordProperty("largest_relative_difference_with_trace", std::to_string(worst));
}

INSTANTIATE_TEST_SUITE_P(Coordinates, DeltaF, ::testing::Values("hyperbolic", "cartesian"));
