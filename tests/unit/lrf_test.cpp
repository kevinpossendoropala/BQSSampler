// The local rest frame (include/lrf.h): its basis, and the boosts of dsigma,
// momenta, pi^{munu} and V^mu, in Milne (tau, x, y, eta_s) and Cartesian
// coordinates. All checks are identities, so they hold to round-off.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <random>

#include "lrf.h"

namespace {

using V4 = std::array<double, 4>;

/// metric diag(1, -1, -1, -g_nn): g_nn = tau^2 (Milne) or 1 (Cartesian)
double dot(double g_nn, const V4& a, const V4& b)
{
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - g_nn * a[3] * b[3];
}

struct Frame {
    std::string coord;
    double tau, g_nn;
    V4 u;
};

/// A random normalised flow; Cartesian frames use tau only as a label.
Frame random_frame(std::mt19937& rng, const std::string& coord)
{
    std::uniform_real_distribution<double> v(-0.9, 0.9), t(0.5, 4.0);
    Frame f;
    f.coord = coord;
    f.tau = t(rng);
    f.g_nn = coord == "hyperbolic" ? f.tau * f.tau : 1.0;
    f.u = {0.0, v(rng), v(rng), v(rng) / (coord == "hyperbolic" ? f.tau : 1.0)};
    f.u[0] = std::sqrt(1.0 + f.u[1] * f.u[1] + f.u[2] * f.u[2] + f.g_nn * f.u[3] * f.u[3]);
    return f;
}

LRF make_lrf(const Frame& f, const V4& dsig = {1, 0, 0, 0})
{
    return LRF(f.coord, f.u[0], f.u[1], f.u[2], f.u[3], dsig[0], dsig[1], dsig[2], dsig[3], f.tau);
}

// the basis vectors (contravariant) as boost_momentum_to_lab uses them
V4 U(const LRF& l) { return {l.ut, l.ux, l.uy, l.ueta}; }
V4 X(const LRF& l) { return {l.xt, l.xx, l.xy, l.xeta}; }
V4 Y(const LRF& l) { return {0.0, l.yx, l.yy, 0.0}; }
V4 Z(const LRF& l) { return {l.zt, 0.0, 0.0, l.zeta}; }

class LRFTest : public ::testing::TestWithParam<std::string> {};

}  // namespace

TEST_P(LRFTest, BasisIsOrthonormal)
{
    std::mt19937 rng(11);
    for (int n = 0; n < 200; ++n) {
        const Frame f = random_frame(rng, GetParam());
        const LRF l = make_lrf(f);
        const V4 e[4] = {U(l), X(l), Y(l), Z(l)};
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b) {
                const double expected = (a != b) ? 0.0 : (a == 0 ? 1.0 : -1.0);
                EXPECT_NEAR(dot(f.g_nn, e[a], e[b]), expected, 1e-13) << a << b;
            }
    }
}

TEST_P(LRFTest, RestFrameIsTheCoordinateBasis)
{
    const double tau = 2.0;
    const double g_nn = GetParam() == "hyperbolic" ? tau * tau : 1.0;
    const LRF l(GetParam(), 1, 0, 0, 0, 1, 0, 0, 0, tau);
    EXPECT_EQ(X(l), (V4{0, 1, 0, 0}));
    EXPECT_EQ(Y(l), (V4{0, 0, 1, 0}));
    EXPECT_EQ(Z(l), (V4{0, 0, 0, 1.0 / std::sqrt(g_nn)}));
}

TEST_P(LRFTest, SurfaceElement)
{
    // dsigma_t_lrf = u.dsigma, and the LRF components keep dsigma.dsigma
    std::mt19937 rng(12);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    for (int n = 0; n < 200; ++n) {
        const Frame f = random_frame(rng, GetParam());
        const V4 dsig = {d(rng), d(rng), d(rng), d(rng)};   // covariant
        LRF l = make_lrf(f, dsig);
        l.boost_dsigma_to_lrf(f.tau * f.tau);
        l.compute_dsigma_magnitude();
        const double u_dsig = f.u[0] * dsig[0] + f.u[1] * dsig[1] + f.u[2] * dsig[2] + f.u[3] * dsig[3];
        const double dsig2 = dsig[0] * dsig[0] - dsig[1] * dsig[1] - dsig[2] * dsig[2] - dsig[3] * dsig[3] / f.g_nn;
        EXPECT_NEAR(l.dsigma_t_lrf, u_dsig, 1e-14);
        const double space2 = l.dsigma_x_lrf * l.dsigma_x_lrf + l.dsigma_y_lrf * l.dsigma_y_lrf
                            + l.dsigma_z_lrf * l.dsigma_z_lrf;
        EXPECT_NEAR(l.dsigma_t_lrf * l.dsigma_t_lrf - space2, dsig2, 1e-12);
        EXPECT_NEAR(l.dsigma_magnitude, std::abs(u_dsig) + std::sqrt(space2), 1e-14);
    }
}

TEST_P(LRFTest, MomentumBoost)
{
    // a momentum on its mass shell in the LRF stays on it in the lab, u.p = E_LRF,
    // and p.dsigma is the sampler's LRF expression
    std::mt19937 rng(13);
    std::uniform_real_distribution<double> d(-1.0, 1.0), pm(-2.0, 2.0);
    const double m = 0.938;
    for (int n = 0; n < 200; ++n) {
        const Frame f = random_frame(rng, GetParam());
        const V4 dsig = {1.0 + d(rng), 0.3 * d(rng), 0.3 * d(rng), 0.3 * d(rng)};
        LRF l = make_lrf(f, dsig);
        l.boost_dsigma_to_lrf(f.tau * f.tau);
        double p[4] = {0, pm(rng), pm(rng), pm(rng)};
        p[0] = std::sqrt(m * m + p[1] * p[1] + p[2] * p[2] + p[3] * p[3]);
        l.boost_momentum_to_lab(f.tau * f.tau, p);
        const V4 lab = {l.pLab_tau, l.pLab_x, l.pLab_y, l.pLab_eta};
        EXPECT_NEAR(dot(f.g_nn, lab, lab), m * m, 1e-12);
        EXPECT_NEAR(dot(f.g_nn, f.u, lab), p[0], 1e-13);
        const double pdsig_lab = lab[0] * dsig[0] + lab[1] * dsig[1] + lab[2] * dsig[2] + lab[3] * dsig[3];
        const double pdsig_lrf = l.dsigma_t_lrf * p[0] - l.dsigma_x_lrf * p[1] - l.dsigma_y_lrf * p[2]
                               - l.dsigma_z_lrf * p[3];
        EXPECT_NEAR(pdsig_lab, pdsig_lrf, 1e-12);
    }
}

TEST_P(LRFTest, ShearTensorBoost)
{
    // pi^{munu} = sum_ab P_ab e_a^mu e_b^nu with P symmetric and traceless comes back as P
    std::mt19937 rng(14);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    for (int n = 0; n < 200; ++n) {
        const Frame f = random_frame(rng, GetParam());
        LRF l = make_lrf(f);
        double P[3][3];
        P[0][0] = d(rng); P[1][1] = d(rng); P[2][2] = -(P[0][0] + P[1][1]);
        P[0][1] = P[1][0] = d(rng); P[0][2] = P[2][0] = d(rng); P[1][2] = P[2][1] = d(rng);
        const V4 e[3] = {X(l), Y(l), Z(l)};
        double pi[4][4] = {};
        for (int mu = 0; mu < 4; ++mu)
            for (int nu = 0; nu < 4; ++nu)
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) pi[mu][nu] += P[a][b] * e[a][mu] * e[b][nu];
        l.shv_tt = pi[0][0]; l.shv_tx = pi[0][1]; l.shv_ty = pi[0][2]; l.shv_tn = pi[0][3];
        l.shv_xx = pi[1][1]; l.shv_xy = pi[1][2]; l.shv_xn = pi[1][3];
        l.shv_yy = pi[2][2]; l.shv_yn = pi[2][3]; l.shv_nn = pi[3][3];
        l.boost_pimunu_to_lrf(f.tau * f.tau);
        EXPECT_NEAR(l.shv_xx_lrf, P[0][0], 1e-12);
        EXPECT_NEAR(l.shv_xy_lrf, P[0][1], 1e-12);
        EXPECT_NEAR(l.shv_xz_lrf, P[0][2], 1e-12);
        EXPECT_NEAR(l.shv_yy_lrf, P[1][1], 1e-12);
        EXPECT_NEAR(l.shv_yz_lrf, P[1][2], 1e-12);
        EXPECT_NEAR(l.shv_zz_lrf, P[2][2], 1e-12);
    }
}

TEST_P(LRFTest, ZZComponentIsMinusTheTransverseTrace)
{
    // the LRF zz component is not boosted: it is set to -(xx + yy), so a tensor
    // with a trace loses it (boost_pimunu_to_lrf, "enforce null trace")
    const Frame f{GetParam(), 1.5, GetParam() == "hyperbolic" ? 2.25 : 1.0, {1, 0, 0, 0}};
    LRF l = make_lrf(f);
    l.shv_tt = l.shv_tx = l.shv_ty = l.shv_tn = l.shv_xy = l.shv_xn = l.shv_yn = 0.0;
    l.shv_xx = 0.1; l.shv_yy = 0.2; l.shv_nn = 0.5 / f.g_nn;   // P_zz = 0.5, trace 0.8
    l.boost_pimunu_to_lrf(f.tau * f.tau);
    EXPECT_NEAR(l.shv_xx_lrf, 0.1, 1e-15);
    EXPECT_NEAR(l.shv_yy_lrf, 0.2, 1e-15);
    EXPECT_NEAR(l.shv_zz_lrf, -0.3, 1e-15);
}

TEST_P(LRFTest, DiffusionCurrentBoost)
{
    std::mt19937 rng(15);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    for (int n = 0; n < 200; ++n) {
        const Frame f = random_frame(rng, GetParam());
        LRF l = make_lrf(f);
        const double v[3] = {d(rng), d(rng), d(rng)};
        const V4 e[3] = {X(l), Y(l), Z(l)};
        V4 V = {0, 0, 0, 0};
        for (int mu = 0; mu < 4; ++mu)
            for (int a = 0; a < 3; ++a) V[mu] += v[a] * e[a][mu];
        double vx, vy, vz;
        l.boost_Vmu_to_lrf(f.tau * f.tau, V[0], V[1], V[2], V[3], vx, vy, vz);
        EXPECT_NEAR(vx, v[0], 1e-13);
        EXPECT_NEAR(vy, v[1], 1e-13);
        EXPECT_NEAR(vz, v[2], 1e-13);
    }
}

INSTANTIATE_TEST_SUITE_P(Coordinates, LRFTest, ::testing::Values("hyperbolic", "cartesian"));
