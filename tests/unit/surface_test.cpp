// The freeze-out surface reader (src/surface.cpp): CCAKE's freeze_out.dat
// columns, units, the normalisation of dsigma, the rebuilt time components of
// pi^{munu} and q^mu, and the Cooper-Frye charge integrals.
#include <gtest/gtest.h>

#include <cmath>

#include "settings.h"
#include "surface.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

struct Loaded {
    std::unique_ptr<Settings> settings;
    std::unique_ptr<Surface> surface;
};

Loaded load(const std::string& name, const std::vector<RawCell>& cells, int D, Config extra = {},
            bool eos_column = false, const std::string& header = "# 0 0 0", const std::string& mode = "ccakev2")
{
    const fs::path dir = fresh_dir("surface_" + name);
    write_text(dir / "surface.dat", surface_file(cells, D, eos_column, header));
    Config cfg = {{"mode", mode}, {"coordinate_system", "hyperbolic"}, {"dimension", std::to_string(D)},
                  {"use_mub", "true"}, {"use_mus", "true"}, {"use_muq", "true"},
                  {"force_temperature", "false"}, {"temperature", "0.150"},
                  {"eos_column", eos_column ? "true" : "false"}};
    for (const auto& kv : extra) set(cfg, kv.first, kv.second);
    write_text(dir / "s.cfg", to_text(cfg));
    Loaded l;
    l.settings = std::make_unique<Settings>((dir / "s.cfg").string());
    l.surface = std::make_unique<Surface>((dir / "surface.dat").string(), *l.settings);
    l.surface->read_data();
    return l;
}

/// A moving cell with every column set to a distinct value, u^mu normalised in
/// the metric diag(1, -1, -1, -tau^2).
RawCell moving_cell(int D)
{
    RawCell c;
    c.tau = 1.7; c.x = 2.5; c.y = -1.25; c.eta = (D == 3) ? 0.4 : 0.0;
    c.u[1] = 0.31; c.u[2] = -0.22; c.u[3] = (D == 3) ? 0.05 : 0.0;
    c.u[0] = std::sqrt(1.0 + c.u[1] * c.u[1] + c.u[2] * c.u[2] + c.tau * c.tau * c.u[3] * c.u[3]);
    c.dsig[0] = 0.8; c.dsig[1] = 0.12; c.dsig[2] = -0.07; c.dsig[3] = (D == 3) ? 0.03 : 0.0;
    c.m_over_sigma = 0.0137;
    c.bulk = -0.011;
    c.pi_tt = 0.021; c.pi_xx = 0.031; c.pi_yy = -0.017; c.pi_nn = 0.0042; c.pi_xy = 0.0063;
    c.pi_xn = (D == 3) ? 0.0011 : 0.0; c.pi_yn = (D == 3) ? -0.0009 : 0.0;
    c.s = 2.6; c.e = 1.55; c.T = 0.152;
    c.muB = 0.45; c.muS = 0.12; c.muQ = -0.031;
    c.w = 2.05; c.cs2 = 0.17;
    c.nB = 0.021; c.nS = 0.004; c.nQ = 0.009;
    const double q[3][4] = {{9.9, 0.0031, -0.0012, (D == 3) ? 0.0004 : 0.0},
                            {9.9, -0.0007, 0.0005, (D == 3) ? -0.0002 : 0.0},
                            {9.9, 0.0019, 0.0021, (D == 3) ? 0.0001 : 0.0}};   // 9.9: the file's q^0 is not used
    for (int a = 0; a < 3; ++a)
        for (int k = 0; k < 4; ++k) c.q[a][k] = q[a][k];
    return c;
}

/// u_mu A^mu with g = diag(1, -1, -1, -tau^2)
double u_dot(const Surface& s, int i, double At, double Ax, double Ay, double An)
{
    const double tau2 = s.tau[i] * s.tau[i];
    return s.ut[i] * At - s.ux[i] * Ax - s.uy[i] * Ay - tau2 * s.ueta[i] * An;
}

void check_cell(const Surface& s, const RawCell& c, int D)
{
    ASSERT_EQ(s.npoints, 1);
    const int i = 0;
    EXPECT_EQ(s.tau[i], c.tau);
    EXPECT_EQ(s.x[i], c.x);
    EXPECT_EQ(s.y[i], c.y);
    EXPECT_EQ(s.eta[i], D == 3 ? c.eta : 0.0);
    EXPECT_EQ(s.ut[i], c.u[0]);
    EXPECT_EQ(s.ux[i], c.u[1]);
    EXPECT_EQ(s.uy[i], c.u[2]);
    EXPECT_EQ(s.ueta[i], D == 3 ? c.u[3] : 0.0);
    // units: e, Pi, pi^{munu} and mu are in fm^-n in the file, GeV-based in the sampler; T is GeV
    EXPECT_DOUBLE_EQ(s.E[i], c.e * kHbarc);
    EXPECT_DOUBLE_EQ(s.P[i], c.w * kHbarc - c.e * kHbarc);
    EXPECT_EQ(s.T[i], c.T);
    EXPECT_EQ(s.s[i], c.s);
    EXPECT_DOUBLE_EQ(s.muB[i], c.muB * kHbarc);
    EXPECT_DOUBLE_EQ(s.muS[i], c.muS * kHbarc);
    EXPECT_DOUBLE_EQ(s.muQ[i], c.muQ * kHbarc);
    EXPECT_DOUBLE_EQ(s.bulk[i], c.bulk * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_tt[i], c.pi_tt * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_xx[i], c.pi_xx * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_yy[i], c.pi_yy * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_etaeta[i], c.pi_nn * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_xy[i], c.pi_xy * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_xeta[i], c.pi_xn * kHbarc);
    EXPECT_DOUBLE_EQ(s.shv_yeta[i], c.pi_yn * kHbarc);
    // densities and diffusion currents keep the file's units
    EXPECT_EQ(s.rhoB[i], c.nB);
    EXPECT_EQ(s.rhoS[i], c.nS);
    EXPECT_EQ(s.rhoQ[i], c.nQ);
    EXPECT_EQ(s.diff_Bx[i], c.q[0][1]); EXPECT_EQ(s.diff_By[i], c.q[0][2]); EXPECT_EQ(s.diff_Beta[i], c.q[0][3]);
    EXPECT_EQ(s.diff_Sx[i], c.q[1][1]); EXPECT_EQ(s.diff_Sy[i], c.q[1][2]); EXPECT_EQ(s.diff_Seta[i], c.q[1][3]);
    EXPECT_EQ(s.diff_Qx[i], c.q[2][1]); EXPECT_EQ(s.diff_Qy[i], c.q[2][2]); EXPECT_EQ(s.diff_Qeta[i], c.q[2][3]);

    // dsigma is rescaled along itself so that u.dsigma = m/sigma
    const double udsig = s.ut[i] * s.dsigma_t[i] + s.ux[i] * s.dsigma_x[i] + s.uy[i] * s.dsigma_y[i]
                       + s.ueta[i] * s.dsigma_eta[i];
    EXPECT_NEAR(udsig, c.m_over_sigma, 1e-15);
    EXPECT_NEAR(s.u_dot_dsigma[i], c.m_over_sigma, 1e-15);
    const double scale = s.dsigma_t[i] / c.dsig[0];
    EXPECT_GT(scale, 0.0);
    EXPECT_NEAR(s.dsigma_x[i], scale * c.dsig[1], 1e-15);
    EXPECT_NEAR(s.dsigma_y[i], scale * c.dsig[2], 1e-15);
    EXPECT_NEAR(s.dsigma_eta[i], scale * (D == 3 ? c.dsig[3] : 0.0), 1e-15);

    // pi^{tau i} and q^tau are rebuilt from u_mu pi^{mu i} = 0 and u_mu q^mu = 0
    EXPECT_NEAR(u_dot(s, i, s.shv_tx[i], s.shv_xx[i], s.shv_xy[i], s.shv_xeta[i]), 0.0, 1e-16);
    EXPECT_NEAR(u_dot(s, i, s.shv_ty[i], s.shv_xy[i], s.shv_yy[i], s.shv_yeta[i]), 0.0, 1e-16);
    EXPECT_NEAR(u_dot(s, i, s.shv_teta[i], s.shv_xeta[i], s.shv_yeta[i], s.shv_etaeta[i]), 0.0, 1e-16);
    EXPECT_NEAR(u_dot(s, i, s.diff_B0[i], s.diff_Bx[i], s.diff_By[i], s.diff_Beta[i]), 0.0, 1e-16);
    EXPECT_NEAR(u_dot(s, i, s.diff_S0[i], s.diff_Sx[i], s.diff_Sy[i], s.diff_Seta[i]), 0.0, 1e-16);
    EXPECT_NEAR(u_dot(s, i, s.diff_Q0[i], s.diff_Qx[i], s.diff_Qy[i], s.diff_Qeta[i]), 0.0, 1e-16);
}

}  // namespace

TEST(Surface, ColumnsAndUnits2D)
{
    const RawCell c = moving_cell(2);
    Loaded l = load("cols2d", {c}, 2);
    check_cell(*l.surface, c, 2);
}

TEST(Surface, ColumnsAndUnits3D)
{
    const RawCell c = moving_cell(3);
    Loaded l = load("cols3d", {c}, 3);
    check_cell(*l.surface, c, 3);
}

TEST(Surface, EosColumn)
{
    RawCell c = moving_cell(3);
    c.eos_type = 0;
    Loaded l = load("eos", {c, moving_cell(3)}, 3, {}, true);
    ASSERT_EQ(l.surface->npoints, 2);
    EXPECT_EQ(l.surface->eos_type[0], 0);
    EXPECT_EQ(l.surface->eos_type[1], 1);
    check_cell(*load("eos_one", {c}, 3, {}, true).surface, c, 3);
}

TEST(Surface, HeaderCommentsAndBlankLines)
{
    const fs::path dir = fresh_dir("surface_header");
    const RawCell c = moving_cell(2);
    write_text(dir / "surface.dat", "# 12.5 -0.25 3\n# a comment\n\n" + surface_row(c, 2) + "\n\n" +
                                        surface_row(c, 2) + "\n");
    write_text(dir / "s.cfg", "mode ccakev2\ncoordinate_system hyperbolic\ndimension 2\nuse_mub true\n"
                              "use_mus true\nuse_muq true\nforce_temperature false\n");
    const Settings st((dir / "s.cfg").string());
    Surface s((dir / "surface.dat").string(), st);
    s.read_data();
    EXPECT_EQ(s.npoints, 2);
    EXPECT_EQ(s.Btotal, 12.5);
    EXPECT_EQ(s.Stotal, -0.25);
    EXPECT_EQ(s.Qtotal, 3.0);
    EXPECT_EQ(s.T[1], c.T);
}

TEST(Surface, SwitchesForMuAndTemperature)
{
    const RawCell c = moving_cell(2);
    Loaded l = load("switches", {c}, 2,
                    {{"use_mub", "false"}, {"use_mus", "false"}, {"use_muq", "true"},
                     {"force_temperature", "true"}, {"temperature", "0.133"}});
    EXPECT_EQ(l.surface->muB[0], 0.0);
    EXPECT_EQ(l.surface->muS[0], 0.0);
    EXPECT_DOUBLE_EQ(l.surface->muQ[0], c.muQ * kHbarc);
    EXPECT_EQ(l.surface->T[0], 0.133);
}

TEST(Surface, CcakeV1Layout)
{
    // 2D only: no densities, no diffusion, a word naming the EoS after mu_Q
    const fs::path dir = fresh_dir("surface_v1");
    write_text(dir / "surface.dat",
               "# 0 0 0\n"
               "1 0 0  1 0 0  2.0  0.01  0.02 0.03 -0.01 0.004 0.005  1.5 0.3 -0.2  "
               "2.5 1.4 0.150  0.4 0.1 -0.02  hotqcd  2.1 0.2\n");
    write_text(dir / "s.cfg", "mode ccakev1\ncoordinate_system hyperbolic\ndimension 2\nuse_mub true\n"
                              "use_mus true\nuse_muq true\nforce_temperature false\n");
    const Settings st((dir / "s.cfg").string());
    Surface s((dir / "surface.dat").string(), st);
    s.read_data();
    ASSERT_EQ(s.npoints, 1);
    EXPECT_NEAR(s.u_dot_dsigma[0], 2.0, 1e-15);
    EXPECT_DOUBLE_EQ(s.E[0], 1.4 * kHbarc);
    EXPECT_DOUBLE_EQ(s.P[0], (2.1 - 1.4) * kHbarc);
    EXPECT_DOUBLE_EQ(s.muB[0], 0.4 * kHbarc);
    EXPECT_EQ(s.rhoB[0], 0.0);
    EXPECT_EQ(s.diff_Bx[0], 0.0);
}

TEST(Surface, RefusedSettings)
{
    const RawCell c = moving_cell(2);
    EXPECT_THROW(load("dim4", {c}, 2, {{"dimension", "4"}}), std::runtime_error);
    EXPECT_THROW(load("coord", {c}, 2, {{"coordinate_system", "polar"}}), std::runtime_error);
    EXPECT_THROW(load("v1_3d", {moving_cell(3)}, 3, {}, false, "# 0 0 0", "ccakev1"), std::runtime_error);
    const fs::path dir = fresh_dir("surface_nofile");
    write_text(dir / "s.cfg", "mode ccakev2\ncoordinate_system hyperbolic\ndimension 2\n");
    const Settings st((dir / "s.cfg").string());
    Surface s((dir / "missing.dat").string(), st);
    EXPECT_THROW(s.read_data(), std::runtime_error);
}

TEST(Surface, GetCellAndSetState)
{
    const RawCell c = moving_cell(3);
    Loaded l = load("getcell", {c}, 3);
    Surface& s = *l.surface;
    FluidCell f = s.get_cell(0);
    EXPECT_EQ(f.T, s.T[0]);
    EXPECT_EQ(f.muB, s.muB[0]);
    EXPECT_EQ(f.shv_xeta, s.shv_xeta[0]);
    EXPECT_EQ(f.diff_Qeta, s.diff_Qeta[0]);
    EXPECT_EQ(f.dsigma_eta, s.dsigma_eta[0]);
    s.set_state(0, 0.140, 0.1, 0.0, 0.02);
    f = s.get_cell(0);
    EXPECT_EQ(f.T, 0.140);
    EXPECT_EQ(f.muB, 0.1);
    EXPECT_EQ(f.muQ, 0.0);
    EXPECT_EQ(f.muS, 0.02);
    EXPECT_EQ(s.T[0], c.T);   // the hydro's values stay
}

TEST(Surface, ChargeIntegrals)
{
    // int n u.dsigma over the cells, plus int q.dsigma with diffusion delta-f on
    RawCell a = moving_cell(3), b = moving_cell(3);
    b.m_over_sigma = 0.02; b.nB = -0.004; b.nS = 0.0; b.nQ = 0.003;
    for (const char* diff : {"false", "true"}) {
        Loaded l = load(std::string("charges_") + diff, {a, b}, 3, {{"delta_f_diffusion", diff}}, false,
                        "# 7 0 1");
        Surface& s = *l.surface;
        s.integrate_charges();
        double conv[3] = {0, 0, 0}, dif[3] = {0, 0, 0};
        for (int i = 0; i < 2; ++i) {
            const double v = s.u_dot_dsigma[i];
            conv[0] += s.rhoB[i] * v; conv[1] += s.rhoS[i] * v; conv[2] += s.rhoQ[i] * v;
            auto qd = [&](double q0, double qx, double qy, double qn) {
                return q0 * s.dsigma_t[i] + qx * s.dsigma_x[i] + qy * s.dsigma_y[i] + qn * s.dsigma_eta[i];
            };
            dif[0] += qd(s.diff_B0[i], s.diff_Bx[i], s.diff_By[i], s.diff_Beta[i]);
            dif[1] += qd(s.diff_S0[i], s.diff_Sx[i], s.diff_Sy[i], s.diff_Seta[i]);
            dif[2] += qd(s.diff_Q0[i], s.diff_Qx[i], s.diff_Qy[i], s.diff_Qeta[i]);
        }
        const bool d = std::string(diff) == "true";
        EXPECT_TRUE(s.charges_integrated);
        EXPECT_NEAR(s.B_surface, conv[0] + (d ? dif[0] : 0.0), 1e-17);
        EXPECT_NEAR(s.S_surface, conv[1] + (d ? dif[1] : 0.0), 1e-17);
        EXPECT_NEAR(s.Q_surface, conv[2] + (d ? dif[2] : 0.0), 1e-17);
        EXPECT_EQ(s.Btotal, 7.0);
    }
}

// A row with one column missing is read anyway: every later column, and every
// later cell, is shifted by one. Expected: the reader refuses the file.
TEST(KnownIssue, ShortRowIsRefused)
{
    const fs::path dir = fresh_dir("surface_short");
    const RawCell c = moving_cell(2);
    std::string row = surface_row(c, 2);
    row = row.substr(0, row.rfind(' '));   // drop the last column
    write_text(dir / "surface.dat", "# 0 0 0\n" + row + "\n" + surface_row(c, 2) + "\n");
    write_text(dir / "s.cfg", "mode ccakev2\ncoordinate_system hyperbolic\ndimension 2\nuse_mub true\n"
                              "use_mus true\nuse_muq true\nforce_temperature false\n");
    const Settings st((dir / "s.cfg").string());
    Surface s((dir / "surface.dat").string(), st);
    EXPECT_ANY_THROW(s.read_data());
}

// An unknown mode is read as ccakev2 without a message. Expected: refused.
TEST(KnownIssue, UnknownModeIsRefused)
{
    EXPECT_ANY_THROW(load("mode", {moving_cell(2)}, 2, {{"mode", "ccake_v2"}}));
}

// dsigma is multiplied by (m/sigma)/(u.n). For a cell whose normal points against
// the flow (u.n < 0) this flips the normal, so u.dsigma comes out positive and the
// cell is sampled as an outgoing one; skip_negative_udsigma can then never act.
// Expected: the sign of u.dsigma is kept.
TEST(KnownIssue, NormalAgainstTheFlowKeepsItsSign)
{
    RawCell c = moving_cell(2);
    c.dsig[0] = -0.8;
    Loaded l = load("flip", {c}, 2);
    EXPECT_LT(l.surface->u_dot_dsigma[0], 0.0);
}
