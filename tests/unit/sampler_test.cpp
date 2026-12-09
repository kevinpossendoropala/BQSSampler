// The sampler (src/sampler.cpp), mostly through whole runs of particlizer on
// small surfaces with the synthetic tables. Every check is exact: identities
// between runs, the mass shell, the rapidity window, and the conserved charges.
// Runs use a fixed seed; outputs are compared between runs of the same binary
// only, never with a stored file, because the random streams of the standard
// library and the floating-point code are not the same on every compiler.
#include <gtest/gtest.h>

#include <cmath>
#include <random>

#include "sampler.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

/// A few moving cells with B, S, Q, shear, bulk and diffusion, in file units.
std::vector<RawCell> viscous_cells(int D, int n = 6)
{
    std::mt19937 rng(41);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    std::vector<RawCell> cells;
    for (int i = 0; i < n; ++i) {
        RawCell c;
        c.tau = 1.0 + 0.5 * i;
        c.x = 3.0 * d(rng); c.y = 3.0 * d(rng); c.eta = (D == 3) ? 0.5 * d(rng) : 0.0;
        c.u[1] = 0.4 * d(rng); c.u[2] = 0.4 * d(rng); c.u[3] = (D == 3) ? 0.2 * d(rng) / c.tau : 0.0;
        c.u[0] = std::sqrt(1 + c.u[1] * c.u[1] + c.u[2] * c.u[2] + c.tau * c.tau * c.u[3] * c.u[3]);
        c.dsig[0] = 1.0; c.dsig[1] = 0.3 * d(rng); c.dsig[2] = 0.3 * d(rng); c.dsig[3] = (D == 3) ? 0.2 * d(rng) : 0.0;
        c.m_over_sigma = 25.0;
        c.T = 0.14 + 0.01 * d(rng);
        c.e = 1.6; c.w = 2.2; c.s = 3.0; c.cs2 = 0.2;
        c.muB = 1.2 + 0.2 * d(rng); c.muS = 0.3 * d(rng); c.muQ = -0.1 + 0.05 * d(rng);   // fm^-1
        c.nB = 0.05; c.nS = 0.0; c.nQ = 0.02;
        c.bulk = -0.03 * (1 + d(rng));
        c.pi_xx = 0.02 * d(rng); c.pi_yy = 0.02 * d(rng); c.pi_xy = 0.01 * d(rng);
        c.pi_nn = 0.01 * d(rng) / (c.tau * c.tau);
        if (D == 3) { c.pi_xn = 0.005 * d(rng) / c.tau; c.pi_yn = 0.005 * d(rng) / c.tau; }
        for (int a = 0; a < 3; ++a) {
            c.q[a][1] = 0.002 * d(rng);
            c.q[a][2] = 0.002 * d(rng);
            c.q[a][3] = (D == 3) ? 0.001 * d(rng) / c.tau : 0.0;
        }
        cells.push_back(c);
    }
    return cells;
}

struct Case {
    fs::path dir, tables, surface;
    Config cfg;
};

/// A run directory with the synthetic tables and a surface; all delta-f on.
Case make_case(const std::string& name, const std::vector<RawCell>& cells, int D)
{
    Case k;
    k.dir = fresh_dir(name);
    k.tables = make_tables(k.dir / "tables");
    k.surface = k.dir / "surface.dat";
    write_text(k.surface, surface_file(cells, D));
    k.cfg = sampler_config(k.surface, k.tables, k.dir / "out.dat", D);
    set(k.cfg, "delta_f_shear", "true");
    set(k.cfg, "delta_f_bulk", "true");
    set(k.cfg, "delta_f_diffusion", "true");
    return k;
}

std::string run_ok(Case& k, const std::string& name, Config cfg)
{
    set(cfg, "output_file", (k.dir / (name + ".dat")).string());
    if (cfg.end() != std::find_if(cfg.begin(), cfg.end(), [](auto& kv) { return kv.first == "negative_output_file"; }))
        set(cfg, "negative_output_file", (k.dir / (name + "_neg.dat")).string());
    const RunResult r = run_particlizer(k.dir, name, cfg);
    EXPECT_EQ(r.exit_code, 0) << r.log;
    return read_text(k.dir / (name + ".dat"));
}

size_t count_particles(const Events& ev)
{
    size_t n = 0;
    for (const auto& e : ev) n += e.size();
    return n;
}

}  // namespace

TEST(Sampler, SampleMomentumIsOnTheMassShell)
{
    const fs::path dir = fresh_dir("momentum");
    const fs::path tables = make_tables(dir / "tables");
    write_text(dir / "s.cfg", to_text(sampler_config(dir / "none.dat", tables, dir / "out.dat")));
    const Settings settings((dir / "s.cfg").string());
    Sampler sampler(settings);
    std::mt19937 gen(5);
    // pi (Bose, light), p (Fermi), Omega (heavy), at mu = 0 and mu != 0
    struct S { double m, sign, B, S; double alphaB; };
    const S species[] = {{0.138, -1, 0, 0, 0.0}, {0.938, 1, 1, 0, 2.0}, {1.672, 1, 1, -3, 1.0}, {0.494, -1, 0, 1, 0.0}};
    for (const S& s : species) {
        ThermalParams p{};
        p.T = 0.15; p.mbar = s.m / p.T; p.sign = s.sign; p.baryon = s.B; p.strange = s.S;
        p.alphaB = s.alphaB; p.spin_degeneracy = 1;
        for (int n = 0; n < 2000; ++n) {
            double k[4];
            sampler.sample_momentum(p, k, gen);
            const double p2 = k[1] * k[1] + k[2] * k[2] + k[3] * k[3];
            EXPECT_NEAR(k[0] * k[0] - p2, s.m * s.m, 1e-12 * k[0] * k[0]);
            EXPECT_GE(k[0], s.m);
        }
    }
}

TEST(Sampler, SameSeedSameOutput)
{
    Case k = make_case("same_seed", viscous_cells(2), 2);
    const std::string a = run_ok(k, "a", k.cfg);
    const std::string b = run_ok(k, "b", k.cfg);
    EXPECT_FALSE(a.empty());
    EXPECT_EQ(a, b);
    Config other = k.cfg;
    set(other, "seed", "777");
    EXPECT_NE(run_ok(k, "c", other), a);
}

TEST(Sampler, OutputIsWellFormed2D)
{
    // events numbered from 0, mass shell, |y| <= y_max, t^2 - z^2 = tau^2 of a cell
    const std::vector<RawCell> cells = viscous_cells(2);
    Case k = make_case("form2d", cells, 2);
    set(k.cfg, "samples", "15");
    set(k.cfg, "y_max", "1.3");
    run_ok(k, "out", k.cfg);
    const Events ev = read_particles(k.dir / "out.dat");
    ASSERT_EQ(ev.size(), 15u);
    ASSERT_GT(count_particles(ev), 500u);
    const auto charges = charges_by_pid();
    for (const auto& e : ev)
        for (const OutParticle& p : e) {
            ASSERT_TRUE(charges.count(p.pid)) << p.pid;
            const double m2 = p.E * p.E - p.px * p.px - p.py * p.py - p.pz * p.pz;
            EXPECT_NEAR(m2, p.m * p.m, 1e-8);   // the file has 10 decimals
            const double y = 0.5 * std::log((p.E + p.pz) / (p.E - p.pz));
            EXPECT_LE(std::abs(y), 1.3 + 1e-8);
            const double tau = std::sqrt(p.t * p.t - p.z * p.z);
            bool from_a_cell = false;
            for (const RawCell& c : cells) from_a_cell |= std::abs(tau - c.tau) < 1e-8;
            EXPECT_TRUE(from_a_cell) << tau;
        }
}

TEST(Sampler, OutputIsWellFormed3D)
{
    const std::vector<RawCell> cells = viscous_cells(3);
    Case k = make_case("form3d", cells, 3);
    run_ok(k, "out", k.cfg);
    const Events ev = read_particles(k.dir / "out.dat");
    ASSERT_EQ(ev.size(), 20u);
    ASSERT_GT(count_particles(ev), 200u);
    for (const auto& e : ev)
        for (const OutParticle& p : e) {
            EXPECT_NEAR(p.E * p.E - p.px * p.px - p.py * p.py - p.pz * p.pz, p.m * p.m, 1e-8);
            // each particle sits at its cell's (tau, eta_s)
            const double tau = std::sqrt(p.t * p.t - p.z * p.z), eta = std::atanh(p.z / p.t);
            bool from_a_cell = false;
            for (const RawCell& c : cells)
                from_a_cell |= std::abs(tau - c.tau) < 1e-8 && std::abs(eta - c.eta) < 1e-8;
            EXPECT_TRUE(from_a_cell) << tau << ' ' << eta;
        }
}

TEST(Sampler, FirstEventsOfALongerRun)
{
    Case k = make_case("prefix", viscous_cells(2), 2);
    set(k.cfg, "samples", "12");
    run_ok(k, "long", k.cfg);
    set(k.cfg, "samples", "5");
    run_ok(k, "short", k.cfg);
    const Events a = read_particles(k.dir / "long.dat"), b = read_particles(k.dir / "short.dat");
    ASSERT_EQ(b.size(), 5u);
    for (size_t e = 0; e < b.size(); ++e) {
        ASSERT_EQ(a[e].size(), b[e].size()) << e;
        for (size_t i = 0; i < b[e].size(); ++i) {
            EXPECT_EQ(a[e][i].pid, b[e][i].pid);
            EXPECT_EQ(a[e][i].px, b[e][i].px);
            EXPECT_EQ(a[e][i].pz, b[e][i].pz);
        }
    }
}

TEST(Sampler, CommentsInTheConfigChangeNothing)
{
    Case k = make_case("comments", viscous_cells(2), 2);
    const std::string plain = run_ok(k, "plain", k.cfg);
    std::string text = "# a config with comments\n\n";
    for (const auto& kv : k.cfg)
        text += kv.first + "   " + (kv.first == "output_file" ? (k.dir / "commented.dat").string() : kv.second)
              + "   # " + kv.first + "\n";
    write_text(k.dir / "commented.cfg", text);
    EXPECT_EQ(run_particlizer(k.dir / "commented.cfg").exit_code, 0);
    EXPECT_EQ(read_text(k.dir / "commented.dat"), plain);
}

TEST(Sampler, SwitchedOffMuEqualsAZeroColumn)
{
    std::vector<RawCell> cells = viscous_cells(2);
    Case k = make_case("use_mub", cells, 2);
    set(k.cfg, "use_mub", "false");
    const std::string off = run_ok(k, "off", k.cfg);
    for (RawCell& c : cells) c.muB = 0.0;
    write_text(k.dir / "zero.dat", surface_file(cells, 2));
    Config zero = k.cfg;
    set(zero, "use_mub", "true");
    set(zero, "input_file", (k.dir / "zero.dat").string());
    EXPECT_EQ(run_ok(k, "zero", zero), off);
}

TEST(Sampler, ForcedTemperatureEqualsAReplacedColumn)
{
    std::vector<RawCell> cells = viscous_cells(2);
    Case k = make_case("force_T", cells, 2);
    set(k.cfg, "force_temperature", "true");
    set(k.cfg, "temperature", "0.137");
    const std::string forced = run_ok(k, "forced", k.cfg);
    for (RawCell& c : cells) c.T = 0.137;
    write_text(k.dir / "T.dat", surface_file(cells, 2));
    Config replaced = k.cfg;
    set(replaced, "force_temperature", "false");
    set(replaced, "input_file", (k.dir / "T.dat").string());
    EXPECT_EQ(run_ok(k, "replaced", replaced), forced);
}

TEST(Sampler, EosColumnIsReadAndNotUsed)
{
    const std::vector<RawCell> cells = viscous_cells(3);
    Case k = make_case("eos_col", cells, 3);
    const std::string without = run_ok(k, "without", k.cfg);
    write_text(k.dir / "with.dat", surface_file(cells, 3, true));
    Config with = k.cfg;
    set(with, "input_file", (k.dir / "with.dat").string());
    set(with, "eos_column", "true");
    EXPECT_EQ(run_ok(k, "with", with), without);
}

TEST(Sampler, NegativeContributionsLeaveThePositiveOutput)
{
    // a cell whose normal is far from the flow direction has p.dsigma < 0 for some momenta
    std::vector<RawCell> cells = viscous_cells(2);
    for (RawCell& c : cells) { c.dsig[1] = 1.4; c.dsig[2] = -0.9; }
    Case k = make_case("negative", cells, 2);
    set(k.cfg, "samples", "40");
    const std::string positive = run_ok(k, "pos", k.cfg);
    Config neg = k.cfg;
    set(neg, "sample_negative", "true");
    set(neg, "negative_output_file", "");
    EXPECT_EQ(run_ok(k, "both", neg), positive);
    const Events ev = read_particles(k.dir / "both_neg.dat");
    EXPECT_EQ(ev.size(), 40u);
    EXPECT_GT(count_particles(ev), 0u);
}

TEST(Sampler, MilneEqualsCartesianAtTauOneEtaZero)
{
    // at tau = 1, eta_s = 0 the two metrics and the two position formulas coincide
    std::vector<RawCell> cells = viscous_cells(3, 1);
    cells[0].tau = 1.0;
    cells[0].eta = 0.0;
    Case k = make_case("milne_cartesian", cells, 3);
    const std::string milne = run_ok(k, "milne", k.cfg);
    Config cart = k.cfg;
    set(cart, "coordinate_system", "cartesian");
    EXPECT_EQ(run_ok(k, "cartesian", cart), milne);
}

namespace {

void check_conserved(const std::string& method, bool baryon_only)
{
    // net B = round(sum nB u.dsigma) = 6, Q = 2, on a surface large enough that the
    // S = +1 mesons can balance the hyperons (on a small one the method stops with
    // "could not reach S_remain with S = +1 mesons")
    std::vector<RawCell> cells = viscous_cells(2, 4);
    for (RawCell& c : cells) {
        c.m_over_sigma = 400.0; c.nB = 0.00375; c.nS = 0.0; c.nQ = 0.00125;
        c.muB = 0.3; c.muS = 0.0; c.muQ = 0.0;
    }
    Case k = make_case("conserved_" + method, cells, 2);
    set(k.cfg, "sampling_method", method);
    set(k.cfg, "samples", "25");
    set(k.cfg, "y_max", "0.5");
    run_ok(k, "out", k.cfg);
    const std::string log = read_text(k.dir / "out.log");
    const std::string target = line_with(log, "Conservation target (surface): ");
    const double B = number_after(target, "B = ");
    const double S = number_after(target, "S = ");
    const double Q = number_after(target, "Q = ");
    EXPECT_EQ(B, 6.0);
    EXPECT_EQ(log.find("exact charge conservation may be violated"), std::string::npos) << log;
    const auto charges = charges_by_pid();
    const Events ev = read_particles(k.dir / "out.dat");
    ASSERT_EQ(ev.size(), 25u);
    for (size_t e = 0; e < ev.size(); ++e) {
        Charges net;
        for (const OutParticle& p : ev[e]) {
            const Charges& c = charges.at(p.pid);
            net.B += c.B; net.S += c.S; net.Q += c.Q;
        }
        EXPECT_EQ(net.B, B) << "event " << e;
        if (!baryon_only) {
            EXPECT_EQ(net.S, S) << "event " << e;
            EXPECT_EQ(net.Q, Q) << "event " << e;
        }
    }
}

}  // namespace

TEST(Sampler, ConservedChargeHitsTheTargetInEveryEvent) { check_conserved("conserved_charge", false); }
TEST(Sampler, ConservedBaryonHitsTheTargetInEveryEvent) { check_conserved("conserved_baryon", true); }
