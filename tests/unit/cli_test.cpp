// particlizer as a program: exit codes, refused input, and the numbers it prints.
#include <gtest/gtest.h>

#include "test_support.h"

using namespace bqs_test;

namespace {

struct RunDir {
    fs::path dir;
    Config cfg;
};

/// One cell at rest with net charges, in a run directory with the synthetic tables.
RunDir one_cell(const std::string& name)
{
    RunDir r;
    r.dir = fresh_dir(name);
    const fs::path tables = make_tables(r.dir / "tables");
    RawCell c;
    c.m_over_sigma = 40.0;
    c.T = 0.15;
    c.muB = 1.0;
    c.nB = 0.04; c.nS = -0.01; c.nQ = 0.015;
    write_text(r.dir / "surface.dat", surface_file({c}, 2, false, "# 1.6 -0.4 0.6"));
    r.cfg = sampler_config(r.dir / "surface.dat", tables, r.dir / "out.dat");
    return r;
}

}  // namespace

TEST(Particlizer, RunsAndReportsTheSurfaceCharges)
{
    RunDir r = one_cell("cli_ok");
    const RunResult res = run_particlizer(r.dir, "ok", r.cfg);
    ASSERT_EQ(res.exit_code, 0) << res.log;
    // sum n u.dsigma with u.dsigma = m/sigma = 40 fm^3
    EXPECT_DOUBLE_EQ(number_after(res.log, "Cooper-Frye surface integral: B = "), 0.04 * 40.0);
    EXPECT_DOUBLE_EQ(number_after(res.log, "file header (initial state) : B = "), 1.6);
    EXPECT_NE(res.log.find("Using user-defined seed: 12345"), std::string::npos);
    EXPECT_NE(res.log.find("[check_total_charge_average] Avg B:"), std::string::npos);
    EXPECT_EQ(read_particles(r.dir / "out.dat").size(), 20u);
}

TEST(Particlizer, NoArgumentOrMissingConfigFails)
{
    const fs::path dir = fresh_dir("cli_args");
    write_text(dir / "empty.cfg", "");
    EXPECT_NE(run_program(BQS_PARTICLIZER, dir / "missing.cfg").exit_code, 0);
    const std::string cmd = std::string("'") + BQS_PARTICLIZER + "' > /dev/null 2>&1";
    EXPECT_NE(std::system(cmd.c_str()), 0);
}

TEST(Particlizer, MissingRequiredKeyFails)
{
    for (const char* key : {"samples", "seed", "input_file", "tables_path", "dimension", "delta_f_shear"}) {
        RunDir r = one_cell(std::string("cli_missing_") + key);
        erase(r.cfg, key);
        const RunResult res = run_particlizer(r.dir, "missing", r.cfg);
        EXPECT_EQ(res.exit_code, 1) << key;
        EXPECT_NE(res.log.find("FATAL"), std::string::npos) << key << "\n" << res.log;
        EXPECT_NE(res.log.find(key), std::string::npos) << key << "\n" << res.log;
    }
}

TEST(Particlizer, RefusedValues)
{
    for (const auto& kv : std::vector<std::pair<std::string, std::string>>{
             {"dimension", "1"}, {"coordinate_system", "polar"}, {"delta_f_bulk_form", "grad14"},
             {"conservation_target", "initial"}, {"hrg_model", "vdw"}}) {
        RunDir r = one_cell("cli_refused_" + kv.first);
        set(r.cfg, kv.first, kv.second);
        if (kv.first == "conservation_target") set(r.cfg, "sampling_method", "conserved_charge");
        const RunResult res = run_particlizer(r.dir, "refused", r.cfg);
        EXPECT_EQ(res.exit_code, 1) << kv.first << "\n" << res.log;
    }
    // Cartesian coordinates need a 3D surface
    RunDir r = one_cell("cli_refused_cart2d");
    set(r.cfg, "coordinate_system", "cartesian");
    EXPECT_NE(run_particlizer(r.dir, "refused", r.cfg).exit_code, 0);
}

// ---------------------------------------------------------------------------
// Known issues: what particlizer does differs from what these tests expect.
// ---------------------------------------------------------------------------

// Without pdg.dat the particle list is empty: the run "succeeds" with empty events.
TEST(KnownIssue, MissingParticleListFailsTheRun)
{
    RunDir r = one_cell("cli_no_pdg");
    fs::remove(r.dir / "tables" / "pdg.dat");
    EXPECT_NE(run_particlizer(r.dir, "nopdg", r.cfg).exit_code, 0);
}

// An output file that cannot be written is reported, but the exit code is 0.
TEST(KnownIssue, UnwritableOutputFailsTheRun)
{
    RunDir r = one_cell("cli_unwritable");
    set(r.cfg, "output_file", (r.dir / "no_such_dir" / "out.dat").string());
    EXPECT_NE(run_particlizer(r.dir, "unwritable", r.cfg).exit_code, 0);
}

// Any sampling_method other than conserved_charge / conserved_baryon runs the
// regular sampler, so a misspelt one goes unnoticed.
TEST(KnownIssue, UnknownSamplingMethodFailsTheRun)
{
    RunDir r = one_cell("cli_method");
    set(r.cfg, "sampling_method", "conserved_charges");
    EXPECT_NE(run_particlizer(r.dir, "method", r.cfg).exit_code, 0);
}

// The conserved modes do not sample the negative contributions and write no
// negative_output_file, without saying so.
TEST(KnownIssue, ConservedModeHonoursSampleNegative)
{
    RunDir r = one_cell("cli_conserved_negative");
    set(r.cfg, "sampling_method", "conserved_charge");
    set(r.cfg, "sample_negative", "true");
    set(r.cfg, "negative_output_file", (r.dir / "neg.dat").string());
    const RunResult res = run_particlizer(r.dir, "neg", r.cfg);
    EXPECT_TRUE(res.exit_code != 0 || fs::exists(r.dir / "neg.dat")) << res.log;
}

TEST(Particlizer, WarnsAboutCellsWithoutDeltaFCoefficients)
{
    // tables with NaN at muQ = +2 (test_support.h): two cells at muQ < 0 have coefficients,
    // one at muQ > 0 interpolates next to the NaN points
    RunDir r = one_cell("cli_nan");
    write_tables_with_nan(r.dir / "tables");
    std::vector<RawCell> cells(3);
    const double muQ[3] = {-0.3, -0.1, 0.2};   // fm^-1
    for (int i = 0; i < 3; ++i) {
        cells[i].m_over_sigma = 20.0;
        cells[i].T = 0.15;
        cells[i].muQ = muQ[i];
        cells[i].bulk = -0.02;
        cells[i].x = i;
    }
    write_text(r.dir / "surface.dat", surface_file(cells, 2));
    set(r.cfg, "delta_f_bulk", "true");
    set(r.cfg, "pid", "211");
    set(r.cfg, "n_pT", "5");
    set(r.cfg, "n_phi", "4");
    set(r.cfg, "ana_output_file", (r.dir / "ana.dat").string());
    const RunResult res = run_particlizer(r.dir, "nan", r.cfg);
    ASSERT_EQ(res.exit_code, 0) << res.log;
    EXPECT_NE(res.log.find("grid points without coefficients (NaN)"), std::string::npos) << res.log;
    EXPECT_NE(res.log.find("Warning: 1 of 3 cells have (T, mu) next to delta-f"), std::string::npos) << res.log;
    // the analytical code drops the same cells' correction and says so
    const RunResult ana = run_program(BQS_ANA, r.dir / "nan.cfg");
    ASSERT_EQ(ana.exit_code, 0) << ana.log;
    EXPECT_NE(ana.log.find("Warning: 1 of 3 cells have (T, mu) next to"), std::string::npos) << ana.log;
    // with all coefficients present: no warning
    make_tables(r.dir / "clean_tables");
    set(r.cfg, "tables_path", (r.dir / "clean_tables").string());
    const RunResult clean = run_particlizer(r.dir, "clean", r.cfg);
    ASSERT_EQ(clean.exit_code, 0) << clean.log;
    EXPECT_EQ(clean.log.find("without coefficients"), std::string::npos) << clean.log;
}
