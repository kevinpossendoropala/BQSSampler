// Interpolation tables (src/tables.cpp): Table2D (the max-weight tables) and
// Table4D (the delta-f coefficients). Bilinear and quadrilinear interpolation are
// exact for functions that are linear in each variable, so these checks are exact
// up to round-off.
#include <gtest/gtest.h>

#include <random>

#include "deltaf_coefficients.h"
#include "settings.h"
#include "tables.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

// multilinear: exact under bilinear interpolation
double f2(double x, double y) { return 0.3 - 1.7 * x + 0.25 * y + 0.8 * x * y; }

fs::path write_table2d(const fs::path& dir, int Nx, int Ny)
{
    const fs::path file = dir / "table2d.dat";
    std::ofstream out(file);
    out.precision(17);
    out << "# " << Nx << ' ' << Ny << ' ' << Nx * Ny << '\n';
    for (int i = 0; i < Nx; ++i)
        for (int j = 0; j < Ny; ++j) {
            const double x = 0.1 + 0.5 * i, y = -2.0 + 0.25 * j;
            out << x << ' ' << y << ' ' << f2(x, y) << '\n';
        }
    return file;
}

// multilinear in four variables, two value columns
double f4(int col, double a, double b, double c, double d)
{
    return col == 0 ? 1.0 + 2.0 * a - b + 0.5 * c + 3.0 * d + 0.7 * a * d
                    : -0.25 + a * b * c - 0.1 * d;
}

fs::path write_table4d(const fs::path& dir)
{
    const fs::path file = dir / "table4d.dat";
    std::ofstream out(file);
    out.precision(17);
    const int N[4] = {3, 4, 2, 5};
    out << "# 3 4 2 5 120\n";
    for (int i = 0; i < N[0]; ++i)
        for (int j = 0; j < N[1]; ++j)
            for (int k = 0; k < N[2]; ++k)
                for (int l = 0; l < N[3]; ++l) {
                    const double a = -1.0 + i, b = 0.5 * j, c = 2.0 * k, d = 0.1 + 0.05 * l;
                    out << a << ' ' << b << ' ' << c << ' ' << d << ' ' << f4(0, a, b, c, d) << ' '
                        << f4(1, a, b, c, d) << '\n';
                }
    return file;
}

}  // namespace

TEST(Table2D, ExactAtNodesAndForBilinearData)
{
    const fs::path dir = fresh_dir("t2d");
    const Table2D t(write_table2d(dir, 5, 9).string());
    EXPECT_NEAR(t.bilinear_interpolate(0.1, -2.0), f2(0.1, -2.0), 1e-14);
    EXPECT_NEAR(t.bilinear_interpolate(1.1, -0.5), f2(1.1, -0.5), 1e-14);
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> ux(0.1, 2.0999), uy(-2.0, -0.0001);
    for (int n = 0; n < 200; ++n) {
        const double x = ux(rng), y = uy(rng);
        EXPECT_NEAR(t.bilinear_interpolate(x, y), f2(x, y), 1e-13) << x << ' ' << y;
    }
}

TEST(Table2D, OutsideThrows)
{
    const Table2D t(write_table2d(fresh_dir("t2d_out"), 4, 4).string());
    EXPECT_THROW(t.bilinear_interpolate(0.0, -1.0), std::out_of_range);
    EXPECT_THROW(t.bilinear_interpolate(0.5, 10.0), std::out_of_range);
}

TEST(Table2D, HeaderMustMatchTheRows)
{
    const fs::path dir = fresh_dir("t2d_bad");
    write_text(dir / "bad.dat", "# 3 3 10\n");
    EXPECT_THROW(Table2D((dir / "bad.dat").string()), std::runtime_error);
    EXPECT_THROW(Table2D((dir / "none.dat").string()), std::runtime_error);
}

TEST(Table2D, TrackedMaxWeightTablesLoad)
{
    // the tables the sampler reads on every run: 1001 x 1001 points
    for (const char* name : {"max_w_table.dat", "max_w_table_massive.dat"}) {
        const Table2D t((tracked_tables() / name).string());
        const double w = t.bilinear_interpolate(1.0, -1.0);
        EXPECT_TRUE(std::isfinite(w)) << name;
        EXPECT_GT(w, 0.0) << name;
    }
}

// The sampler can query the max-weight table at its upper edge; Table2D throws
// there ("Index out of range"), while Table4D uses the last cell.
TEST(KnownIssue, Table2DThrowsAtItsUpperEdge)
{
    const Table2D t(write_table2d(fresh_dir("t2d_edge"), 5, 9).string());
    double v = 0.0;
    EXPECT_NO_THROW(v = t.bilinear_interpolate(2.1, -0.5));
    EXPECT_NEAR(v, f2(2.1, -0.5), 1e-13);
}

TEST(Table4D, ExactForMultilinearDataIncludingTheUpperEdge)
{
    Table4D t;
    t.load_from_file(write_table4d(fresh_dir("t4d")).string(), 2);
    std::mt19937 rng(2);
    std::uniform_real_distribution<double> ua(-1, 1), ub(0, 1.5), uc(0, 2), ud(0.1, 0.3);
    for (int n = 0; n < 300; ++n) {
        const double a = ua(rng), b = ub(rng), c = uc(rng), d = ud(rng);
        for (int col = 0; col < 2; ++col)
            EXPECT_NEAR(t.interpolate(a, b, c, d, col), f4(col, a, b, c, d), 1e-13);
    }
    // the corners, the upper one included
    EXPECT_NEAR(t.interpolate(1, 1.5, 2, 0.3, 0), f4(0, 1, 1.5, 2, 0.3), 1e-13);
    EXPECT_NEAR(t.interpolate(-1, 0, 0, 0.1, 1), f4(1, -1, 0, 0, 0.1), 1e-13);
}

TEST(Table4D, ColumnsToKeep)
{
    Table4D t;
    t.load_from_file(write_table4d(fresh_dir("t4d_keep")).string(), 2, {1});
    EXPECT_NEAR(t.interpolate(0.3, 0.7, 1.1, 0.22, 0), f4(1, 0.3, 0.7, 1.1, 0.22), 1e-13);
    EXPECT_THROW(t.interpolate(0.3, 0.7, 1.1, 0.22, 1), std::out_of_range);
}

TEST(Table4D, OutsideAndBadFilesThrow)
{
    const fs::path dir = fresh_dir("t4d_bad");
    Table4D t;
    t.load_from_file(write_table4d(dir).string(), 2);
    EXPECT_THROW(t.interpolate(1.01, 0.5, 1.0, 0.2, 0), std::out_of_range);
    EXPECT_THROW(t.interpolate(0.0, 0.5, 1.0, 0.31, 0), std::out_of_range);
    write_text(dir / "count.dat", "# 2 2 2 2 15\n");
    EXPECT_THROW(Table4D().load_from_file((dir / "count.dat").string(), 2), std::runtime_error);
    write_text(dir / "flat.dat", "# 1 2 2 2 8\n");
    EXPECT_THROW(Table4D().load_from_file((dir / "flat.dat").string(), 2), std::runtime_error);
    EXPECT_THROW(Table4D().load_from_file((dir / "table4d.dat").string(), 2, {2}), std::runtime_error);
    EXPECT_THROW(Table4D().load_from_file((dir / "none.dat").string(), 2), std::runtime_error);
}

// ---------------------------------------------------------------------------
// DeltaFCoefficients: which files it reads and what it returns
// ---------------------------------------------------------------------------
namespace {
Settings coeff_settings(const fs::path& dir, const std::string& extra)
{
    write_text(dir / "coeffs.cfg", extra);
    return Settings((dir / "coeffs.cfg").string());
}
}  // namespace

TEST(DeltaFCoefficients, GradTableReproducesTheSyntheticCoefficients)
{
    const fs::path dir = fresh_dir("coeffs_grad");
    make_tables(dir / "tables");
    const Settings s = coeff_settings(dir, "seed 1\n");
    DeltaFCoefficients c;
    c.load(s, (dir / "tables").string());
    EXPECT_FALSE(c.bulk_is_ce());
    const double T = 0.137, muB = 0.42, muQ = -0.03, muS = 0.11;
    const GradBulk b = c.grad_bulk(T, muB, muQ, muS);
    const GradDiffusion d = c.diffusion(T, muB, muQ, muS);
    const double bulk[5] = {b.A_T, b.A_E, b.A_b, b.A_q, b.A_s};
    const double diff[9] = {d.A_V_bb, d.A_V_bq, d.A_V_bs, d.A_V_qq, d.A_V_qs, d.A_V_ss, d.A_q_b, d.A_q_q, d.A_q_s};
    for (int f = 0; f < 5; ++f) EXPECT_NEAR(bulk[f], grad_coeff(f, muB, muQ, muS, T), 1e-15) << f;
    for (int f = 0; f < 9; ++f) EXPECT_NEAR(diff[f], grad_coeff(5 + f, muB, muQ, muS, T), 1e-15) << f;
}

TEST(DeltaFCoefficients, ChapmanEnskogKeepsItsFirstFiveColumns)
{
    const fs::path dir = fresh_dir("coeffs_ce");
    make_tables(dir / "tables");
    const Settings s = coeff_settings(dir, "delta_f_bulk_form ce\n");
    DeltaFCoefficients c;
    c.load(s, (dir / "tables").string());
    EXPECT_TRUE(c.bulk_is_ce());
    const CEBulk b = c.ce_bulk(0.25, -0.3, 0.05, 0.0);
    const double v[5] = {b.C_m, b.C_E, b.C_b, b.C_q, b.C_s};
    for (int f = 0; f < 5; ++f) EXPECT_NEAR(v[f], ce_coeff(f, -0.3, 0.05, 0.0, 0.25), 1e-15) << f;
}

TEST(DeltaFCoefficients, ChargeLabelSelectsTheFile)
{
    const fs::path dir = fresh_dir("coeffs_label");
    make_tables(dir / "tables", "BSQ");                     // only the labelled files exist
    DeltaFCoefficients c;
    EXPECT_THROW(c.load(coeff_settings(dir, "seed 1\n"), (dir / "tables").string()), std::runtime_error);
    DeltaFCoefficients labelled;
    EXPECT_NO_THROW(labelled.load(coeff_settings(dir, "delta_f_charges BSQ\n"), (dir / "tables").string()));
}

TEST(DeltaFCoefficients, UnknownBulkFormThrows)
{
    const fs::path dir = fresh_dir("coeffs_form");
    make_tables(dir / "tables");
    DeltaFCoefficients c;
    EXPECT_THROW(c.load(coeff_settings(dir, "delta_f_bulk_form grad14\n"), (dir / "tables").string()),
                 std::runtime_error);
}

TEST(DeltaFCoefficients, GridLimits)
{
    EXPECT_TRUE(DeltaFCoefficients::in_grid(0.1, 0, 0, 0));
    EXPECT_TRUE(DeltaFCoefficients::in_grid(0.3, 2, -2, 2));
    EXPECT_FALSE(DeltaFCoefficients::in_grid(0.0999, 0, 0, 0));
    EXPECT_FALSE(DeltaFCoefficients::in_grid(0.3001, 0, 0, 0));
    EXPECT_FALSE(DeltaFCoefficients::in_grid(0.2, 2.001, 0, 0));
    EXPECT_FALSE(DeltaFCoefficients::in_grid(0.2, 0, -2.001, 0));
    EXPECT_FALSE(DeltaFCoefficients::in_grid(0.2, 0, 0, 2.001));
}

// ---------------------------------------------------------------------------
// NaN in a table: grid points without data (written by the delta-f generator)
// ---------------------------------------------------------------------------
TEST(Table4D, ReadsNaNAndCountsIt)
{
    const fs::path dir = fresh_dir("t4d_nan");
    write_coeff_grid(dir / "nan.dat", 2, {-1.0, 0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.1, 0.3},
                     [](int c, double a, double, double, double) { return a > 0.5 ? std::nan("") : 1.0 + c; });
    Table4D t;
    t.load_from_file((dir / "nan.dat").string(), 2);
    EXPECT_EQ(t.nonfinite_points(), 8);   // the 2 x 2 x 2 points at a = 1
    EXPECT_DOUBLE_EQ(t.interpolate(-0.5, 0.3, 0.6, 0.2, 1), 2.0);   // between finite points
    EXPECT_TRUE(std::isnan(t.interpolate(0.5, 0.3, 0.6, 0.2, 0)));  // next to the NaN points
    Table4D keep_first;   // NaN in a column that is not kept does not count
    write_coeff_grid(dir / "nan_col1.dat", 2, {-1.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.1, 0.3},
                     [](int c, double, double, double, double) { return c == 1 ? std::nan("") : 1.0; });
    keep_first.load_from_file((dir / "nan_col1.dat").string(), 2, {0});
    EXPECT_EQ(keep_first.nonfinite_points(), 0);
}

TEST(Table4D, RefusesShortOrGarbledFiles)
{
    const fs::path dir = fresh_dir("t4d_garbled");
    write_text(dir / "short.dat", "# 2 2 2 2 16\n-1 0 0 0.1 1 2\n");
    EXPECT_THROW(Table4D().load_from_file((dir / "short.dat").string(), 2), std::runtime_error);
    std::string text = "# 2 2 2 2 16\n";
    for (int n = 0; n < 16; ++n) text += (n == 5 ? "-1 0 0 0.1 1 x\n" : "-1 0 0 0.1 1 2\n");
    write_text(dir / "garbled.dat", text);
    EXPECT_THROW(Table4D().load_from_file((dir / "garbled.dat").string(), 2), std::runtime_error);
}

TEST(DeltaFCoefficients, MissingNextToNaNPoints)
{
    const fs::path dir = fresh_dir("coeffs_nan");
    make_tables(dir / "tables");
    write_tables_with_nan(dir / "tables");
    for (const char* form : {"grad", "ce"}) {
        DeltaFCoefficients c;
        c.load(coeff_settings(dir, std::string("delta_f_bulk_form ") + form + "\n"), (dir / "tables").string());
        // muQ < 0: between finite points; muQ >= 0: next to the NaN points at muQ = 2
        EXPECT_FALSE(c.missing_at(0.15, 0.3, -0.05, 0.1, true, true)) << form;
        EXPECT_TRUE(c.missing_at(0.15, 0.3, 0.05, 0.1, true, false)) << form;
        EXPECT_TRUE(c.missing_at(0.15, 0.3, 0.05, 0.1, false, true)) << form;
        EXPECT_FALSE(c.missing_at(0.15, 0.3, 0.05, 0.1, false, false)) << form;
        EXPECT_FALSE(c.missing_at(0.05, 0.3, 0.05, 0.1, true, true)) << form << ": outside the grid";
        EXPECT_TRUE(DeltaFCoefficients::all_finite(c.grad_bulk(0.15, 0.3, -0.05, 0.1)));
        EXPECT_FALSE(DeltaFCoefficients::all_finite(c.diffusion(0.15, 0.3, 0.05, 0.1)));
    }
}
