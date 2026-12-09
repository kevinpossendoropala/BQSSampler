// Helpers shared by the unit tests: scratch directories, a small synthetic
// tables directory, freeze-out surface rows in CCAKE's column layout, config
// files, and running particlizer and reading what it writes.
#ifndef BQS_TEST_SUPPORT_H
#define BQS_TEST_SUPPORT_H

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sys/wait.h>

namespace bqs_test {

namespace fs = std::filesystem;

/// hbar c as the code uses it (include/globals.h)
constexpr double kHbarc = 0.1973269718;

inline fs::path source_dir() { return fs::path(BQS_SOURCE_DIR); }
inline fs::path tracked_tables() { return source_dir() / "tables"; }

/// An empty directory `name` under the working directory of the test program.
inline fs::path fresh_dir(const std::string& name)
{
    const fs::path p = fs::current_path() / name;
    fs::remove_all(p);
    fs::create_directories(p);
    return p;
}

inline void write_text(const fs::path& p, const std::string& text)
{
    std::ofstream f(p);
    if (!f) throw std::runtime_error("cannot write " + p.string());
    f << text;
}

inline std::string read_text(const fs::path& p)
{
    std::ifstream f(p, std::ios::binary);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

// ---------------------------------------------------------------------------
// Synthetic delta-f coefficient tables. Every column is a linear function of
// (muB, muQ, muS, T), so the quadrilinear interpolation of Table4D reproduces it
// exactly anywhere in the grid. The grid is the smallest one that covers
// DeltaFCoefficients::in_grid: mu in {-2, 2} GeV, T in {0.1, 0.3} GeV.
// ---------------------------------------------------------------------------
inline double grad_coeff(int f, double muB, double muQ, double muS, double T)
{
    return 1e-3 * (f + 1) + 2e-4 * muB - 1e-4 * (f % 3) * muQ + 5e-5 * muS
         + ((f % 2) ? 3e-3 : -2e-3) * T;
}

inline double ce_coeff(int f, double muB, double muQ, double muS, double T)
{
    return -2e-3 * (f + 1) + 1e-4 * muB + 3e-5 * (f % 4) * muQ - 7e-5 * muS + 4e-3 * T;
}

/// Writes a Table4D file (header "# 2 2 2 2 16", rows muB muQ muS T values...)
/// whose `ncols` value columns are `coeff(column, muB, muQ, muS, T)`.
template <class F>
inline void write_coeff_table(const fs::path& file, int ncols, F coeff)
{
    std::ofstream out(file);
    out.precision(17);
    out << "# 2 2 2 2 16\n";
    const double mu[2] = {-2.0, 2.0}, T[2] = {0.1, 0.3};
    for (double muB : mu)
        for (double muQ : mu)
            for (double muS : mu)
                for (double t : T) {
                    out << muB << ' ' << muQ << ' ' << muS << ' ' << t;
                    for (int c = 0; c < ncols; ++c) out << ' ' << coeff(c, muB, muQ, muS, t);
                    out << '\n';
                }
}

/// A Table4D file on any grid (rows muB muQ muS T values...); coeff may return NaN.
template <class F>
inline void write_coeff_grid(const fs::path& file, int ncols, const std::vector<double>& muB,
                             const std::vector<double>& muQ, const std::vector<double>& muS,
                             const std::vector<double>& T, F coeff)
{
    std::ofstream out(file);
    out.precision(17);
    out << "# " << muB.size() << ' ' << muQ.size() << ' ' << muS.size() << ' ' << T.size() << ' '
        << muB.size() * muQ.size() * muS.size() * T.size() << '\n';
    for (double b : muB)
        for (double q : muQ)
            for (double s : muS)
                for (double t : T) {
                    out << b << ' ' << q << ' ' << s << ' ' << t;
                    for (int c = 0; c < ncols; ++c) out << ' ' << coeff(c, b, q, s, t);
                    out << '\n';
                }
}

/// Synthetic tables with NaN at the grid points muQ = +2 (muQ grid -2, 0, 2): a point
/// with muQ < 0 has coefficients, one with muQ >= 0 interpolates next to NaN.
inline void write_tables_with_nan(const fs::path& dir)
{
    const std::vector<double> mu = {-2.0, 2.0}, muQ = {-2.0, 0.0, 2.0}, T = {0.1, 0.3};
    auto nan_at_positive_muQ = [](auto coeff) {
        return [coeff](int c, double b, double q, double s, double t) {
            return q > 1.0 ? std::nan("") : coeff(c, b, q, s, t);
        };
    };
    write_coeff_grid(dir / "grad_coeffs.dat", 14, mu, muQ, mu, T, nan_at_positive_muQ(grad_coeff));
    write_coeff_grid(dir / "ce_coeffs.dat", 22, mu, muQ, mu, T, nan_at_positive_muQ(ce_coeff));
}

/// A tables directory: links to the tracked particle list, weight tables and
/// quadrature rules, and synthetic delta-f tables in place of the 535 MB one.
/// `label` (if not empty) names grad_coeffs_<label>.dat / ce_coeffs_<label>.dat.
inline fs::path make_tables(const fs::path& dir, const std::string& label = "")
{
    fs::create_directories(dir);
    for (const auto& entry : fs::directory_iterator(tracked_tables())) {
        const std::string name = entry.path().filename().string();
        if (name.rfind("grad_coeffs", 0) == 0) continue;   // the big table stays out
        const fs::path link = dir / name;
        if (!fs::exists(link)) fs::create_symlink(entry.path(), link);
    }
    const std::string suffix = label.empty() ? "" : "_" + label;
    write_coeff_table(dir / ("grad_coeffs" + suffix + ".dat"), 14, grad_coeff);
    write_coeff_table(dir / ("ce_coeffs" + suffix + ".dat"), 22, ce_coeff);
    return dir;
}

// ---------------------------------------------------------------------------
// Freeze-out surface rows in CCAKE's freeze_out.dat layout (mode ccakev2), in
// the file's units: e, p, w, Pi, pi^{munu} and mu in fm^-n, T in GeV.
// ---------------------------------------------------------------------------
struct RawCell {
    double dsig[4] = {1.0, 0.0, 0.0, 0.0};   // dsigma_mu (any normalisation)
    double u[4]    = {1.0, 0.0, 0.0, 0.0};   // u^mu
    double m_over_sigma = 1.0;               // SPH volume [fm^3]
    double bulk = 0.0;
    double pi_tt = 0, pi_xx = 0, pi_yy = 0, pi_nn = 0, pi_xy = 0, pi_xn = 0, pi_yn = 0;
    double tau = 1.0, x = 0.0, y = 0.0, eta = 0.0;
    double s = 1.0, e = 1.0, T = 0.15;
    double muB = 0.0, muS = 0.0, muQ = 0.0;
    double w = 1.4, cs2 = 0.2;
    double nB = 0.0, nS = 0.0, nQ = 0.0;
    double q[3][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};   // B, S, Q x (0, x, y, eta)
    int eos_type = 1;
};

/// One data line. dimension 2: 39 columns, 3: 44, plus one with eos_column.
inline std::string surface_row(const RawCell& c, int dimension, bool eos_column = false)
{
    std::vector<double> v;
    const bool d3 = dimension == 3;
    v.insert(v.end(), {c.dsig[0], c.dsig[1], c.dsig[2]});
    if (d3) v.push_back(c.dsig[3]);
    v.insert(v.end(), {c.u[0], c.u[1], c.u[2]});
    if (d3) v.push_back(c.u[3]);
    v.insert(v.end(), {c.m_over_sigma, c.bulk, c.pi_tt, c.pi_xx, c.pi_yy, c.pi_nn, c.pi_xy});
    if (d3) v.insert(v.end(), {c.pi_xn, c.pi_yn});
    v.insert(v.end(), {c.tau, c.x, c.y});
    if (d3) v.push_back(c.eta);
    v.insert(v.end(), {c.s, c.e, c.T, c.muB, c.muS, c.muQ, c.w, c.cs2, c.nB, c.nS, c.nQ});
    for (int a = 0; a < 3; ++a)
        for (int k = 0; k < 4; ++k) v.push_back(c.q[a][k]);
    std::ostringstream row;
    row.precision(17);
    for (size_t i = 0; i < v.size(); ++i) row << (i ? " " : "") << v[i];
    if (eos_column) row << ' ' << c.eos_type;
    return row.str();
}

inline std::string surface_file(const std::vector<RawCell>& cells, int dimension, bool eos_column = false,
                                const std::string& header = "# 0 0 0")
{
    std::string text = header + "\n";
    for (const RawCell& c : cells) text += surface_row(c, dimension, eos_column) + "\n";
    return text;
}

// ---------------------------------------------------------------------------
// Config files
// ---------------------------------------------------------------------------
using Config = std::vector<std::pair<std::string, std::string>>;

inline void set(Config& cfg, const std::string& key, const std::string& value)
{
    for (auto& kv : cfg)
        if (kv.first == key) { kv.second = value; return; }
    cfg.emplace_back(key, value);
}

inline void erase(Config& cfg, const std::string& key)
{
    for (auto it = cfg.begin(); it != cfg.end(); ++it)
        if (it->first == key) { cfg.erase(it); return; }
}

inline std::string to_text(const Config& cfg)
{
    std::string text;
    for (const auto& kv : cfg) text += kv.first + " " + kv.second + "\n";
    return text;
}

/// Every key particlizer requires, for a 2D Milne surface, ideal gas, no delta-f.
inline Config sampler_config(const fs::path& surface, const fs::path& tables, const fs::path& output,
                             int dimension = 2)
{
    return {
        {"mode", "ccakev2"},
        {"coordinate_system", "hyperbolic"},
        {"dimension", std::to_string(dimension)},
        {"use_mub", "true"}, {"use_mus", "true"}, {"use_muq", "true"},
        {"force_temperature", "false"}, {"temperature", "0.150"},
        {"samples", "20"},
        {"sampling_method", "regular"},
        {"delta_f_shear", "false"}, {"delta_f_bulk", "false"}, {"delta_f_diffusion", "false"},
        {"normalize_deltaf", "true"},
        {"seed", "12345"},
        {"y_max", "1.0"},
        {"position_smearing", "0.0"},
        {"input_file", surface.string()},
        {"tables_path", tables.string()},
        {"output_file", output.string()},
    };
}

// ---------------------------------------------------------------------------
// Running the programs
// ---------------------------------------------------------------------------
struct RunResult {
    int exit_code;
    std::string log;   // stdout and stderr
};

/// Runs `program config` in the directory of `config`; the log goes next to it.
inline RunResult run_program(const std::string& program, const fs::path& config)
{
    const fs::path log = fs::path(config).replace_extension(".log");
    const std::string cmd = "cd '" + config.parent_path().string() + "' && '" + program + "' '"
                          + config.string() + "' > '" + log.string() + "' 2>&1";
    const int status = std::system(cmd.c_str());
    int code = -1;
    if (status != -1 && WIFEXITED(status)) code = WEXITSTATUS(status);
    return {code, read_text(log)};
}

inline RunResult run_particlizer(const fs::path& config) { return run_program(BQS_PARTICLIZER, config); }

/// Writes `cfg` to `dir`/`name`.cfg and runs particlizer on it.
inline RunResult run_particlizer(const fs::path& dir, const std::string& name, const Config& cfg)
{
    const fs::path file = dir / (name + ".cfg");
    write_text(file, to_text(cfg));
    return run_particlizer(file);
}

// ---------------------------------------------------------------------------
// The particle list particlizer writes
// ---------------------------------------------------------------------------
struct OutParticle {
    int pid;
    double t, x, y, z, m, E, px, py, pz;
};

using Events = std::vector<std::vector<OutParticle>>;

/// Reads "# event i", particle lines, " end i ". Throws on anything else.
inline Events read_particles(const fs::path& file)
{
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot read " + file.string());
    Events events;
    std::string line;
    bool open = false;
    while (std::getline(in, line)) {
        if (line.rfind("# event ", 0) == 0) {
            if (open) throw std::runtime_error("event not closed before: " + line);
            if (std::stoul(line.substr(8)) != events.size()) throw std::runtime_error("event number: " + line);
            events.emplace_back();
            open = true;
        } else if (line.rfind(" end ", 0) == 0) {
            if (!open) throw std::runtime_error("end without event: " + line);
            open = false;
        } else {
            if (!open) throw std::runtime_error("particle outside an event: " + line);
            std::istringstream s(line);
            OutParticle p;
            if (!(s >> p.pid >> p.t >> p.x >> p.y >> p.z >> p.m >> p.E >> p.px >> p.py >> p.pz))
                throw std::runtime_error("bad particle line: " + line);
            std::string extra;
            if (s >> extra) throw std::runtime_error("extra field in: " + line);
            events.back().push_back(p);
        }
    }
    if (open) throw std::runtime_error("last event not closed");
    return events;
}

struct Charges { double B = 0, S = 0, Q = 0; };

/// pid -> (B, S, Q), from the tracked particle list.
inline std::map<int, Charges> charges_by_pid()
{
    std::ifstream in(tracked_tables() / "pdg.dat");
    std::map<int, Charges> out;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream s(line);
        std::vector<std::string> f;
        std::string tok;
        while (s >> tok) f.push_back(tok);
        if (f.size() != 12) continue;   // decay lines have 8 fields
        out[std::stoi(f[0])] = {std::stod(f[5]), std::stod(f[6]), std::stod(f[10])};
    }
    return out;
}

/// The number after `key` on the first log line that contains `key`.
inline double number_after(const std::string& log, const std::string& key)
{
    const size_t pos = log.find(key);
    if (pos == std::string::npos) throw std::runtime_error("not in the log: " + key);
    return std::stod(log.substr(pos + key.size()));
}

/// The first log line that contains `key` (throws if there is none).
inline std::string line_with(const std::string& log, const std::string& key)
{
    const size_t pos = log.find(key);
    if (pos == std::string::npos) throw std::runtime_error("not in the log: " + key);
    const size_t begin = log.rfind('\n', pos);
    const size_t end = log.find('\n', pos);
    return log.substr(begin == std::string::npos ? 0 : begin + 1,
                      (end == std::string::npos ? log.size() : end) - (begin == std::string::npos ? 0 : begin + 1));
}

}  // namespace bqs_test

#endif  // BQS_TEST_SUPPORT_H
