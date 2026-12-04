#include "qvdw_table.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

using Node = QvdWTable::Node;

/// Bilinear interpolation inside a cell with corner values f00..f11, at position (a, b).
double bilinear(double f00, double f01, double f10, double f11, double a, double b)
{
    return (1 - a) * (1 - b) * f00 + (1 - a) * b * f01 + a * (1 - b) * f10 + a * b * f11;
}

HRGState bilinear_state(const HRGState& s00, const HRGState& s01, const HRGState& s10, const HRGState& s11,
                        double a, double b)
{
    HRGState r;
    r.T   = bilinear(s00.T,   s01.T,   s10.T,   s11.T,   a, b);
    r.muB = bilinear(s00.muB, s01.muB, s10.muB, s11.muB, a, b);
    r.muQ = bilinear(s00.muQ, s01.muQ, s10.muQ, s11.muQ, a, b);
    r.muS = bilinear(s00.muS, s01.muS, s10.muS, s11.muS, a, b);
    return r;
}

/// One Newton step for the bilinear map (a, b) -> (e, nB) of the grid cell with
/// corners n00..n11, towards (e_t, n_t): the residuals at (a, b) and the step
/// (da, db) to subtract. ok = false if the Jacobian is singular there.
struct NewtonStep { double fe, fn, da = 0.0, db = 0.0; bool ok; };

NewtonStep newton_step(const Node& n00, const Node& n01, const Node& n10, const Node& n11,
                       double a, double b, double e_t, double n_t)
{
    NewtonStep s;
    s.fe = bilinear(n00.e,  n01.e,  n10.e,  n11.e,  a, b) - e_t;
    s.fn = bilinear(n00.nB, n01.nB, n10.nB, n11.nB, a, b) - n_t;
    const double dea = (1 - b) * (n10.e - n00.e) + b * (n11.e - n01.e);
    const double deb = (1 - a) * (n01.e - n00.e) + a * (n11.e - n10.e);
    const double dna = (1 - b) * (n10.nB - n00.nB) + b * (n11.nB - n01.nB);
    const double dnb = (1 - a) * (n01.nB - n00.nB) + a * (n11.nB - n10.nB);
    const double det = dea * dnb - deb * dna;
    s.ok = std::fabs(det) > 1e-300;
    if (s.ok) {
        s.da = ( dnb * s.fe - deb * s.fn) / det;
        s.db = (-dna * s.fe + dea * s.fn) / det;
    }
    return s;
}

} // namespace

// ============================================================ reading

std::string QvdWTable::densities_file(const std::string& dat_path)
{
    const bool ends_in_dat = dat_path.size() > 4 && dat_path.compare(dat_path.size() - 4, 4, ".dat") == 0;
    return (ends_in_dat ? dat_path.substr(0, dat_path.size() - 4) : dat_path) + ".bin";
}

void QvdWTable::load(const std::string& dat_path)
{
    std::ifstream in(dat_path);
    if (!in) throw std::runtime_error("QvdWTable: cannot open " + dat_path);

    // Description lines ("# ..."), kept only to print.
    info_.clear();
    std::string line;
    while (in.peek() == '#' && std::getline(in, line)) info_ += "\n  " + line;

    // Grid and species.
    std::string word;
    in >> word >> grid_.n_T >> grid_.T_min >> grid_.T_max >> grid_.n_muB >> grid_.muB_min >> grid_.muB_max;
    if (!in || word != "grid" || grid_.n_T < 2 || grid_.n_muB < 2)
        throw std::runtime_error("QvdWTable: " + dat_path + ": no valid 'grid' line (at least 2 x 2 nodes;"
                                 " a table in the old .species.bin format must be regenerated)");
    size_t n_species = 0;
    in >> word >> n_species;
    if (!in || word != "species") throw std::runtime_error("QvdWTable: " + dat_path + ": no 'species' line");
    table_pids_.resize(n_species);
    for (long long& pid : table_pids_) in >> pid;

    // One row per node.
    nodes_.resize(static_cast<size_t>(grid_.n_T) * grid_.n_muB);
    for (Node& n : nodes_)
        in >> n.state.T >> n.state.muB >> n.state.muQ >> n.state.muS >> n.e >> n.nB >> n.ok;
    if (!in) throw std::runtime_error("QvdWTable: " + dat_path + ": fewer valid rows than grid nodes");
    if (in >> word) throw std::runtime_error("QvdWTable: " + dat_path + ": more rows than grid nodes");

    // Species densities.
    const std::string bin_path = densities_file(dat_path);
    std::ifstream bin(bin_path, std::ios::binary);
    table_dens_.resize(nodes_.size() * n_species);
    bin.read(reinterpret_cast<char*>(table_dens_.data()), table_dens_.size() * sizeof(double));
    if (!bin || bin.peek() != EOF)
        throw std::runtime_error("QvdWTable: " + bin_path + " is missing or does not hold " + std::to_string(table_dens_.size())
                                 + " densities (nodes x species of " + dat_path + ")");
}

std::string QvdWTable::describe() const
{
    const long failed = std::count_if(nodes_.begin(), nodes_.end(), [](const Node& n) { return !n.ok; });
    std::ostringstream s;
    s << grid_.n_T << " x " << grid_.n_muB << " nodes over T [" << grid_.T_min << ", " << grid_.T_max << "] GeV, muB ["
      << grid_.muB_min << ", " << grid_.muB_max << "] GeV; " << table_pids_.size() << " species";
    if (failed) s << "; " << failed << " nodes where the generator's solve failed (ok = 0)";
    return s.str() + info_;
}

void QvdWTable::map_species(const std::vector<int>& pids)
{
    std::unordered_map<long long, int> index_of_pid;
    for (size_t s = 0; s < table_pids_.size(); ++s) index_of_pid[table_pids_[s]] = static_cast<int>(s);
    species_table_index_.clear();
    std::string missing;
    for (int pid : pids) {
        const auto it = index_of_pid.find(pid);
        if (it == index_of_pid.end()) missing += " " + std::to_string(pid);
        else species_table_index_.push_back(it->second);
    }
    if (!missing.empty())
        throw std::runtime_error("QvdWTable::map_species: the particle list has species the table does not:" + missing
                                 + "\n  regenerate the table with the same particle list");
}

// ============================================================ sampler

void QvdWTable::configure(const std::string& dat_path, bool use_matching, bool outside_use_hydro, int n_e, int n_nB)
{
    load(dat_path);
    use_matching_ = use_matching;
    outside_use_hydro_ = outside_use_hydro;
    std::cout << "Hadron gas from table " << dat_path << "\n  " << describe() << std::endl;
    if (use_matching_) {
        build_inverse_grid(n_e, n_nB);
        std::cout << "  (e, nB) matching ON: " << describe_inverse_grid() << "; outside policy: "
                  << (outside_use_hydro_ ? "hydro" : "edge") << std::endl;
    }
}

void QvdWTable::cell_state_and_densities(HRGState& state, double e, double nB, std::vector<double>& dens)
{
    if (use_matching_) {
        // The gas's EoS differs from the hydro's, so at the hydro's (T, muB) it would carry
        // a different e and nB. Use instead the gas state with the cell's own e and nB.
        const MatchResult m = state_for(e, nB);
        if (m.in_domain) {
            state = m.state;
        } else {
            // No gas state has this (e, nB): nB is above what the excluded volume allows at this e.
            ++outside_cells_;
            if (outside_use_hydro_) {                // policy hydro: keep the hydro's T, muB
                const HRGState s = state_at(state.T, state.muB);
                state.muS = s.muS;
                state.muQ = s.muQ;
            } else {
                state = m.state;                     // policy edge: closest state the gas can reach
            }
        }
    } else {
        // Keep the hydro's T and muB. The table only supplies muS and muQ, which enforce
        // strangeness neutrality (and the Q/B ratio) at this (T, muB); the hydro has them at 0.
        const HRGState s = state_at(state.T, state.muB);
        state.muS = s.muS;
        state.muQ = s.muQ;
    }
    species_densities_at(state.T, state.muB, dens);
}

// ============================================================ lookups on the (T, muB) grid

void QvdWTable::find_cell(double T, double muB, int& i, int& j, double& a, double& b) const
{
    const double x_T   = (T   - grid_.T_min)   / (grid_.T_max - grid_.T_min)     * (grid_.n_T - 1);
    const double x_muB = (muB - grid_.muB_min) / (grid_.muB_max - grid_.muB_min) * (grid_.n_muB - 1);
    i = std::min(grid_.n_T - 2, std::max(0, (int)std::floor(x_T)));
    j = std::min(grid_.n_muB - 2, std::max(0, (int)std::floor(x_muB)));
    a = std::min(1.0, std::max(0.0, x_T - i));
    b = std::min(1.0, std::max(0.0, x_muB - j));
}

HRGState QvdWTable::state_at(double T, double muB) const
{
    int i, j; double a, b;
    find_cell(T, muB, i, j, a, b);
    return bilinear_state(node(i, j).state, node(i, j + 1).state, node(i + 1, j).state, node(i + 1, j + 1).state, a, b);
}

void QvdWTable::species_densities_at(double T, double muB, std::vector<double>& out) const
{
    if (species_table_index_.empty()) throw std::runtime_error("QvdWTable::species_densities_at: map_species() was not called");
    int i, j; double a, b;
    find_cell(T, muB, i, j, a, b);
    const size_t n_species = table_pids_.size();
    const double* d00 = table_dens_.data() + node_index(i, j) * n_species;
    const double* d01 = table_dens_.data() + node_index(i, j + 1) * n_species;
    const double* d10 = table_dens_.data() + node_index(i + 1, j) * n_species;
    const double* d11 = table_dens_.data() + node_index(i + 1, j + 1) * n_species;
    out.resize(species_table_index_.size());
    for (size_t k = 0; k < species_table_index_.size(); ++k) {
        const int s = species_table_index_[k];   // where sampler species k sits in the table
        out[k] = bilinear(d00[s], d01[s], d10[s], d11[s], a, b);
    }
}

// ============================================================ inverse table: (e, nB) -> state

void QvdWTable::build_inverse_grid(int n_e, int n_nB)
{
    if (n_e < 2 || n_nB < 2) throw std::runtime_error("QvdWTable::build_inverse_grid: need at least 2 x 2 nodes");

    // Axes span the forward table's converged nodes. e is log-spaced: it grows like
    // T^4 and exponentially in muB/T, so equal steps in ln e give uniform resolution.
    double e_lo = 1e300, e_hi = -1e300, n_lo = 1e300, n_hi = -1e300;
    for (const Node& n : nodes_) {
        if (!n.ok || !(n.e > 0.0)) continue;
        e_lo = std::min(e_lo, n.e); e_hi = std::max(e_hi, n.e);
        n_lo = std::min(n_lo, n.nB); n_hi = std::max(n_hi, n.nB);
    }
    if (!(e_hi > e_lo) || !(n_hi > n_lo))
        throw std::runtime_error("QvdWTable::build_inverse_grid: forward table has no usable range");
    inv_e_axis_.resize(n_e); inv_nB_axis_.resize(n_nB);
    for (int k = 0; k < n_e; ++k) inv_e_axis_[k] = std::exp(std::log(e_lo) + (std::log(e_hi) - std::log(e_lo)) * (double(k) / (n_e - 1)));
    inv_u_min_ = nB_to_u(n_lo);
    inv_u_step_ = (nB_to_u(n_hi) - inv_u_min_) / (n_nB - 1);
    for (int l = 0; l < n_nB; ++l) inv_nB_axis_[l] = kNBScale * std::sinh(inv_u_min_ + l * inv_u_step_);
    const double dln_e = (std::log(e_hi) - std::log(e_lo)) / (n_e - 1);

    const size_t total = static_cast<size_t>(n_e) * n_nB;
    inv_state_.assign(total, HRGState{});
    inv_in_domain_.assign(total, 0);
    inv_double_claimed_ = 0;

    // Every forward grid cell covers a patch of the (e, nB) plane. For each inverse
    // node inside that patch, find its position (a, b) in the cell by Newton (the map
    // is nearly linear within one cell, so a few steps suffice) and interpolate the
    // state there. Nodes no cell covers stay invalid: the gas has no such state.
    for (int i = 0; i + 1 < grid_.n_T; ++i)
        for (int j = 0; j + 1 < grid_.n_muB; ++j) {
            const Node& n00 = node(i, j);     const Node& n01 = node(i, j + 1);
            const Node& n10 = node(i + 1, j); const Node& n11 = node(i + 1, j + 1);
            if (!(n00.ok && n01.ok && n10.ok && n11.ok)) continue;
            const double emin = std::min({n00.e, n01.e, n10.e, n11.e}), emax = std::max({n00.e, n01.e, n10.e, n11.e});
            const double nmin = std::min({n00.nB, n01.nB, n10.nB, n11.nB}), nmax = std::max({n00.nB, n01.nB, n10.nB, n11.nB});
            if (!(emin > 0.0)) continue;
            // inverse nodes inside the cell's bounding box
            const int k0 = std::max(0,        (int)std::ceil ((std::log(emin) - std::log(e_lo)) / dln_e));
            const int k1 = std::min(n_e - 1,  (int)std::floor((std::log(emax) - std::log(e_lo)) / dln_e));
            const int l0 = std::max(0,        (int)std::ceil ((nB_to_u(nmin) - inv_u_min_) / inv_u_step_));
            const int l1 = std::min(n_nB - 1, (int)std::floor((nB_to_u(nmax) - inv_u_min_) / inv_u_step_));
            for (int k = k0; k <= k1; ++k)
                for (int l = l0; l <= l1; ++l) {
                    const double e_target = inv_e_axis_[k], nB_target = inv_nB_axis_[l];
                    double a = 0.5, b = 0.5;
                    bool found = false;
                    for (int it = 0; it < 30; ++it) {
                        const NewtonStep s = newton_step(n00, n01, n10, n11, a, b, e_target, nB_target);
                        if (std::fabs(s.fe) < 1e-12 * e_target + 1e-300 && std::fabs(s.fn) < 1e-12 * std::max(std::fabs(nB_target), 1e-6)) {
                            found = (a > -1e-9 && a < 1 + 1e-9 && b > -1e-9 && b < 1 + 1e-9);   // inside this cell?
                            break;
                        }
                        if (!s.ok) break;
                        a -= s.da;
                        b -= s.db;
                        if (a < -1.0 || a > 2.0 || b < -1.0 || b > 2.0) break;   // not this cell
                    }
                    if (!found) continue;
                    a = std::min(1.0, std::max(0.0, a));
                    b = std::min(1.0, std::max(0.0, b));
                    const size_t idx = inv_index(k, l);
                    if (inv_in_domain_[idx]) { ++inv_double_claimed_; continue; }
                    inv_state_[idx] = bilinear_state(n00.state, n01.state, n10.state, n11.state, a, b);
                    inv_in_domain_[idx] = 1;
                }
        }

    // Per e row, the valid nB range: the gas's domain at that energy density.
    inv_row_first_.assign(n_e, -1); inv_row_last_.assign(n_e, -1);
    for (int k = 0; k < n_e; ++k)
        for (int l = 0; l < n_nB; ++l)
            if (inv_in_domain_[inv_index(k, l)]) {
                if (inv_row_first_[k] < 0) inv_row_first_[k] = l;
                inv_row_last_[k] = l;
            }
}

std::string QvdWTable::describe_inverse_grid() const
{
    long valid = 0;
    for (unsigned char v : inv_in_domain_) valid += v;
    std::ostringstream s;
    s << inv_e_axis_.size() << " x " << inv_nB_axis_.size() << " (e, nB) nodes, e in [" << inv_e_axis_.front() << ", " << inv_e_axis_.back()
      << "] GeV/fm^3, nB in [" << inv_nB_axis_.front() << ", " << inv_nB_axis_.back() << "] fm^-3; "
      << valid << " nodes inside the gas's domain";
    if (inv_double_claimed_) s << "; " << inv_double_claimed_ << " nodes claimed twice (forward map not injective there)";
    return s.str();
}

QvdWTable::MatchResult QvdWTable::state_for(double e, double nB) const
{
    if (inv_in_domain_.empty()) throw std::runtime_error("QvdWTable::state_for: build_inverse_grid() was not called");
    const int n_e = inv_e_axis_.size(), n_nB = inv_nB_axis_.size();
    const double dln_e = (std::log(inv_e_axis_.back()) - std::log(inv_e_axis_.front())) / (n_e - 1);

    // Cell (k, l) of the inverse grid containing (e, nB) and position (a, b) in it, clamped.
    const double x_e = (e > 0.0) ? (std::log(e) - std::log(inv_e_axis_.front())) / dln_e : -1.0;
    const double x_nB = (nB_to_u(nB) - inv_u_min_) / inv_u_step_;
    const int k = std::min(n_e - 2, std::max(0, (int)std::floor(x_e)));
    const int l = std::min(n_nB - 2, std::max(0, (int)std::floor(x_nB)));
    const double a = std::min(1.0, std::max(0.0, x_e - k));
    const double b = std::min(1.0, std::max(0.0, x_nB - l));
    const bool in_grid = x_e >= 0.0 && x_e <= n_e - 1 && x_nB >= 0.0 && x_nB <= n_nB - 1;

    MatchResult m;
    const size_t i00 = inv_index(k, l), i01 = inv_index(k, l + 1), i10 = inv_index(k + 1, l), i11 = inv_index(k + 1, l + 1);
    if (in_grid && inv_in_domain_[i00] && inv_in_domain_[i01] && inv_in_domain_[i10] && inv_in_domain_[i11]) {
        // Inside: interpolate a starting (T, muB), then make it exact on the forward table.
        const HRGState seed = bilinear_state(inv_state_[i00], inv_state_[i01], inv_state_[i10], inv_state_[i11], a, b);
        double T = seed.T, muB = seed.muB;
        m.state = newton_refine(e, nB, T, muB) ? state_at(T, muB) : seed;
        m.in_domain = true;
        return m;
    }

    // Outside: the nearest e row that has any valid node, then that row's valid node
    // nearest in nB (the edge of the gas's domain at that e).
    int row = std::min(n_e - 1, std::max(0, (int)std::lround(x_e)));
    if (inv_row_first_[row] < 0) {
        int nearest_row = -1;
        for (int d = 1; d < n_e && nearest_row < 0; ++d) {
            if (row + d < n_e && inv_row_first_[row + d] >= 0) nearest_row = row + d;
            else if (row - d >= 0 && inv_row_first_[row - d] >= 0) nearest_row = row - d;
        }
        if (nearest_row < 0) throw std::runtime_error("QvdWTable::state_for: inverse grid is empty");
        row = nearest_row;
    }
    const int col_guess = std::min(inv_row_last_[row], std::max(inv_row_first_[row], (int)std::lround(x_nB)));
    int col = -1;
    for (int d = 0; d < n_nB && col < 0; ++d) {
        if (col_guess + d < n_nB && inv_in_domain_[inv_index(row, col_guess + d)]) col = col_guess + d;
        else if (col_guess - d >= 0 && inv_in_domain_[inv_index(row, col_guess - d)]) col = col_guess - d;
    }
    m.state = inv_state_[inv_index(row, col)];
    m.in_domain = false;
    return m;
}

bool QvdWTable::newton_refine(double e, double nB, double& T, double& muB) const
{
    // Newton in grid coordinates (x_T, x_muB), in whichever forward cell currently holds
    // the point. The seed from the inverse grid is close, so this converges in a few
    // steps wherever the Jacobian is not nearly singular.
    double x_T   = (T   - grid_.T_min)   / (grid_.T_max - grid_.T_min)     * (grid_.n_T - 1);
    double x_muB = (muB - grid_.muB_min) / (grid_.muB_max - grid_.muB_min) * (grid_.n_muB - 1);
    const double tol_e = 1e-10 * std::max(e, 1e-12), tol_n = 1e-10 * std::max(std::fabs(nB), 1e-6);
    for (int it = 0; it < 20; ++it) {
        x_T   = std::min(double(grid_.n_T - 1),   std::max(0.0, x_T));
        x_muB = std::min(double(grid_.n_muB - 1), std::max(0.0, x_muB));
        const int i = std::min(grid_.n_T - 2, (int)std::floor(x_T)), j = std::min(grid_.n_muB - 2, (int)std::floor(x_muB));
        const NewtonStep s = newton_step(node(i, j), node(i, j + 1), node(i + 1, j), node(i + 1, j + 1),
                                         x_T - i, x_muB - j, e, nB);
        if (std::fabs(s.fe) < tol_e && std::fabs(s.fn) < tol_n) {
            T   = grid_.T_min + (grid_.T_max - grid_.T_min) * x_T / (grid_.n_T - 1);
            muB = grid_.muB_min + (grid_.muB_max - grid_.muB_min) * x_muB / (grid_.n_muB - 1);
            return true;
        }
        if (!s.ok) return false;
        double da = s.da, db = s.db;
        const double cap = 2.0, big = std::max(std::fabs(da), std::fabs(db));   // at most two cells per step
        if (big > cap) { da *= cap / big; db *= cap / big; }
        x_T -= da; x_muB -= db;
    }
    return false;
}
