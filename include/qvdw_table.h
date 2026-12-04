#ifndef BQSSAMPLER_QVDW_TABLE_H
#define BQSSAMPLER_QVDW_TABLE_H

#include <cmath>
#include <string>
#include <vector>

/// A thermodynamic state of the hadron gas [GeV].
struct HRGState { double T = 0.0, muB = 0.0, muQ = 0.0, muS = 0.0; };

/**
 * The QvdW hadron gas for the sampler (hrg_model qvdw): reads the table and, per
 * freeze-out cell, gives the state the gas is read at and the species densities.
 *
 * The table is written once, offline, by qvdw_table_generator (Thermal-FIST) on a
 * regular (T, muB) grid. Each node holds the state (T, muB, muQ, muS), the gas's
 * e and nB there, and the density of every species. muQ and muS were solved for
 * strangeness neutrality and a fixed nQ/nB if the generator imposed BSQ
 * constraints, and are 0 otherwise.
 *
 * Two files:
 *   <name>.dat  text
 *       # ...                                       description, printed as is
 *       grid    n_T T_min T_max n_muB muB_min muB_max   [GeV]
 *       species n pid_1 ... pid_n
 *       T muB muQ muS e nB ok                       one row per node, muB fastest
 *                                                   [GeV, GeV/fm^3, fm^-3]; ok = 0: the
 *                                                   generator's solve failed (values 0)
 *   <name>.bin  binary: the species densities [fm^-3] as doubles, node by node in
 *               the row order above, species in the order of the species line
 *
 * Per cell the gas is read either at the hydro's (T, muB) or, with matching on, at
 * the (T, muB) where it has the cell's own e and nB. The matching uses an inverse
 * (e, nB) grid built once at startup.
 */
class QvdWTable {
public:
    // ---- Table file (written by qvdw_table_generator, read by load) -------------
    struct Grid {
        int    n_T = 0, n_muB = 0;          ///< number of grid points in T and muB
        double T_min = 0.0, T_max = 0.0, muB_min = 0.0, muB_max = 0.0;   ///< grid range [GeV]

        double T_at(int i) const   { return T_min + (T_max - T_min) * i / (n_T - 1); }        ///< grid point i in T
        double muB_at(int j) const { return muB_min + (muB_max - muB_min) * j / (n_muB - 1); } ///< grid point j in muB
    };

    struct Node {
        HRGState state;
        double e = 0.0, nB = 0.0;           ///< energy [GeV/fm^3] and net baryon [fm^-3] density of the gas
        bool ok = true;                     ///< the generator's solve converged at this node
    };

    /// The densities file of a table: <name>.dat -> <name>.bin
    static std::string densities_file(const std::string& dat_path);

    void load(const std::string& dat_path);
    std::string describe() const;           ///< grid, species count and the file's description lines

    // ---- Sampler ----------------------------------------------------------------
    /// Load the table and, if `use_matching`, build the inverse (e, nB) grid with
    /// n_e x n_nB nodes. `outside_use_hydro`: cells outside the gas's (e, nB) domain
    /// use the hydro's (T, muB) instead of the closest state the gas can reach.
    void configure(const std::string& dat_path, bool use_matching, bool outside_use_hydro, int n_e, int n_nB);

    /// Match the table's species to the sampler's particle list, by pid. Throws if
    /// the list has a species the table lacks; extra table species are ignored.
    void map_species(const std::vector<int>& pids);

    /// QvdW counterpart of ParticleSystem::calculate_particle_number: stores the
    /// cell's species densities in the particle list and returns the same mean.
    /// `state` enters as the hydro's (T, mu) and returns the state the densities
    /// were read at; e and nB are the cell's own (used only when matching).
    /// A template only so that this header needs no sampler classes.
    template <class ParticleList>
    double calculate_particle_number(ParticleList& ps, HRGState& state, double e, double nB) {
        cell_state_and_densities(state, e, nB, dens_buffer_);
        return ps.set_species_densities(dens_buffer_);
    }

    bool uses_matching() const { return use_matching_; }
    long outside_cells() const { return outside_cells_; }   ///< cells so far outside the gas's (e, nB) domain

private:
    // ---- the (T, muB) grid ----------------------------------------------------------
    std::string info_;                      ///< the file's description lines
    Grid grid_;
    std::vector<Node> nodes_;               ///< node (i, j) at i n_muB + j
    std::vector<long long> table_pids_;     ///< table species
    std::vector<double> table_dens_;        ///< species densities, node by node
    std::vector<int> species_table_index_;  ///< species_table_index_[k]: position of sampler species k in the table's species list (map_species)

    size_t node_index(int i, int j) const { return static_cast<size_t>(i) * grid_.n_muB + j; }
    const Node& node(int i, int j) const { return nodes_[node_index(i, j)]; }
    /// Grid cell (i, j) and position (a, b) in it of (T, muB), clamped to the grid.
    void find_cell(double T, double muB, int& i, int& j, double& a, double& b) const;
    /// Gas state at (T, muB), bilinear, clamped to the grid.
    HRGState state_at(double T, double muB) const;
    /// Species densities [fm^-3] at (T, muB) in map_species order, same interpolation as state_at().
    void species_densities_at(double T, double muB, std::vector<double>& out) const;

    // ---- per-cell lookup (sampler) -----------------------------------------------
    bool use_matching_ = false, outside_use_hydro_ = false;
    long outside_cells_ = 0;
    std::vector<double> dens_buffer_;       ///< buffer for calculate_particle_number
    /// Choose the cell's state (see configure) and fill `dens` with its species densities.
    void cell_state_and_densities(HRGState& state, double e, double nB, std::vector<double>& dens);

    // ---- the inverse (e, nB) grid ----------------------------------------------------
    // Axes: e log-spaced; nB uniform in u = asinh(nB / kNBScale), fine near nB = 0
    // where the dilute gas changes by orders of magnitude per muB step.
    static constexpr double kNBScale = 1.0e-3;     ///< [fm^-3]
    std::vector<double> inv_e_axis_, inv_nB_axis_;
    double inv_u_min_ = 0.0, inv_u_step_ = 1.0;     ///< nB axis: u_l = inv_u_min_ + l inv_u_step_
    std::vector<HRGState> inv_state_;               ///< state at each inverse node
    std::vector<unsigned char> inv_in_domain_;      ///< 0: no gas state has this (e, nB)
    std::vector<int> inv_row_first_, inv_row_last_; ///< first/last valid nB index per e row (-1: none)
    long inv_double_claimed_ = 0;                   ///< nodes claimed by two forward cells (map not one-to-one)

    double nB_to_u(double nB) const { return std::asinh(nB / kNBScale); }
    size_t inv_index(int k, int l) const { return static_cast<size_t>(k) * inv_nB_axis_.size() + l; }
    void build_inverse_grid(int n_e, int n_nB);
    std::string describe_inverse_grid() const;

    struct MatchResult { HRGState state; bool in_domain = false; };
    /// The state where the gas has (e, nB). Outside the gas's domain: the closest
    /// state it can reach at the same e, with in_domain = false.
    MatchResult state_for(double e, double nB) const;
    /// Newton from (T, muB) to the point of the (T, muB) grid with (e, nB);
    /// false if it did not converge (T, muB are then unchanged).
    bool newton_refine(double e, double nB, double& T, double& muB) const;
};

#endif // BQSSAMPLER_QVDW_TABLE_H
