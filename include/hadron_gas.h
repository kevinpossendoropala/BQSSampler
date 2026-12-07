#ifndef HADRON_GAS_H
#define HADRON_GAS_H

#include <string>

#include "numerical_integrator.h"
#include "particle_system.h"
#include "qvdw_table.h"
#include "settings.h"

/**
 * The hadron gas the freeze-out cells are converted to (config key hrg_model):
 *   ideal   ideal gas of the particle list at the hydro's (T, muB, muQ, muS)  [default]
 *   qvdw    the tabulated QvdW gas, see qvdw_table.h. Keys: qvdw_table (file),
 *           qvdw_match_tmu, qvdw_outside_policy (edge | hydro),
 *           qvdw_inverse_ne, qvdw_inverse_nn
 * The sampler and the analytical Cooper-Frye code both get the cell yields here.
 */
class HadronGas {
public:
    /// Read hrg_model and, for qvdw, load the table.
    void load(const Settings& settings, const std::string& tables_path);

    /// QvdW: match the table's species to the particle list, by pid. Call once
    /// before calculate_particle_number.
    void map_species(const ParticleSystem& ps);

    /// Mean yield of a cell, in the convention of ParticleSystem::calculate_particle_number;
    /// fills ps.equilibrium_density and ps.particle_species_number.
    /// `state` enters as the hydro's (T, mu) and returns the state the cell is
    /// sampled at (only the QvdW gas changes it: matching, muS, muQ). e and nB are
    /// the cell's own energy and net baryon density (used only when matching).
    double calculate_particle_number(ParticleSystem& ps, HRGState& state, double e, double nB,
                                     const NumericalIntegrator& integrator);

    bool is_qvdw() const { return qvdw_; }
    bool uses_matching() const { return qvdw_ && table_.uses_matching(); }
    long outside_cells() const { return table_.outside_cells(); }   ///< cells so far outside the QvdW gas's (e, nB) domain

private:
    bool qvdw_ = false;
    QvdWTable table_;
};

#endif // HADRON_GAS_H
