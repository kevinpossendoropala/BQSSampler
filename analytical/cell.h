#ifndef ANA_CELL_H
#define ANA_CELL_H

#include <vector>

#include "deltaf_coefficients.h"
#include "geometry.h"
#include "hadron_gas.h"
#include "numerical_integrator.h"
#include "options.h"
#include "particle_system.h"
#include "surface.h"

/// One species of the particle list.
struct Species {
    int pid;
    int index;                      // position in the particle list
    double m, g, sign, B, S, Q;     // sign: +1 fermions, -1 bosons
    // Per surface cell: density of the hadron gas / ideal-gas density at the state the
    // cell is sampled at. Empty for the ideal gas (factor 1). See apply_hadron_gas().
    std::vector<double> gas_factor;
};

/// The species with these pids; throws if one is not in the list.
std::vector<Species> find_species(const ParticleSystem& ps, const std::vector<int>& pids);

/// One freeze-out cell as the integrand sees it, in GeV / fm units.
struct Cell {
    int index;                      // cell number in the surface file
    double x, y, eta;               // position (eta: space-time rapidity, or z if cartesian)
    double tau;                     // tau, or t if cartesian
    double g_nn;                    // metric, see geometry.h: tau^2, or 1 if cartesian
    double T, E, P;                 // temperature, energy density, pressure
    double muB, muQ, muS;
    double Pi;                      // bulk pressure (0 unless bulk delta-f is on)
    Vec4 u, dsig;                   // flow (contravariant), surface element (covariant)
    Sym4 pi;                        // shear stress (contravariant)
    Vec4 VB, VQ, VS;                // diffusion currents (contravariant)
    double dsig_envelope;           // |u.dsigma| + |dsigma_space| in the LRF: the sampler's rejection envelope
    // delta-f coefficients at this cell's (T, mu). Left at zero outside the tables'
    // grid: no bulk/diffusion correction there.
    GradBulk grad_bulk;
    CEBulk ce_bulk;
    GradDiffusion grad_diffusion;
};

/// QvdW gas only (no-op for the ideal gas). As the sampler does per cell: move the
/// cell to the state the gas is read at (Surface::set_state) and store, for each
/// species, gas density / ideal density at that state. The sampler draws the gas's
/// abundance with the ideal momentum distribution, so this factor multiplies the
/// ideal Cooper-Frye integrand.
void apply_hadron_gas(Surface& surface, HadronGas& gas, ParticleSystem& all_particles,
                      const NumericalIntegrator& integrator, const AnaOptions& opt,
                      std::vector<Species>& species);

/// The cells of the surface (Surface::get_cell), with the delta-f coefficients
/// interpolated once per cell. Cells with u.dsigma <= 0 are left out unless
/// skip_negative_udsigma is false.
std::vector<Cell> load_cells(const Surface& surface, const AnaOptions& opt, const DeltaFCoefficients& coeffs);

#endif // ANA_CELL_H
