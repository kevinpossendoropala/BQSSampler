#ifndef SAMPLER_H
#define SAMPLER_H

#include <array>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <vector>

#include "surface.h"
#include "fluid_cell.h"
#include "particle.h"
#include "particle_system.h"
#include "hadron_gas.h"
#include "lrf.h"
#include "tables.h"
#include "settings.h"
#include "deltaf_corrections.h"

class Sampler {
public:
    Sampler(const Settings& settings);

    void sample(ParticleSystem& particle_system, const Surface& surface, const NumericalIntegrator& integrator);

    /// Sample events whose net charges land exactly on the conservation target.
    /// baryon_only = true conserves ONLY net baryon number and draws every meson
    /// sector freely. The full BSQ balancing forces the baryon sector to overshoot
    /// until it reaches netB, which drags in more hyperon strangeness than the S=+1
    /// meson pool can compensate at low energy 
    void conserved_charge_sampling(ParticleSystem& particle_system, Surface& surface,
                                   const NumericalIntegrator& integrator, bool baryon_only = false);
    void sample_unconstrained(ParticleSystem& all_particles, Surface& surface, const NumericalIntegrator& integrator);

    bool check_weight_region(double mbar, double omega);
    bool check_weight_region_massive(double mbar, double omega);

    double get_max_w(const ThermalParams& params);
    double get_max_w_massive(const ThermalParams& params);

    void sample_momentum(const ThermalParams& params, double pLRF[4], std::mt19937& generator_momentum);

    void save_particles(const std::string& filename) const;
    void save_particles(const std::string& filename,
                        const std::vector<std::vector<Particle>>& particles) const;
    void calculate_integrated_ntot(ParticleSystem& particle_system, Surface& surface, const NumericalIntegrator& integrator);

    void check_total_charge_average(double totalB, double totalS, double totalQ, int Nsamples);
    /// Count the sampled cells whose bulk or diffusion delta-f coefficients are missing
    /// (next to a NaN point of the delta-f tables) and warn about them; returns the count.
    int report_cells_without_deltaf(const Surface& surface) const;

    /// Sample `group` over the whole surface. required < 0 draws each cell's full
    /// Poisson yield; required >= 0 oversamples, shuffles and trims to exactly
    /// `required` particles (fixed-yield mode, used for exact charge conservation).
    std::vector<Particle> sample_fixed_yield_from_surface(
        const ParticleSystem& group,
        const Surface& surface,
        const std::vector<double>& N_cell_vector,
        const std::vector<std::vector<double>>& N_species_cell,
        int required,
        const std::string& coord,
        std::vector<Particle>* neg_out = nullptr);

    double net_baryon(const std::vector<Particle>& particles);
    double net_strangeness(const std::vector<Particle>& particles);
    double net_charge(const std::vector<Particle>& particles);

private:
    /// Core single-cell sampling routine used by the surface-loop entry points. Takes a precomputed mean yield and species
    /// weights, draws a Poisson number of hadrons, and appends accepted
    /// particles to `out` (and those with p.dSigma < 0 to `neg_out`, if given).
    void sample_cell_core(
        const FluidCell& cell,
        const ParticleSystem& group,
        double N_tot_mean,
        const std::vector<double>& species_weights,
        const std::string& coord,
        std::vector<Particle>& out,
        std::vector<Particle>* neg_out = nullptr);

    HadronGas hadron_gas;   // ideal (default) or the tabulated QvdW gas (hrg_model, see hadron_gas.h)

    //settings reference
    const Settings& settings;

    unsigned sampler_seed;  // Store the random number
    double poly_neg[5] = {-0.04357527, 0.03834501, -0.07525446, 0.8744597, -0.69273194};
    double poly_pos[5] = {-3.74011558e-08, 1.26120477e-06, 1.01637978e-03, 7.61645176e-05, -1.25334615e-04};

    double poly_pos_massive_2[2] = {1.0227939, -0.23578976};
    double poly_pos_massive_1[4] = {0.02973458, -0.34499695 , 2.36223265,-2.00694215};
    double poly_neg_massive[4] ={9.19848542, -20.06276524, 17.01588659, -6.03130873};

    int tries;
    int accepted;

    int nabove;
    int nabove_massive;

    double y_max;
    int D;
    int Nsamples;

    Table2D max_w_table;
    Table2D max_w_table_massive;

    DeltaFCoefficients deltaf_coeffs;   // Grad and Chapman-Enskog delta-f coefficient tables

    //sampled particle vectors
    std::vector< std::vector <Particle> > sampled_particles;
    // negative Cooper-Frye contributions (p.dSigma < 0), one vector per event
    std::vector< std::vector <Particle> > negative_particles;

    std::mt19937 gen_poisson;
    std::mt19937 gen_type;
    std::mt19937 gen_mom;
    std::mt19937 gen_keep;
    std::mt19937 gen_y;
    std::mt19937 gen_trim;
    std::mt19937 gen_pos;
    std::mt19937 gen_pos_neg;   // position smearing for negative particles (keeps gen_pos stream unperturbed)

    double pos_smearing;
    bool sample_negative;       // opt-in: also collect/write p.dSigma < 0 contributions
    bool skip_negative_udsigma; // skip cells with u.dSigma <= 0 (default); false: sample their p.dSigma > 0 part too

};



#endif // SAMPLER_H
