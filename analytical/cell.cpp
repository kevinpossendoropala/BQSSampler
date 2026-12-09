#include "cell.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

std::vector<Species> find_species(const ParticleSystem& ps, const std::vector<int>& pids)
{
    std::vector<Species> species;
    for (int pid : pids) {
        int i = 0;
        while (i < ps.nparticles && ps.pid[i] != pid) ++i;
        if (i == ps.nparticles) throw std::runtime_error("PID " + std::to_string(pid) + " not found in pdg.dat");
        species.push_back(Species{pid, i, ps.mass[i], ps.spin_degeneracy[i], ps.theta[i],
                                  ps.baryon[i], ps.strange[i], ps.charge[i], {}});
    }
    return species;
}

void apply_hadron_gas(Surface& surface, HadronGas& gas, ParticleSystem& all_particles,
                      const NumericalIntegrator& integrator, const AnaOptions& opt,
                      std::vector<Species>& species)
{
    if (!gas.is_qvdw()) return;

    gas.map_species(all_particles);
    ParticleSystem selected;                       // the requested species, for their ideal densities
    for (Species& sp : species) {
        all_particles.copy_particle(sp.index, selected);
        sp.gas_factor.assign(surface.npoints, 1.0);
    }

    for (int i = 0; i < surface.npoints; ++i) {
        if (opt.skip_negative_udsigma && surface.u_dot_dsigma[i] <= 0.0) continue;
        HRGState state{surface.T[i], surface.muB[i], surface.muQ[i], surface.muS[i]};
        gas.calculate_particle_number(all_particles, state, surface.E[i], surface.rhoB[i], integrator);
        surface.set_state(i, state.T, state.muB, state.muQ, state.muS);
        selected.calculate_particle_number(state.T, state.muB, state.muQ, state.muS, integrator);
        for (size_t k = 0; k < species.size(); ++k) {
            const double n_gas   = all_particles.equilibrium_density[species[k].index];
            const double n_ideal = selected.equilibrium_density[k];
            species[k].gas_factor[i] = (n_ideal > 0.0) ? n_gas / n_ideal : 0.0;
        }
    }
    if (gas.uses_matching())
        std::cout << "QvdW matching: " << gas.outside_cells() << " cells outside the gas's (e, nB) domain\n";
}

std::vector<Cell> load_cells(const Surface& surface, const AnaOptions& opt, const DeltaFCoefficients& coeffs)
{
    std::vector<Cell> cells;
    cells.reserve(surface.npoints);
    long without_coefficients = 0;
    for (int i = 0; i < surface.npoints; ++i) {
        const FluidCell s = surface.get_cell(i);   // (T, mu) after apply_hadron_gas
        Cell c;
        c.index = i;
        c.x = s.x; c.y = s.y; c.eta = s.eta;
        c.tau = s.tau;
        c.g_nn = opt.cartesian ? 1.0 : s.tau * s.tau;
        c.T = s.T;
        c.E = s.E;
        c.P = s.P;
        c.muB = s.muB; c.muS = s.muS; c.muQ = s.muQ;
        c.Pi = opt.bulk ? s.bulk : 0.0;
        c.u    = {s.ut, s.ux, s.uy, s.ueta};
        c.dsig = {s.dsigma_t, s.dsigma_x, s.dsigma_y, s.dsigma_eta};
        c.pi   = {s.shv_tt, s.shv_tx, s.shv_ty, s.shv_teta,
                  s.shv_xx, s.shv_xy, s.shv_xeta,
                  s.shv_yy, s.shv_yeta, s.shv_etaeta};
        c.VB = {s.diff_B0, s.diff_Bx, s.diff_By, s.diff_Beta};
        c.VQ = {s.diff_Q0, s.diff_Qx, s.diff_Qy, s.diff_Qeta};
        c.VS = {s.diff_S0, s.diff_Sx, s.diff_Sy, s.diff_Seta};

        const double udsig = dot_mixed(c.u, c.dsig);
        if (opt.skip_negative_udsigma && udsig <= 0.0) continue;
        // In the LRF dsigma = (u.dsigma, dsigma_space), so |dsigma_space|^2 = (u.dsigma)^2 - dsigma.dsigma
        c.dsig_envelope = std::abs(udsig)
                        + std::sqrt(std::max(0.0, udsig * udsig - dot_lower(c.g_nn, c.dsig, c.dsig)));

        if ((opt.bulk || opt.diffusion) && DeltaFCoefficients::in_grid(c.T, c.muB, c.muQ, c.muS)) {
            if (opt.bulk && opt.bulk_ce)  c.ce_bulk   = coeffs.ce_bulk(c.T, c.muB, c.muQ, c.muS);
            if (opt.bulk && !opt.bulk_ce) c.grad_bulk = coeffs.grad_bulk(c.T, c.muB, c.muQ, c.muS);
            if (opt.diffusion)            c.grad_diffusion = coeffs.diffusion(c.T, c.muB, c.muQ, c.muS);
            // next to a NaN grid point of the tables: no correction, as in the sampler
            bool missing = false;
            if (!DeltaFCoefficients::all_finite(c.ce_bulk))        { c.ce_bulk = CEBulk{};               missing = true; }
            if (!DeltaFCoefficients::all_finite(c.grad_bulk))      { c.grad_bulk = GradBulk{};           missing = true; }
            if (!DeltaFCoefficients::all_finite(c.grad_diffusion)) { c.grad_diffusion = GradDiffusion{}; missing = true; }
            if (missing) ++without_coefficients;
        }
        cells.push_back(c);
    }
    std::cout << "Cells used: " << cells.size() << " of " << surface.npoints << "\n";
    if (without_coefficients > 0)
        std::cerr << "Warning: " << without_coefficients << " of " << cells.size() << " cells have (T, mu) next to"
                  << " delta-f table points without coefficients (NaN); they get no bulk and diffusion delta-f.\n";
    return cells;
}
