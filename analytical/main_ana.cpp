// main_ana.cpp
// Analytical Cooper-Frye integrator: what the sampler's regular (unconstrained)
// sampling should produce on a freeze-out surface. It reads the same config keys,
// surface file, particle list, hadron gas and delta-f tables as the sampler, through
// the same classes; the integral itself is independent of the sampler's code.
//
//   options.h        the config keys
//   geometry.h       4-vectors and contractions (Milne or cartesian)
//   cell.h           the species and the surface cells as the integrand sees them
//   distribution.h   f0 + delta_f
//   cooper_frye.h    the integrals
//
// Output, with <out> = ana_output_file (or output_file) without its extension:
//   <out>_pid<pid>.dat   y pT phi d3N_pos d3N_neg : d^3N/(dy pT dpT dphi), one block per y
//   <out>_yields.dat     pid y dNdy_pos dNdy_neg mean_pT_pos
// or, with spatial_map, <out>_pid<pid>.dat = the per-cell inward/outward flux map.

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
  #include <omp.h>
#endif

#include "deltaf_coefficients.h"
#include "hadron_gas.h"
#include "numerical_integrator.h"
#include "particle_system.h"
#include "settings.h"
#include "surface.h"

#include "cell.h"
#include "cooper_frye.h"
#include "options.h"

static int run(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " config.cfg\n";
        return 1;
    }

    Settings cfg(argv[1]);
    const AnaOptions opt(cfg);
    const std::string tables_path = cfg.get_string("tables_path");

    // ---- inputs, read as the sampler reads them ----
    Surface surface(cfg.get_string("input_file"), cfg);
    surface.read_data();
    std::cout << "Surface loaded: npoints=" << surface.npoints << "\n";

    ParticleSystem particles;
    particles.read_particle_list(tables_path + "/pdg.dat");
    std::vector<Species> species = find_species(particles, opt.pids);

    HadronGas gas;
    gas.load(cfg, tables_path);
    if (gas.is_qvdw()) {
        NumericalIntegrator integrator;            // for the ideal densities
        integrator.load_integration_tables(tables_path + "/gauss_laguerre_a0.dat", "laguerre", 0);
        integrator.load_integration_tables(tables_path + "/gauss_laguerre_a1.dat", "laguerre", 1);
        std::cout << "\n";
        apply_hadron_gas(surface, gas, particles, integrator, opt, species);
    }

    DeltaFCoefficients coeffs;
    if (opt.bulk || opt.diffusion) coeffs.load(cfg, tables_path);

    const std::vector<Cell> cells = load_cells(surface, opt, coeffs);
    std::cout << "dimension=" << opt.dimension << (opt.cartesian ? " (cartesian)" : "")
              << "  hadron gas: " << (gas.is_qvdw() ? "qvdw" : "ideal")
              << "  delta_f: shear=" << opt.shear << "  bulk=" << opt.bulk << (opt.bulk && opt.bulk_ce ? " (ce)" : "")
              << "  diffusion=" << opt.diffusion << "  acceptance_cap=" << opt.acceptance_cap << "\n";

#ifdef _OPENMP
    if (opt.omp_threads > 0) omp_set_num_threads(opt.omp_threads);
    std::cout << "OpenMP enabled. max_threads=" << omp_get_max_threads() << "\n";
#endif

    const CooperFrye cooper_frye(cells, opt);

    // ---- spatial_map: the per-cell inward/outward flux map of each species ----
    if (opt.spatial_map) {
        for (const Species& sp : species)
            cooper_frye.write_flux_map(sp, opt.output_name("pid" + std::to_string(sp.pid)));
        return 0;
    }

    // ---- spectra and yields of each species at each rapidity ----
    std::ofstream yields(opt.output_name("yields"));
    yields << std::setprecision(16);
    yields << "# pT- and phi-integrated (pT up to " << opt.pT_grid.back() << " GeV); pos/neg: p.dsigma > 0 / < 0\n";
    yields << "# columns: pid  y  dNdy_pos  dNdy_neg  mean_pT_pos\n";

    for (const Species& sp : species) {
        std::cout << "=== pid " << sp.pid << "  m=" << sp.m << "  g=" << sp.g
                  << "  B=" << sp.B << "  S=" << sp.S << "  Q=" << sp.Q << "  sign=" << sp.sign << " ===\n";

        const std::string outname = opt.output_name("pid" + std::to_string(sp.pid));
        std::ofstream out(outname);
        out << std::setprecision(16);
        out << "# pid " << sp.pid << "\n";
        out << "# columns: y  pT  phi  d3N_pos  d3N_neg   [d^3N / (dy pT dpT dphi), GeV^-2; pos/neg: p.dsigma > 0 / < 0]\n";

        for (double y : opt.y_grid) {
            const Spectrum s = cooper_frye.spectrum(sp, y);
            for (size_t ipt = 0; ipt < opt.pT_grid.size(); ++ipt) {
                for (size_t iph = 0; iph < opt.phi_grid.size(); ++iph)
                    out << y << " " << opt.pT_grid[ipt] << " " << opt.phi_grid[iph] << " "
                        << s.pos[ipt][iph] << " " << s.neg[ipt][iph] << "\n";
                out << "\n";
            }
            const Yield yld = cooper_frye.integrate(s);
            yields << sp.pid << " " << y << " " << yld.dNdy_pos << " " << yld.dNdy_neg << " " << yld.mean_pT_pos << "\n";
            std::cout << std::defaultfloat << std::setprecision(6) << "pid " << sp.pid << "  y = " << y
                      << ":  dN/dy = " << yld.dNdy_pos << "  (negative part " << yld.dNdy_neg
                      << "),  <pT> = " << yld.mean_pT_pos << " GeV\n";
        }
        std::cout << "Wrote: " << outname << "\n";
    }
    std::cout << "Wrote: " << opt.output_name("yields") << "\n";
    return 0;
}

int main(int argc, char** argv)
{
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "\nFATAL: " << e.what() << std::endl;
        return 1;
    }
}
