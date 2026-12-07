// main_ana.cpp
// Analytical Cooper-Frye integrator: d^3N/(dy pT dpT dphi) of one species over a
// freeze-out surface, with shear, bulk and diffusion delta-f, on the same surface
// file, particle list and tables as the sampler.
//
//   options.h        the config keys
//   geometry.h       Milne 4-vectors and contractions
//   cell.h           the surface cells as the integrand sees them
//   distribution.h   f0 + delta_f
//   cooper_frye.h    the integrals

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
  #include <omp.h>
#endif

#include "settings.h"
#include "surface.h"
#include "particle_system.h"
#include "tables.h"

#include "cell.h"
#include "cooper_frye.h"
#include "distribution.h"
#include "options.h"

static Species find_species(const ParticleSystem& ps, int pid)
{
    for (int i = 0; i < ps.nparticles; ++i)
        if (ps.pid[i] == pid)
            return Species{pid, ps.mass[i], ps.spin_degeneracy[i], ps.theta[i],
                           ps.baryon[i], ps.strange[i], ps.charge[i]};
    throw std::runtime_error("PID " + std::to_string(pid) + " not found in pdg.dat");
}

// "<base>_y+0.500<ext>" for the slices of a rapidity scan
static std::string scan_file_name(const std::string& outbase, double y)
{
    std::ostringstream tag;
    tag << "_y" << std::showpos << std::fixed << std::setprecision(3) << y;
    const auto dot = outbase.find_last_of('.');
    if (dot == std::string::npos) return outbase + tag.str();
    return outbase.substr(0, dot) + tag.str() + outbase.substr(dot);
}

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " config.cfg\n";
        return 1;
    }

    Settings cfg(argv[1]);
    const AnaOptions opt(cfg);
    const std::string tables_path = cfg.get_string("tables_path");

    Surface surface(cfg.get_string("input_file"), cfg);
    surface.read_data();
    std::cout << "Surface loaded: npoints=" << surface.npoints << "\n";

    ParticleSystem ps;
    ps.read_particle_list(tables_path + "/pdg.dat");
    const Species sp = find_species(ps, opt.pid);
    std::cout << "Particle PID=" << sp.pid
              << "  m=" << sp.m << "  g=" << sp.g << "  B=" << sp.B << "  S=" << sp.S << "  Q=" << sp.Q
              << "  sign=" << sp.sign << "\n";
    std::cout << "dimension=" << opt.dimension
              << "  delta_f: shear=" << opt.shear << "  bulk=" << opt.bulk << "  diffusion=" << opt.diffusion << "\n";

    // Grad coefficients for bulk and diffusion delta-f, interpolated once per cell.
    Table4D coeff_table;
    if (opt.bulk || opt.diffusion) coeff_table.load_from_file(tables_path + "/grad_coeffs.dat", 14);
    const std::vector<Cell> cells = load_cells(surface, opt, coeff_table);

#ifdef _OPENMP
    if (opt.omp_threads > 0) omp_set_num_threads(opt.omp_threads);
    std::cout << "OpenMP enabled. max_threads=" << omp_get_max_threads() << "\n";
#endif

    const CooperFrye cooper_frye(cells, opt);

    // --- spatial_map=true: write the per-cell inward/outward flux map and exit ---
    if (opt.spatial_map) {
        cooper_frye.write_flux_map(sp, opt.output_file);
        return 0;
    }

    // --- one file per rapidity ("_y{+value}" tags with y_scan) ---
    for (size_t iy = 0; iy < opt.y_grid.size(); ++iy) {
        const double y = opt.y_grid[iy];
        std::cout << "=== y = " << y << "  (" << (iy + 1) << "/" << opt.y_grid.size() << ") ===\n";

        const auto dN = cooper_frye.spectrum(sp, y);

        const std::string outname = opt.y_scan ? scan_file_name(opt.output_file, y) : opt.output_file;
        std::ofstream out(outname);
        out << std::setprecision(16);
        out << "# pid " << sp.pid << "  y " << y << "\n";
        out << "# columns: pT  phi  d3N_dy_pTdpT_dphi\n";
        for (size_t ipt = 0; ipt < opt.pT_grid.size(); ++ipt) {
            for (size_t iph = 0; iph < opt.phi_grid.size(); ++iph)
                out << opt.pT_grid[ipt] << " " << opt.phi_grid[iph] << " " << dN[ipt][iph] << "\n";
            out << "\n";
        }
        std::cout << "Wrote: " << outname << "\n";
    }
    return 0;
}
