#ifndef ANA_OPTIONS_H
#define ANA_OPTIONS_H

#include <string>
#include <vector>

#include "settings.h"

/// n uniformly spaced points from a to b inclusive (n >= 2).
std::vector<double> linspace(double a, double b, int n);

/// Trapezoid weights for a uniform grid.
std::vector<double> trapezoid_weights(const std::vector<double>& grid);

/// Everything main_ana reads from the config file (keys and defaults in options.cpp).
/// The surface reader and the tables read their own keys from the same file.
struct AnaOptions {
    explicit AnaOptions(const Settings& cfg);

    int dimension;                    // 2: boost-invariant cells, integrated over eta_s; 3: each cell at its own eta_s
    int pid;                          // species

    // delta-f
    bool shear, bulk, diffusion;
    bool normalize;                   // clamp |delta_f| <= f0
    bool include_negative;            // keep p.dsigma < 0 contributions

    // momentum grid
    std::vector<double> pT_grid, phi_grid;   // phi uniform and periodic on [0, 2 pi)
    std::vector<double> y_grid;              // particle rapidities: "y", or the y_min..y_max grid with y_scan
    bool y_scan;
    std::vector<double> eta_grid;            // dimension 2: space-time rapidity integration grid

    // spatial_map: per-cell inward/outward flux instead of the spectrum
    bool spatial_map;
    std::vector<double> map_y_grid;          // particle rapidity integration grid of the map

    std::string output_file;
    int omp_threads;                  // 0: OpenMP default
    long long progress_step;          // print progress every N (pT, phi) points; <= 0: every 1%
};

#endif // ANA_OPTIONS_H
