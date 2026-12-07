#ifndef ANA_OPTIONS_H
#define ANA_OPTIONS_H

#include <string>
#include <vector>

#include "settings.h"

/// n uniformly spaced points from a to b inclusive (n >= 2).
std::vector<double> linspace(double a, double b, int n);

/// Trapezoid weights for a uniform grid.
std::vector<double> trapezoid_weights(const std::vector<double>& grid);

/// Simpson weights for a uniform grid with an odd number of points (trapezoid otherwise).
std::vector<double> simpson_weights(const std::vector<double>& grid);

/// Everything main_ana reads from the config file (keys and defaults in options.cpp).
/// The surface reader, the hadron gas and the delta-f tables read their own keys
/// from the same file, exactly as in the sampler.
struct AnaOptions {
    explicit AnaOptions(const Settings& cfg);

    // ---- the surface (sampler keys) ----
    int  dimension;                   // 2: boost-invariant cells, integrated over eta_s; 3: each cell at its own eta_s
    bool cartesian;                   // coordinate_system cartesian: cells in (t, x, y, z); dimension 3 only
    bool skip_negative_udsigma;       // leave out cells with u.dsigma <= 0, as the sampler does by default

    // ---- delta-f (sampler keys) ----
    bool shear, bulk, diffusion;
    bool bulk_ce;                     // delta_f_bulk_form ce: Chapman-Enskog bulk instead of Grad
    bool normalize;                   // clamp |delta_f| <= f0
    // true: f is limited to what the sampler's acceptance probability (<= 1) can
    // deliver, so the result is what the sampler should produce; false: exact Cooper-Frye
    bool acceptance_cap;

    // ---- what to compute ----
    std::vector<int> pids;                   // species ("pids 211 -211 2212", or one "pid")
    std::vector<double> pT_grid, phi_grid;   // phi uniform and periodic on [0, 2 pi)
    std::vector<double> y_grid;              // particle rapidities: "y", or the y_min..y_max grid with y_scan
    std::vector<double> eta_grid;            // dimension 2: space-time rapidity integration grid

    // spatial_map: per-cell inward/outward flux instead of the spectrum
    bool spatial_map;
    std::vector<double> map_y_grid;          // particle rapidity integration grid of the map

    std::string output_file;          // ana_output_file, else output_file; see output_name()
    int omp_threads;                  // 0: OpenMP default
    long long progress_step;          // print progress every N (pT, phi) points; <= 0: every 10%

    /// "<output_file base>_<tag><extension>", e.g. out.dat -> out_pid211.dat
    std::string output_name(const std::string& tag) const;
};

#endif // ANA_OPTIONS_H
