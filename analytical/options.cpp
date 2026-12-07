#include "options.h"

#include <cmath>
#include <stdexcept>

static double get_or(const Settings& cfg, const std::string& key, double def)
{ return cfg.has_key(key) ? cfg.get_double(key) : def; }
static int get_or(const Settings& cfg, const std::string& key, int def)
{ return cfg.has_key(key) ? cfg.get_int(key) : def; }
static bool get_or(const Settings& cfg, const std::string& key, bool def)
{ return cfg.has_key(key) ? cfg.get_bool(key) : def; }

std::vector<double> linspace(double a, double b, int n)
{
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i) v[i] = a + (b - a) * double(i) / double(n - 1);
    return v;
}

std::vector<double> trapezoid_weights(const std::vector<double>& grid)
{
    const double h = (grid.back() - grid.front()) / double(grid.size() - 1);
    std::vector<double> w(grid.size(), h);
    w.front() = w.back() = 0.5 * h;
    return w;
}

AnaOptions::AnaOptions(const Settings& cfg)
{
    dimension = get_or(cfg, "dimension", 2);
    pid       = get_or(cfg, "pid", 211);

    shear            = get_or(cfg, "delta_f_shear",     false);
    bulk             = get_or(cfg, "delta_f_bulk",      false);
    diffusion        = get_or(cfg, "delta_f_diffusion", false);
    normalize        = get_or(cfg, "normalize_deltaf",  false);
    include_negative = get_or(cfg, "include_negative",  false);

    pT_grid = linspace(get_or(cfg, "pT_min", 0.0), get_or(cfg, "pT_max", 3.0), get_or(cfg, "n_pT", 60));
    const int n_phi = get_or(cfg, "n_phi", 48);
    phi_grid.resize(n_phi);
    for (int i = 0; i < n_phi; ++i) phi_grid[i] = 2.0 * M_PI * double(i) / double(n_phi);

    // One rapidity "y" by default; with y_scan, y_min..y_max over n_y points.
    y_scan = get_or(cfg, "y_scan", false);
    y_grid = {get_or(cfg, "y", 0.0)};
    if (y_scan) {
        const int n_y = get_or(cfg, "n_y", 13);
        if (n_y < 2) throw std::runtime_error("y_scan needs n_y >= 2");
        y_grid = linspace(get_or(cfg, "y_min", -3.0), get_or(cfg, "y_max", 3.0), n_y);
    }

    eta_grid = linspace(get_or(cfg, "eta_min", -5.0), get_or(cfg, "eta_max", +5.0),
                        get_or(cfg, "n_eta_trap", 40) + 1);

    spatial_map = get_or(cfg, "spatial_map", false);
    if (spatial_map) {
        const int n_y = get_or(cfg, "n_y", 81);
        if (n_y < 2) throw std::runtime_error("spatial_map needs n_y >= 2");
        map_y_grid = linspace(get_or(cfg, "y_min", -5.0), get_or(cfg, "y_max", 5.0), n_y);
    }

    output_file = cfg.has_key("output_file") ? cfg.get_string("output_file")
                : (spatial_map ? "spatial_map_pid" : "dN_dy_pTdpT_dphi_pid") + std::to_string(pid) + ".dat";
    omp_threads   = get_or(cfg, "omp_threads", 0);
    progress_step = get_or(cfg, "progress_step", 0);
}
