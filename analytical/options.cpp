#include "options.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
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

std::vector<double> simpson_weights(const std::vector<double>& grid)
{
    if (grid.size() < 3 || grid.size() % 2 == 0) return trapezoid_weights(grid);
    const double h = (grid.back() - grid.front()) / double(grid.size() - 1);
    std::vector<double> w(grid.size());
    for (size_t i = 0; i < grid.size(); ++i) w[i] = (i % 2 ? 4.0 : 2.0) * h / 3.0;
    w.front() = w.back() = h / 3.0;
    return w;
}

AnaOptions::AnaOptions(const Settings& cfg)
{
    // ---- the surface ----
    dimension = get_or(cfg, "dimension", 2);
    cartesian = cfg.has_key("coordinate_system") && cfg.get_string("coordinate_system") == "cartesian";
    if (cartesian && dimension == 2) throw std::runtime_error("Cannot use cartesian coordinates in 2D.");
    skip_negative_udsigma = get_or(cfg, "skip_negative_udsigma", true);

    // ---- delta-f ----
    shear     = get_or(cfg, "delta_f_shear",     false);
    bulk      = get_or(cfg, "delta_f_bulk",      false);
    diffusion = get_or(cfg, "delta_f_diffusion", false);
    bulk_ce   = cfg.has_key("delta_f_bulk_form") && cfg.get_string("delta_f_bulk_form") == "ce";
    normalize = get_or(cfg, "normalize_deltaf",  false);
    acceptance_cap = get_or(cfg, "acceptance_cap", true);
    if (cfg.has_key("include_negative"))
        std::cout << "Note: include_negative is no longer used; the p.dsigma > 0 and < 0 parts are written separately.\n";

    // ---- species: "pids 211 -211 2212" (spaces or commas), or one "pid" ----
    if (cfg.has_key("pids")) {
        std::string list = cfg.get_string("pids");
        std::replace(list.begin(), list.end(), ',', ' ');
        std::istringstream in(list);
        for (int pid; in >> pid; ) pids.push_back(pid);
        if (pids.empty()) throw std::runtime_error("pids: no species given");
    } else {
        pids = {get_or(cfg, "pid", 211)};
    }

    // ---- momentum grids ----
    pT_grid = linspace(get_or(cfg, "pT_min", 0.0), get_or(cfg, "pT_max", 3.0), get_or(cfg, "n_pT", 61));
    const int n_phi = get_or(cfg, "n_phi", 48);
    phi_grid.resize(n_phi);
    for (int i = 0; i < n_phi; ++i) phi_grid[i] = 2.0 * M_PI * double(i) / double(n_phi);

    // One rapidity "y" by default; with y_scan, y_min..y_max over n_y points.
    y_grid = {get_or(cfg, "y", 0.0)};
    if (get_or(cfg, "y_scan", false)) {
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

    // ana_output_file lets one config drive the sampler (output_file) and this code
    output_file = cfg.has_key("ana_output_file") ? cfg.get_string("ana_output_file")
                : cfg.has_key("output_file")     ? cfg.get_string("output_file")
                : "analytical.dat";
    omp_threads   = get_or(cfg, "omp_threads", 0);
    progress_step = get_or(cfg, "progress_step", 0);
}

std::string AnaOptions::output_name(const std::string& tag) const
{
    const auto slash = output_file.find_last_of('/');
    const auto dot   = output_file.find_last_of('.');
    if (dot == std::string::npos || (slash != std::string::npos && dot < slash))
        return output_file + "_" + tag;
    return output_file.substr(0, dot) + "_" + tag + output_file.substr(dot);
}
