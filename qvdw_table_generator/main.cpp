// qvdw_table_generator: run Thermal-FIST over a (T, muB) grid and write the hadron
// gas table the sampler reads (hrg_model qvdw). Usage: qvdw_table_generator config.dat
//
// Thermal-FIST is the MUSES hadron-resonance-gas module, so a table generated
// here with the same particle list, width scheme and vdW parameters as the
// equation of state the hydro ran on IS that equation of state's gas. Each node
// carries the state (muQ*, muS* from the nS = 0, nQ/nB constraints if requested),
// the gas's e and nB, and the primordial density of every species; the sampler
// solves nothing itself. Format: include/qvdw_table.h.
#include "qvdw_table.h"
#include "settings.h"

#include "HRGBase/ThermalModelIdeal.h"
#include "HRGBase/ThermalParticleSystem.h"
#include "HRGVDW/ThermalModelVDW.h"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace thermalfist;

namespace {

/// Thermal-FIST recognises the iSS list layout (the layout of tables/pdg.dat) by
/// a first line starting with "iSS", and reads the isospin column into an int,
/// so "0.5" or "1.0" there makes every particle line fail to parse (silently, to
/// an empty list). A marked copy with that column truncated is written next to
/// the output and loaded instead; FIST discards the value anyway. Particle lines
/// have 12 fields, decay lines 8, so the two are unambiguous.
std::string ensure_iss_marker(const std::string& list)
{
    std::ifstream in(list);
    if (!in) throw std::runtime_error("cannot open particle list " + list);
    const std::string marked = "particle_list.iss.dat";
    std::ofstream out(marked);
    out << "iSS  (" << list << ", normalised for Thermal-FIST)\n";
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        std::vector<std::string> f;
        for (std::string tok; ls >> tok; ) f.push_back(tok);
        if (f.size() == 12 && f[0] != "iSS") {
            const size_t dot = f[9].find('.');
            if (dot != std::string::npos) f[9] = f[9].substr(0, dot);
            if (f[9].empty() || f[9] == "-") f[9] = "0";
            for (size_t i = 0; i < f.size(); ++i) out << f[i] << (i + 1 == f.size() ? '\n' : ' ');
        } else if (f.empty() || f[0] != "iSS") {
            out << line << '\n';
        }
    }
    return marked;
}

/// One Thermal-FIST model instance (FIST objects are not thread-safe; each
/// OpenMP thread owns one).
struct FistInstance {
    std::unique_ptr<ThermalParticleSystem> tps;
    std::unique_ptr<ThermalModelBase> model;

    FistInstance(const std::string& list, const std::string& model_name, double a, double b,
                 const std::string& widths, bool quantum_stats, bool bsq, double charge_to_baryon)
    {
        tps.reset(new ThermalParticleSystem());
        tps->LoadList(list);
        if (tps->ComponentsNumber() == 0) throw std::runtime_error("Thermal-FIST read no species from " + list);
        if (model_name == "qvdw") {
            auto* vdw = new ThermalModelVDW(tps.get());
            // QvdW interactions between baryons and between antibaryons only
            // (Vovchenko, Gorenstein, Stoecker; as in Thermal-FIST's own example).
            const int N = tps->ComponentsNumber();
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const int B1 = tps->Particle(i).BaryonCharge(), B2 = tps->Particle(j).BaryonCharge();
                    const bool interacting = B1 * B2 > 0;
                    vdw->SetVirial(i, j, interacting ? b : 0.0);
                    vdw->SetAttraction(i, j, interacting ? a : 0.0);
                }
            model.reset(vdw);
        } else if (model_name == "ideal") {
            model.reset(new ThermalModelIdeal(tps.get()));
        } else {
            throw std::runtime_error("model must be ideal or qvdw");
        }
        if      (widths == "zero") model->SetUseWidth(ThermalParticle::ZeroWidth);
        else if (widths == "bw")   model->SetUseWidth(ThermalParticle::BWTwoGamma);
        else if (widths == "ebw")  model->SetUseWidth(ThermalParticle::eBW);
        else throw std::runtime_error("widths must be zero, bw or ebw");
        model->SetStatistics(quantum_stats);
        model->SetVolume(1000.0);
        if (bsq) {
            model->ConstrainMuS(true);
            model->ConstrainMuQ(true);
            model->SetQoverB(charge_to_baryon);
        } else {
            model->ConstrainMuS(false);
            model->ConstrainMuQ(false);
            model->SetStrangenessChemicalPotential(0.0);
            model->SetElectricChemicalPotential(0.0);
        }
        model->ConstrainMuC(false);
        model->SetCharmChemicalPotential(0.0);
    }
};

/// Write the two table files QvdWTable::load reads (format: include/qvdw_table.h).
/// `info`: the description lines, each starting with "# ".
void write_table(const std::string& dat_path, const std::string& info, const QvdWTable::Grid& grid,
                 const std::vector<long long>& pids, const std::vector<QvdWTable::Node>& nodes,
                 const std::vector<double>& densities)
{
    std::ofstream out(dat_path);
    if (!out) throw std::runtime_error("cannot write " + dat_path);
    out << std::setprecision(17) << info;
    out << "grid " << grid.n_T << ' ' << grid.T_min << ' ' << grid.T_max << ' '
        << grid.n_muB << ' ' << grid.muB_min << ' ' << grid.muB_max << '\n';
    out << "species " << pids.size();
    for (long long pid : pids) out << ' ' << pid;
    out << '\n';
    for (const QvdWTable::Node& n : nodes)
        out << n.state.T << ' ' << n.state.muB << ' ' << n.state.muQ << ' ' << n.state.muS << ' '
            << n.e << ' ' << n.nB << ' ' << n.ok << '\n';

    const std::string bin_path = QvdWTable::densities_file(dat_path);
    std::ofstream bin(bin_path, std::ios::binary);
    if (!bin) throw std::runtime_error("cannot write " + bin_path);
    bin.write(reinterpret_cast<const char*>(densities.data()), densities.size() * sizeof(double));
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " config.dat\n";
        return 1;
    }
    Settings cfg(argv[1]);
    const std::string tables_path = cfg.get_string("tables_path");
    const std::string list_in = cfg.has_key("particle_list") ? cfg.get_string("particle_list") : tables_path + "/pdg.dat";
    const std::string list = ensure_iss_marker(list_in);
    const std::string label = cfg.has_key("label") ? cfg.get_string("label") : std::string("default");
    const std::string model_name = cfg.has_key("model") ? cfg.get_string("model") : std::string("qvdw");

    double a = cfg.has_key("vdw_a") ? cfg.get_double("vdw_a") : 0.329;
    double b = cfg.has_key("vdw_b") ? cfg.get_double("vdw_b") : 3.42;
    if (model_name == "ideal") a = b = 0.0;
    const bool bsq = cfg.has_key("bsq_constraints") && cfg.get_bool("bsq_constraints");
    const double charge_to_baryon = cfg.has_key("charge_to_baryon") ? cfg.get_double("charge_to_baryon") : 0.4010;
    const std::string widths = cfg.has_key("widths") ? cfg.get_string("widths") : std::string("zero");
    const bool quantum_stats = !cfg.has_key("quantum_statistics") || cfg.get_bool("quantum_statistics");
    QvdWTable::Grid grid;
    grid.T_min   = cfg.has_key("T_min")   ? cfg.get_double("T_min")   : 0.070;
    grid.T_max   = cfg.has_key("T_max")   ? cfg.get_double("T_max")   : 0.200;
    grid.n_T     = cfg.has_key("T_pts")   ? cfg.get_int("T_pts")      : 60;
    grid.muB_min = cfg.has_key("muB_min") ? cfg.get_double("muB_min") : -0.500;
    grid.muB_max = cfg.has_key("muB_max") ? cfg.get_double("muB_max") :  1.300;
    grid.n_muB   = cfg.has_key("muB_pts") ? cfg.get_int("muB_pts")    : 210;
    // Above ~1.05 GeV the vdW gas is packing-limited (n -> 1/b): the charge densities
    // stop responding to muQ, muS, the constraint Jacobian is singular, and
    // Thermal-FIST's Broyden solve burns a minute or more per node before giving up
    // (measured: 0.3 s per node elsewhere, 70 s per node at muB = 1.1-1.3). Nodes
    // above bsq_muB_max keep the last converged (muQ*, muS*) of their T row instead.
    const double bsq_muB_max = cfg.has_key("bsq_muB_max") ? cfg.get_double("bsq_muB_max") : 1.05;

    // Species list and table skeleton from one instance.
    FistInstance ref(list, model_name, a, b, widths, quantum_stats, bsq, charge_to_baryon);
    std::vector<long long> pids;
    for (int i = 0; i < ref.tps->ComponentsNumber(); ++i) pids.push_back(ref.tps->Particle(i).PdgId());
    if (grid.n_T < 2 || grid.n_muB < 2) throw std::runtime_error("the grid needs at least 2 x 2 points");
    std::vector<QvdWTable::Node> nodes(static_cast<size_t>(grid.n_T) * grid.n_muB);   // node (i, j) at i * n_muB + j
    std::vector<double> densities(nodes.size() * pids.size(), 0.0);                    // node by node
    std::cout << "Grid " << grid.n_T << " x " << grid.n_muB << ", " << pids.size() << " species" << std::endl;
#ifdef _OPENMP
    std::cout << "OpenMP threads: " << omp_get_max_threads() << std::endl;
#endif
    const auto t0 = std::chrono::steady_clock::now();

    long failed = 0, carried = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(+:failed, carried)
#endif
    {
        FistInstance inst(list, model_name, a, b, widths, quantum_stats, bsq, charge_to_baryon);
        std::vector<double> dens;
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
        for (int i = 0; i < grid.n_T; ++i) {
            const double T = grid.T_at(i);
            // March along muB: FixParameters() starts from the previous node's
            // chemical potentials, so the constraint solve warm-starts.
            if (bsq) { inst.model->SetStrangenessChemicalPotential(0.0); inst.model->SetElectricChemicalPotential(0.0); }
            double lastQ = 0.0, lastS = 0.0;            // last converged constrained potentials on this row
            for (int j = 0; j < grid.n_muB; ++j) {
                const double muB = grid.muB_at(j);
                inst.model->SetTemperature(T);
                inst.model->SetBaryonChemicalPotential(muB);
                if (bsq && muB > bsq_muB_max) {
                    // packing-limited: carry the neighbour's potentials, no constraint solve
                    inst.model->ConstrainMuS(false);
                    inst.model->ConstrainMuQ(false);
                    inst.model->SetStrangenessChemicalPotential(lastS);
                    inst.model->SetElectricChemicalPotential(lastQ);
                    ++carried;
                } else if (bsq) {
                    inst.model->ConstrainMuS(true);
                    inst.model->ConstrainMuQ(true);
                }
                inst.model->FixParameters();            // solves muS*, muQ* if constrained
                inst.model->CalculateDensities();       // primordial densities, vdW self-consistency
                if (bsq && muB <= bsq_muB_max && inst.model->IsLastSolutionOK()) {
                    lastQ = inst.model->Parameters().muQ;
                    lastS = inst.model->Parameters().muS;
                }
                QvdWTable::Node& n = nodes[static_cast<size_t>(i) * grid.n_muB + j];
                n.state.T   = T;
                n.state.muB = muB;
                n.state.muQ = inst.model->Parameters().muQ;
                n.state.muS = inst.model->Parameters().muS;
                n.e  = inst.model->EnergyDensity();
                n.nB = inst.model->BaryonDensity();
                dens = inst.model->Densities();
                bool finite = std::isfinite(n.e) && std::isfinite(n.nB) && std::isfinite(n.state.muQ) && std::isfinite(n.state.muS);
                for (double d : dens) finite = finite && std::isfinite(d);
                n.ok = inst.model->IsLastSolutionOK() && finite;
                if (!finite) {   // a diverged solve: store zeros, never NaN, and flag the node
                    n.e = n.nB = 0.0; n.state.muQ = n.state.muS = 0.0;
                    std::fill(dens.begin(), dens.end(), 0.0);
                    // the model now holds garbage potentials; restart the march from the last good ones
                    inst.model->SetStrangenessChemicalPotential(lastS);
                    inst.model->SetElectricChemicalPotential(lastQ);
                }
                if (!n.ok) ++failed;
                if (dens.size() != pids.size()) throw std::runtime_error("species count changed between instances");
                std::copy(dens.begin(), dens.end(), densities.begin() + (static_cast<size_t>(i) * grid.n_muB + j) * pids.size());
            }
        }
    }

    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const std::string out = "qvdw_hrg_" + label + ".dat";
    std::ostringstream info;   // description lines of the table file
    info << "# QvdW hadron gas table, written by qvdw_table_generator\n"
         << "# model Thermal-FIST " << model_name << ", particle list " << list_in << "\n"
         << "# vdW a = " << a << " GeV fm^3, b = " << b << " fm^3; widths " << widths << "; "
         << (quantum_stats ? "quantum" : "Boltzmann") << " statistics\n";
    if (bsq) info << "# muQ, muS: nS = 0 and nQ = " << charge_to_baryon << " nB, solved for muB <= " << bsq_muB_max
                  << " GeV and carried along the T row above\n";
    else     info << "# muQ = muS = 0\n";
    write_table(out, info.str(), grid, pids, nodes, densities);
    QvdWTable written;
    written.load(out);   // read it back exactly as the sampler will
    std::cout << "Wrote " << out << " and " << QvdWTable::densities_file(out) << " in " << sec << " s; reads back as:\n  "
              << written.describe() << "\n";
    if (failed) std::cout << "  (" << failed << " nodes where Thermal-FIST reported no converged solution; flagged ok = 0)";
    if (carried) std::cout << "  (" << carried << " nodes above bsq_muB_max = " << bsq_muB_max << " GeV carry their row's last constrained muQ*, muS*)";
    std::cout << std::endl;
    return 0;
}
