#include "hadron_gas.h"

#include <stdexcept>

void HadronGas::load(const Settings& settings, const std::string& tables_path)
{
    const std::string hrg = settings.has_key("hrg_model") ? settings.get_string("hrg_model") : "ideal";
    if (hrg != "ideal" && hrg != "qvdw")
        throw std::runtime_error("Unknown hrg_model '" + hrg + "'; expected 'ideal' or 'qvdw'.");
    if (hrg == "qvdw") {
        const std::string path = settings.has_key("qvdw_table") ? settings.get_string("qvdw_table") : tables_path + "/qvdw_hrg.dat";
        const bool match = settings.has_key("qvdw_match_tmu") && settings.get_bool("qvdw_match_tmu");
        const std::string pol = settings.has_key("qvdw_outside_policy") ? settings.get_string("qvdw_outside_policy") : "edge";
        if (pol != "edge" && pol != "hydro") throw std::runtime_error("qvdw_outside_policy must be edge or hydro");
        table_.configure(path, match, pol == "hydro",
                         settings.has_key("qvdw_inverse_ne") ? settings.get_int("qvdw_inverse_ne") : 300,
                         settings.has_key("qvdw_inverse_nn") ? settings.get_int("qvdw_inverse_nn") : 400);
        qvdw_ = true;
    }
}

void HadronGas::map_species(const ParticleSystem& ps)
{
    if (qvdw_) table_.map_species(ps.pid);
}

double HadronGas::calculate_particle_number(ParticleSystem& ps, HRGState& state, double e, double nB,
                                            const NumericalIntegrator& integrator)
{
    if (qvdw_) return table_.calculate_particle_number(ps, state, e, nB);   // reads the table; may change `state`
    return ps.calculate_particle_number(state.T, state.muB, state.muQ, state.muS, integrator);
}
