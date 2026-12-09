#ifndef DELTAF_COEFFICIENTS_H
#define DELTAF_COEFFICIENTS_H

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

#include "settings.h"
#include "tables.h"

// Coefficients of delta f / (f0 f0~) at one (T, mu) point, in the notation of the
// formulas in deltaf_corrections.h. Written by deltaf_coeff_generator.

/// Grad (14-moment) bulk: Pi [ A_T m^2 + A_E E_p^2 + E_p (A_b b + A_q q + A_s s) ]
struct GradBulk { double A_T = 0, A_E = 0, A_b = 0, A_q = 0, A_s = 0; };

/// Chapman-Enskog (RTA) bulk: Pi [ C_m m^2 / E_p + C_E E_p + C_b b + C_q q + C_s s ]
struct CEBulk { double C_m = 0, C_E = 0, C_b = 0, C_q = 0, C_s = 0; };

/// Grad diffusion: sum_a q_a (A_V_ab V_b . p) + E_p (A_q_b V_b . p), symmetric A_V
struct GradDiffusion {
    double A_V_bb = 0, A_V_bq = 0, A_V_bs = 0, A_V_qq = 0, A_V_qs = 0, A_V_ss = 0;
    double A_q_b = 0, A_q_q = 0, A_q_s = 0;
};

/**
 * The delta-f coefficient tables on their (muB, muQ, muS, T) grid:
 *   <tables_path>/grad_coeffs[_<label>].dat   Grad bulk and diffusion, always loaded
 *   <tables_path>/ce_coeffs[_<label>].dat     Chapman-Enskog bulk, loaded if delta_f_bulk_form is ce
 * <label> is the value of delta_f_charges (the generator's charge_label), if given.
 * The sampler and the analytical Cooper-Frye code both read them through this class.
 */
class DeltaFCoefficients {
public:
    void load(const Settings& settings, const std::string& tables_path) {
        // delta_f_charges <label>: the tables written by deltaf_coeff_generator with
        // charge_label <label>, i.e. matched to those charges only (B, BS or BSQ).
        // Without the key: grad_coeffs.dat and ce_coeffs.dat.
        const std::string suffix = settings.has_key("delta_f_charges") ? "_" + settings.get_string("delta_f_charges") : "";
        const std::string grad_file = tables_path + "/grad_coeffs" + suffix + ".dat";
        const std::string ce_file = tables_path + "/ce_coeffs" + suffix + ".dat";
        grad_table_.load_from_file(grad_file, 14);
        std::cout << "Delta-f coefficients: " << grad_file << std::endl;
        warn_about_nan(grad_file, grad_table_.nonfinite_points());
        const std::string form = settings.has_key("delta_f_bulk_form") ? settings.get_string("delta_f_bulk_form") : "grad";
        if (form == "ce") {
            ce_table_.load_from_file(ce_file, 22, {0, 1, 2, 3, 4});   // keep C_m, C_E, C_b, C_q, C_s
            bulk_is_ce_ = true;
            std::cout << "Bulk delta-f form: Chapman-Enskog (" << ce_file << ")" << std::endl;
            warn_about_nan(ce_file, ce_table_.nonfinite_points());
        } else if (form != "grad") {
            throw std::runtime_error("delta_f_bulk_form must be grad or ce");
        }
    }

    /// Bulk delta-f uses the Chapman-Enskog form (delta_f_bulk_form ce) instead of Grad.
    bool bulk_is_ce() const { return bulk_is_ce_; }

    /// Coefficients that interpolate to NaN come from a grid point the generator wrote as NaN:
    /// no ideal hadron gas there (a meson's chemical potential reaches its mass), or no
    /// solution. The corrections are then 0 (deltaf_corrections.h), and the sampler reports
    /// how many cells this concerns.
    static bool all_finite(const GradBulk& c) {
        return std::isfinite(c.A_T) && std::isfinite(c.A_E) && std::isfinite(c.A_b) && std::isfinite(c.A_q)
               && std::isfinite(c.A_s);
    }
    static bool all_finite(const CEBulk& c) {
        return std::isfinite(c.C_m) && std::isfinite(c.C_E) && std::isfinite(c.C_b) && std::isfinite(c.C_q)
               && std::isfinite(c.C_s);
    }
    static bool all_finite(const GradDiffusion& c) {
        return std::isfinite(c.A_V_bb) && std::isfinite(c.A_V_bq) && std::isfinite(c.A_V_bs)
               && std::isfinite(c.A_V_qq) && std::isfinite(c.A_V_qs) && std::isfinite(c.A_V_ss)
               && std::isfinite(c.A_q_b) && std::isfinite(c.A_q_q) && std::isfinite(c.A_q_s);
    }

    /// True if the bulk (need_bulk) or diffusion (need_diffusion) coefficients at (T, mu) are
    /// missing: the point is inside the grid but next to a NaN grid point.
    bool missing_at(double T, double muB, double muQ, double muS, bool need_bulk, bool need_diffusion) const {
        if (!in_grid(T, muB, muQ, muS)) return false;   // outside the grid: no correction anyway
        if (need_bulk && (bulk_is_ce_ ? !all_finite(ce_bulk(T, muB, muQ, muS))
                                      : !all_finite(grad_bulk(T, muB, muQ, muS))))
            return true;
        return need_diffusion && !all_finite(diffusion(T, muB, muQ, muS));
    }

    /// The tables cover T in [0.1, 0.3] GeV and |mu| <= 2 GeV. Outside there is no
    /// bulk or diffusion correction; the getters below must not be called there.
    static bool in_grid(double T, double muB, double muQ, double muS) {
        return T >= 0.1 && T <= 0.3 &&
               std::abs(muB) <= 2.0 && std::abs(muQ) <= 2.0 && std::abs(muS) <= 2.0;
    }

    GradBulk grad_bulk(double T, double muB, double muQ, double muS) const {
        GradBulk c;
        c.A_T = grad_table_.interpolate(muB, muQ, muS, T, 0);
        c.A_E = grad_table_.interpolate(muB, muQ, muS, T, 1);
        c.A_b = grad_table_.interpolate(muB, muQ, muS, T, 2);
        c.A_q = grad_table_.interpolate(muB, muQ, muS, T, 3);
        c.A_s = grad_table_.interpolate(muB, muQ, muS, T, 4);
        return c;
    }

    CEBulk ce_bulk(double T, double muB, double muQ, double muS) const {
        CEBulk c;
        c.C_m = ce_table_.interpolate(muB, muQ, muS, T, 0);
        c.C_E = ce_table_.interpolate(muB, muQ, muS, T, 1);
        c.C_b = ce_table_.interpolate(muB, muQ, muS, T, 2);
        c.C_q = ce_table_.interpolate(muB, muQ, muS, T, 3);
        c.C_s = ce_table_.interpolate(muB, muQ, muS, T, 4);
        return c;
    }

    GradDiffusion diffusion(double T, double muB, double muQ, double muS) const {
        GradDiffusion c;
        c.A_V_bb = grad_table_.interpolate(muB, muQ, muS, T, 5);
        c.A_V_bq = grad_table_.interpolate(muB, muQ, muS, T, 6);
        c.A_V_bs = grad_table_.interpolate(muB, muQ, muS, T, 7);
        c.A_V_qq = grad_table_.interpolate(muB, muQ, muS, T, 8);
        c.A_V_qs = grad_table_.interpolate(muB, muQ, muS, T, 9);
        c.A_V_ss = grad_table_.interpolate(muB, muQ, muS, T, 10);
        c.A_q_b  = grad_table_.interpolate(muB, muQ, muS, T, 11);
        c.A_q_q  = grad_table_.interpolate(muB, muQ, muS, T, 12);
        c.A_q_s  = grad_table_.interpolate(muB, muQ, muS, T, 13);
        return c;
    }

private:
    static void warn_about_nan(const std::string& file, long long points) {
        if (points > 0)
            std::cerr << "Warning: " << file << " has " << points << " grid points without coefficients (NaN):"
                      << " no ideal hadron gas there (a meson's chemical potential reaches its mass) or no"
                      << " solution. Cells next to them get no bulk or diffusion delta-f." << std::endl;
    }

    Table4D grad_table_;   // 14 columns: 0-4 Grad bulk, 5-13 diffusion
    Table4D ce_table_;     // 5 columns kept of ce_coeffs.dat: C_m, C_E, C_b, C_q, C_s
    bool bulk_is_ce_ = false;
};

#endif // DELTAF_COEFFICIENTS_H
