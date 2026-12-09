#ifndef DELTAF_CORRECTIONS_H
#define DELTAF_CORRECTIONS_H

#include <cmath>
#include "lrf.h"
#include "integrands.h"
#include "settings.h"
#include "deltaf_coefficients.h"

// ======================================================
// Subfunctions: each one handles its own boosting
// ======================================================

// --- Shear correction ---
inline double df_shear(
    LRF& lrf,
    double tau_squared,
    const double pLRF[4],   // [E, px, py, pz]
    double T,
    double E,
    double s0,
    double P,
    double shv_tt, double shv_tx, double shv_ty, double shv_tn,
    double shv_xx, double shv_xy, double shv_xn,
    double shv_yy, double shv_yn,
    double shv_nn
) {
    // Load π^{μν} components in lab/Milne
    lrf.shv_tt = shv_tt; lrf.shv_tx = shv_tx; lrf.shv_ty = shv_ty; lrf.shv_tn = shv_tn;
    lrf.shv_xx = shv_xx; lrf.shv_xy = shv_xy; lrf.shv_xn = shv_xn;
    lrf.shv_yy = shv_yy; lrf.shv_yn = shv_yn;
    lrf.shv_nn = shv_nn;

    // Boost to LRF
    lrf.boost_pimunu_to_lrf(tau_squared);

    // Compute p_i p_j π^{ij} in LRF
    const double px = pLRF[1];
    const double py = pLRF[2];
    const double pz = pLRF[3];

    const double pimunu_pmu_pnu =
        px * px * lrf.shv_xx_lrf +
        py * py * lrf.shv_yy_lrf +
        pz * pz * lrf.shv_zz_lrf +
        2.0 * (px * py * lrf.shv_xy_lrf +
               px * pz * lrf.shv_xz_lrf +
               py * pz * lrf.shv_yz_lrf);

    //return 0.5 * pimunu_pmu_pnu / (s0);
    return pimunu_pmu_pnu / (2.0 * (E + P)* T * T);
}

// --- Bulk correction ---
// E_p is the particle energy in the LRF (= u.p = pLRF[0]),
// NOT the cell energy density.
inline double df_bulk(
    const DeltaFCoefficients& coeffs,
    double T,
    double E_p,
    double mass,
    const ThermalParams& thermal_params,
    double Pi
) {
    double mub = thermal_params.alphaB * T;
    double muq = thermal_params.alphaQ * T;
    double mus = thermal_params.alphaS * T;

    // Outside the coefficient table: no correction. (No print here: this is called
    // per sampled particle, so a warning would flood stdout.)
    if (!DeltaFCoefficients::in_grid(T, mub, muq, mus)) return 0.0;
    const GradBulk A = coeffs.grad_bulk(T, mub, muq, mus);
    if (!DeltaFCoefficients::all_finite(A)) return 0.0;   // next to a NaN grid point

    double delta_f = A.A_T*Pi*mass*mass + A.A_E*Pi*E_p*E_p
                     + A.A_b*Pi*E_p*thermal_params.baryon
                     + A.A_q*Pi*E_p*thermal_params.charge
                     + A.A_s*Pi*E_p*thermal_params.strange;

    return delta_f;
}

// --- Bulk correction, Chapman-Enskog (RTA) form (delta_f_bulk_form ce, 2026-09-28) ---
// delta f / (f0 f0~) = Pi [ C_m m^2/E_p + C_E E_p + C_b b + C_q q + C_s s ], E_p = u.p in the LRF.
inline double df_bulk_ce(
    const DeltaFCoefficients& coeffs,
    double T,
    double E_p,
    double mass,
    const ThermalParams& thermal_params,
    double Pi
) {
    double mub = thermal_params.alphaB * T;
    double muq = thermal_params.alphaQ * T;
    double mus = thermal_params.alphaS * T;
    // same grid and out-of-grid fallback as the Grad table
    if (!DeltaFCoefficients::in_grid(T, mub, muq, mus)) return 0.0;
    const CEBulk C = coeffs.ce_bulk(T, mub, muq, mus);
    if (!DeltaFCoefficients::all_finite(C)) return 0.0;   // next to a NaN grid point
    return Pi * (C.C_m * mass * mass / E_p + C.C_E * E_p
                 + C.C_b * thermal_params.baryon + C.C_q * thermal_params.charge + C.C_s * thermal_params.strange);
}

// --- Diffusion correction
// V^mu p_<mu> = V^i p^j g_{ij} = - V^i p^i in LRF  (V^mu contravariant, g_{ij} = -delta_{ij})
// The generator stores CV = -K^{-1}, CQ = +(N31 K^{-1})/J41, derived for the covariant
// contraction p_<mu> V^mu. Since that equals -(V . p)_Euclidean, the spatial dot products
// below are taken with the covariant (negative Euclidean) sign.
inline double df_diffusion(
    LRF& lrf,
    const DeltaFCoefficients& coeffs,
    const double pLRF[4],
    double tau_squared,
    double E,
    double T,
    const ThermalParams& thermal_params,
    double q_B0, double q_Bx, double q_By, double q_Beta,
    double q_S0, double q_Sx, double q_Sy, double q_Seta,
    double q_Q0, double q_Qx, double q_Qy, double q_Qeta
) {

    double muB = thermal_params.alphaB * T;
    double muQ = thermal_params.alphaQ * T;
    double muS = thermal_params.alphaS * T;

    // Outside the coefficient table: no correction.
    if (!DeltaFCoefficients::in_grid(T, muB, muQ, muS)) return 0.0;

    double Vb_x_lrf, Vb_y_lrf, Vb_z_lrf;
    double Vq_x_lrf, Vq_y_lrf, Vq_z_lrf;
    double Vs_x_lrf, Vs_y_lrf, Vs_z_lrf;
    lrf.boost_Vmu_to_lrf(
        tau_squared, q_B0, q_Bx, q_By, q_Beta,
        Vb_x_lrf, Vb_y_lrf, Vb_z_lrf
    );
    lrf.boost_Vmu_to_lrf(
        tau_squared, q_Q0, q_Qx, q_Qy, q_Qeta,
        Vq_x_lrf, Vq_y_lrf, Vq_z_lrf
    );
    lrf.boost_Vmu_to_lrf(
        tau_squared, q_S0, q_Sx, q_Sy, q_Seta,
        Vs_x_lrf, Vs_y_lrf, Vs_z_lrf
    );

    const GradDiffusion A = coeffs.diffusion(T, muB, muQ, muS);
    if (!DeltaFCoefficients::all_finite(A)) return 0.0;   // next to a NaN grid point

    double C_V_bx = A.A_V_bb * Vb_x_lrf + A.A_V_bq * Vq_x_lrf + A.A_V_bs * Vs_x_lrf;
    double C_V_by = A.A_V_bb * Vb_y_lrf + A.A_V_bq * Vq_y_lrf + A.A_V_bs * Vs_y_lrf;
    double C_V_bz = A.A_V_bb * Vb_z_lrf + A.A_V_bq * Vq_z_lrf + A.A_V_bs * Vs_z_lrf;
    double C_V_qx = A.A_V_bq * Vb_x_lrf + A.A_V_qq * Vq_x_lrf + A.A_V_qs * Vs_x_lrf;
    double C_V_qy = A.A_V_bq * Vb_y_lrf + A.A_V_qq * Vq_y_lrf + A.A_V_qs * Vs_y_lrf;
    double C_V_qz = A.A_V_bq * Vb_z_lrf + A.A_V_qq * Vq_z_lrf + A.A_V_qs * Vs_z_lrf;  
    double C_V_sx = A.A_V_bs * Vb_x_lrf + A.A_V_qs * Vq_x_lrf + A.A_V_ss * Vs_x_lrf;
    double C_V_sy = A.A_V_bs * Vb_y_lrf + A.A_V_qs * Vq_y_lrf + A.A_V_ss * Vs_y_lrf;
    double C_V_sz = A.A_V_bs * Vb_z_lrf + A.A_V_qs * Vq_z_lrf + A.A_V_ss * Vs_z_lrf;

    double C_Q_x = A.A_q_b * Vb_x_lrf + A.A_q_q * Vq_x_lrf + A.A_q_s * Vs_x_lrf;
    double C_Q_y = A.A_q_b * Vb_y_lrf + A.A_q_q * Vq_y_lrf + A.A_q_s * Vs_y_lrf;
    double C_Q_z = A.A_q_b * Vb_z_lrf + A.A_q_q * Vq_z_lrf + A.A_q_s * Vs_z_lrf;

    // Covariant contraction in the LRF: C_V^mu p_<mu> = g_{ij} C_V^i p^j = - C_V^i p^i
    // (V^mu is contravariant and g_{ij} = -delta_{ij}), so each spatial dot carries a minus.
    // q_a C_V_a_mu p^mu
    double delta_f = thermal_params.baryon * (-(C_V_bx * pLRF[1] + C_V_by * pLRF[2] + C_V_bz * pLRF[3]))
                     + thermal_params.charge * (-(C_V_qx * pLRF[1] + C_V_qy * pLRF[2] + C_V_qz * pLRF[3]))
                     + thermal_params.strange * (-(C_V_sx * pLRF[1] + C_V_sy * pLRF[2] + C_V_sz * pLRF[3]));

    // Add E_p c_Q_mu p^mu term (E_p = particle energy in LRF), same covariant sign.
    delta_f += pLRF[0] * (-(C_Q_x * pLRF[1] + C_Q_y * pLRF[2] + C_Q_z * pLRF[3]));

    return delta_f;
}

// ======================================================
// Main wrapper: sums all corrections
// ======================================================
inline double df_corrections(
    const Settings& settings,
    const DeltaFCoefficients& coeffs,
    LRF& lrf,
    double tau_squared,
    const double pLRF[4],
    double T,
    double E,
    double s0,
    double P,
    double mass,
    const ThermalParams& thermal_params,
    const DissipativeParams& diss_params
) {





    //check for settings and add each df automatically
    double df_total = 0.;
    if (settings.get_bool("delta_f_shear")) {
        double df_s = df_shear(
            lrf, tau_squared, pLRF, T, E, s0, P,
            diss_params.shv_tt, diss_params.shv_tx, diss_params.shv_ty, diss_params.shv_teta,
            diss_params.shv_xx, diss_params.shv_xy, diss_params.shv_xeta,
            diss_params.shv_yy, diss_params.shv_yeta, diss_params.shv_etaeta
        );
        df_total += df_s;
    }
    if (settings.get_bool("delta_f_bulk")) {
        // Chapman-Enskog form (delta_f_bulk_form ce) or Grad (14-moment)
        double df_b = coeffs.bulk_is_ce()
            ? df_bulk_ce(coeffs, T, pLRF[0], mass, thermal_params, diss_params.bulk)
            : df_bulk(coeffs, T, pLRF[0], mass, thermal_params, diss_params.bulk);
        df_total += df_b;
    }
    if (settings.get_bool("delta_f_diffusion")) {
        double df_d = df_diffusion(lrf, coeffs, pLRF, tau_squared, E, T,thermal_params, 
                                   diss_params.q_B0, diss_params.q_Bx, diss_params.q_By, diss_params.q_Beta,
                                   diss_params.q_S0, diss_params.q_Sx, diss_params.q_Sy, diss_params.q_Seta,
                                   diss_params.q_Q0, diss_params.q_Qx, diss_params.q_Qy, diss_params.q_Qeta);
        df_total += df_d;
    }
    return df_total;
}

#endif // DELTAF_CORRECTIONS_H
