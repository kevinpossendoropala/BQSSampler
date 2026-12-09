#ifndef ANA_DISTRIBUTION_H
#define ANA_DISTRIBUTION_H

// The phase-space density f0 + delta_f of one species in one cell.
// delta_f = f0 * (1 - sign f0) * R, with R the sum of the factors below.
// These are written covariantly, independently of the sampler's LRF versions
// (include/deltaf_corrections.h), so that each checks the other.

#include <algorithm>
#include <cmath>

#include "cell.h"
#include "geometry.h"
#include "options.h"

// f_eq(x, sign):  sign = +1 fermions, -1 bosons,  x = (p.u - mu) / T
inline double feq(double x, double sign)
{
    const double ex = std::exp(x);
    if (ex + sign <= 0.0) return 0.0;
    return 1.0 / (ex + sign);
}

// Shear: R = pi^{munu} p_mu p_nu / (2 T^2 (e+P))
inline double deltaf_shear_factor(const Cell& c, const Vec4& p)
{
    return contract_pp(c.g_nn, c.pi, p) / (2.0 * c.T*c.T * (c.E + c.P));
}

// Bulk, Grad (14-moment): R = Pi [ A_T m^2 + A_E E_p^2 + E_p (A_b b + A_q q + A_s s) ]
inline double deltaf_bulk_grad_factor(const Cell& c, const Species& sp, double E_p)
{
    const GradBulk& A = c.grad_bulk;
    return A.A_T * c.Pi * sp.m * sp.m
         + A.A_E * c.Pi * E_p * E_p
         + A.A_b * c.Pi * E_p * sp.B
         + A.A_q * c.Pi * E_p * sp.Q
         + A.A_s * c.Pi * E_p * sp.S;
}

// Bulk, Chapman-Enskog (RTA): R = Pi [ C_m m^2 / E_p + C_E E_p + C_b b + C_q q + C_s s ]
inline double deltaf_bulk_ce_factor(const Cell& c, const Species& sp, double E_p)
{
    const CEBulk& C = c.ce_bulk;
    return c.Pi * (C.C_m * sp.m * sp.m / E_p + C.C_E * E_p + C.C_b * sp.B + C.C_q * sp.Q + C.C_s * sp.S);
}

// Diffusion: R = b (CV_b.p) + q (CV_q.p) + s (CV_s.p) + E_p (CQ.p),
// CV_a.p = sum_b A_{V,ab} (V_b.p),  CQ.p = sum_b A_{q,b} (V_b.p).
// V.p is the covariant contraction, as in the sampler's df_diffusion (no extra sign).
inline double deltaf_diffusion_factor(const Cell& c, const Species& sp, double E_p, const Vec4& p)
{
    const GradDiffusion& A = c.grad_diffusion;
    const double vBp = dot_upper(c.g_nn, c.VB, p);
    const double vQp = dot_upper(c.g_nn, c.VQ, p);
    const double vSp = dot_upper(c.g_nn, c.VS, p);

    const double CVb_p = A.A_V_bb*vBp + A.A_V_bq*vQp + A.A_V_bs*vSp;
    const double CVq_p = A.A_V_bq*vBp + A.A_V_qq*vQp + A.A_V_qs*vSp;
    const double CVs_p = A.A_V_bs*vBp + A.A_V_qs*vQp + A.A_V_ss*vSp;
    const double CQ_p  = A.A_q_b *vBp + A.A_q_q *vQp + A.A_q_s *vSp;

    return (sp.B*CVb_p + sp.Q*CVq_p + sp.S*CVs_p + E_p*CQ_p);
}

/// Phase-space density f0 + delta_f of species `sp` at momentum `p` in cell `c`,
/// clamped at zero. `pdsig` = p.dsigma is needed only for the acceptance cap.
/// `use_deltaf` = false gives the equilibrium f0.
inline double distribution(const Cell& c, const Species& sp, const Vec4& p, double pdsig,
                           const AnaOptions& opt, bool use_deltaf = true)
{
    const double p_dot_u = dot_upper(c.g_nn, p, c.u);
    const double mu = sp.B*c.muB + sp.S*c.muS + sp.Q*c.muQ;
    if (sp.sign < 0.0 && p_dot_u <= mu) return 0.0;   // bosons: no state below the chemical potential

    const double f0 = feq((p_dot_u - mu) / c.T, sp.sign);
    if (!use_deltaf) return f0;

    double R = 0.0;
    if (opt.shear)     R += deltaf_shear_factor(c, p);
    if (opt.bulk)      R += opt.bulk_ce ? deltaf_bulk_ce_factor(c, sp, p_dot_u)
                                        : deltaf_bulk_grad_factor(c, sp, p_dot_u);
    if (opt.diffusion) R += deltaf_diffusion_factor(c, sp, p_dot_u, p);

    double deltaf = f0 * (1.0 - sp.sign * f0) * R;
    if (opt.normalize) deltaf = std::clamp(deltaf, -f0, f0);
    double f = f0 + deltaf;
    if (f <= 0.0) return 0.0;

    // The sampler accepts a momentum drawn from f0 with probability
    //   |p.dsigma| / (envelope E_p) * (f / f0) / 2   <= 1,
    // so it cannot deliver more than f = 2 f0 envelope E_p / |p.dsigma|.
    if (opt.acceptance_cap) {
        const double f_max = 2.0 * f0 * c.dsig_envelope * p_dot_u;
        if (f * std::abs(pdsig) > f_max) f = f_max / std::abs(pdsig);
    }
    return f;
}

#endif // ANA_DISTRIBUTION_H
