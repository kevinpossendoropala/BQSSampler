#ifndef ANA_DISTRIBUTION_H
#define ANA_DISTRIBUTION_H

// The phase-space density f0 + delta_f of one species in one cell.
// delta_f = f0 * (1 - sign f0) * R, with R the sum of the factors below.

#include <algorithm>
#include <cmath>

#include "cell.h"
#include "geometry.h"
#include "options.h"

struct Species { int pid; double m, g, sign, B, S, Q; };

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
    return contract_t2_pp(c.tau_sq, c.pi, p) / (2.0 * c.T*c.T * (c.E + c.P));
}

// Bulk (Grad / 14-moment): R = Pi [ A_T m^2 + A_E E_p^2 + E_p (A_b b + A_q q + A_s s) ]
inline double deltaf_bulk_factor(const Cell& c, const Species& sp, double E_p)
{
    return c.A_T * c.Pi * sp.m * sp.m
         + c.A_E * c.Pi * E_p * E_p
         + c.A_b * c.Pi * E_p * sp.B
         + c.A_q * c.Pi * E_p * sp.Q
         + c.A_s * c.Pi * E_p * sp.S;
}

// Diffusion: R = b (CV_b.p) + q (CV_q.p) + s (CV_s.p) + E_p (CQ.p),
// CV_a.p = sum_b A_{V,ab} (V_b.p),  CQ.p = sum_b A_{q,b} (V_b.p).
// V.p is the covariant Milne contraction, as in the sampler's df_diffusion (no extra sign).
inline double deltaf_diffusion_factor(const Cell& c, const Species& sp, double E_p, const Vec4& p)
{
    const double vBp = dot_vv(c.tau_sq, c.VB, p);
    const double vQp = dot_vv(c.tau_sq, c.VQ, p);
    const double vSp = dot_vv(c.tau_sq, c.VS, p);

    const double CVb_p = c.A_V_bb*vBp + c.A_V_bq*vQp + c.A_V_bs*vSp;
    const double CVq_p = c.A_V_bq*vBp + c.A_V_qq*vQp + c.A_V_qs*vSp;
    const double CVs_p = c.A_V_bs*vBp + c.A_V_qs*vQp + c.A_V_ss*vSp;
    const double CQ_p  = c.A_q_b *vBp + c.A_q_q *vQp + c.A_q_s *vSp;

    return (sp.B*CVb_p + sp.Q*CVq_p + sp.S*CVs_p + E_p*CQ_p);
}

/// Phase-space density f0 + delta_f of species `sp` at momentum `p` in cell `c`,
/// clamped at zero. `use_deltaf` = false gives the equilibrium f0.
inline double distribution(const Cell& c, const Species& sp, const Vec4& p,
                           const AnaOptions& opt, bool use_deltaf = true)
{
    const double p_dot_u = dot_vv(c.tau_sq, p, c.u);
    const double mu = sp.B*c.muB + sp.S*c.muS + sp.Q*c.muQ;
    if (p_dot_u <= mu) return 0.0;

    const double f0 = feq((p_dot_u - mu) / c.T, sp.sign);

    double R = 0.0;
    if (use_deltaf) {
        if (opt.shear)     R += deltaf_shear_factor(c, p);
        if (opt.bulk)      R += deltaf_bulk_factor(c, sp, p_dot_u);
        if (opt.diffusion) R += deltaf_diffusion_factor(c, sp, p_dot_u, p);
    }

    double deltaf = f0 * (1.0 - sp.sign * f0) * R;
    if (use_deltaf && opt.normalize) deltaf = std::clamp(deltaf, -f0, f0);
    const double f = f0 + deltaf;
    return (f > 0.0) ? f : 0.0;
}

#endif // ANA_DISTRIBUTION_H
