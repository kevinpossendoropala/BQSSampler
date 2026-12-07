#ifndef ANA_GEOMETRY_H
#define ANA_GEOMETRY_H

// Milne geometry for the analytical Cooper-Frye integral.
//
// Metric: g_{munu} = diag(1, -1, -1, -tau^2), coordinates (tau, x, y, eta).
// All stored 4-vectors (u, p, V) and tensors (pi) are fully contravariant.
// dsigma_mu is covariant.

#include <cmath>

/// Contravariant components of a 4-vector in (tau, x, y, eta).
struct Vec4 { double t, x, y, n; };

/// Independent components of a contravariant symmetric rank-2 tensor.
struct Sym4 { double tt, tx, ty, tn, xx, xy, xn, yy, yn, nn; };

// g_{munu} A^mu B^nu = At*Bt - Ax*Bx - Ay*By - tau^2 * An*Bn
inline double dot_vv(double tau_sq, const Vec4& A, const Vec4& B)
{
    return A.t*B.t - A.x*B.x - A.y*B.y - tau_sq*A.n*B.n;
}

// p^mu dsigma_mu: one index up, one down, so no metric is needed.
inline double dot_vc(const Vec4& p, const Vec4& dsig)
{
    return p.t*dsig.t + p.x*dsig.x + p.y*dsig.y + p.n*dsig.n;
}

// T^{munu} p_mu p_nu with p_mu = g_{mu alpha} p^alpha = (pt, -px, -py, -tau^2 pn).
inline double contract_t2_pp(double tau_sq, const Sym4& T, const Vec4& p)
{
    const double tau4 = tau_sq * tau_sq;
    return   T.tt * p.t*p.t
           + T.xx * p.x*p.x
           + T.yy * p.y*p.y
           + tau4 * T.nn * p.n*p.n
           - 2.0 * T.tx * p.t*p.x
           - 2.0 * T.ty * p.t*p.y
           - 2.0 * tau_sq * T.tn * p.t*p.n
           + 2.0 * T.xy * p.x*p.y
           + 2.0 * tau_sq * T.xn * p.x*p.n
           + 2.0 * tau_sq * T.yn * p.y*p.n;
}

// Particle 4-momentum at a space-time rapidity eta_s, for particle rapidity y and
// d = eta_s - y:  p^tau = mT cosh(d),  p^eta = -mT sinh(d) / tau.
inline Vec4 momentum_at(double d, double mT, double px, double py, double tau)
{
    return Vec4{mT * std::cosh(d), px, py, -mT * std::sinh(d) / tau};
}

#endif // ANA_GEOMETRY_H
