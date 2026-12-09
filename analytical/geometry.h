#ifndef ANA_GEOMETRY_H
#define ANA_GEOMETRY_H

// 4-vectors and contractions for the analytical Cooper-Frye integral.
//
// Coordinates (tau, x, y, eta) with metric g_{munu} = diag(1, -1, -1, -g_nn):
//   hyperbolic (Milne)   g_nn = tau^2
//   cartesian            g_nn = 1, with (tau, eta) standing for (t, z)
// All stored 4-vectors (u, p, V) and tensors (pi) are fully contravariant.
// dsigma_mu is covariant.
//
// The names say where the indices of the two arguments sit:
//   dot_upper(A, B)   A^mu B^nu g_{munu}   both upper
//   dot_mixed(A, B)   A^mu B_mu            first upper, second lower
//   dot_lower(A, B)   A_mu B_nu g^{munu}   both lower
//   contract_pp(T, p) T^{munu} p_mu p_nu   T upper, p given upper

#include <cmath>

/// Contravariant components of a 4-vector in (tau, x, y, eta).
struct Vec4 { double t, x, y, n; };

/// Independent components of a contravariant symmetric rank-2 tensor.
struct Sym4 { double tt, tx, ty, tn, xx, xy, xn, yy, yn, nn; };

// A^mu B^nu g_{munu} = At*Bt - Ax*Bx - Ay*By - g_nn * An*Bn
inline double dot_upper(double g_nn, const Vec4& A, const Vec4& B)
{
    return A.t*B.t - A.x*B.x - A.y*B.y - g_nn*A.n*B.n;
}

// A^mu B_mu (e.g. p^mu dsigma_mu): one index up, one down, so no metric is needed.
inline double dot_mixed(const Vec4& A, const Vec4& B)
{
    return A.t*B.t + A.x*B.x + A.y*B.y + A.n*B.n;
}

// A_mu B_nu g^{munu} for two covariant vectors.
inline double dot_lower(double g_nn, const Vec4& A, const Vec4& B)
{
    return A.t*B.t - A.x*B.x - A.y*B.y - A.n*B.n/g_nn;
}

// T^{munu} p_mu p_nu with p_mu = g_{mu alpha} p^alpha = (pt, -px, -py, -g_nn pn).
inline double contract_pp(double g_nn, const Sym4& T, const Vec4& p)
{
    const double g_nn_sq = g_nn * g_nn;
    return   T.tt * p.t*p.t
           + T.xx * p.x*p.x
           + T.yy * p.y*p.y
           + g_nn_sq * T.nn * p.n*p.n
           - 2.0 * T.tx * p.t*p.x
           - 2.0 * T.ty * p.t*p.y
           - 2.0 * g_nn * T.tn * p.t*p.n
           + 2.0 * T.xy * p.x*p.y
           + 2.0 * g_nn * T.xn * p.x*p.n
           + 2.0 * g_nn * T.yn * p.y*p.n;
}

// Milne components of the 4-momentum at space-time rapidity eta_s, for particle
// rapidity y and d = eta_s - y:  p^tau = mT cosh(d),  p^eta = -mT sinh(d) / tau.
inline Vec4 momentum_milne(double d, double mT, double px, double py, double tau)
{
    return Vec4{mT * std::cosh(d), px, py, -mT * std::sinh(d) / tau};
}

// Cartesian components (E, px, py, pz) for particle rapidity y.
inline Vec4 momentum_cartesian(double y, double mT, double px, double py)
{
    return Vec4{mT * std::cosh(y), px, py, mT * std::sinh(y)};
}

#endif // ANA_GEOMETRY_H
