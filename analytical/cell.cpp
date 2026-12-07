#include "cell.h"

#include <cmath>

// The coefficient table covers T in [0.1, 0.3] GeV and |mu| <= 2 GeV
// (the same guard as the sampler's df_bulk / df_diffusion).
static inline bool in_table_grid(double T, double muB, double muQ, double muS)
{
    return T >= 0.1 && T <= 0.3 &&
           std::abs(muB) <= 2.0 && std::abs(muQ) <= 2.0 && std::abs(muS) <= 2.0;
}

std::vector<Cell> load_cells(const Surface& s, const AnaOptions& opt, const Table4D& table)
{
    std::vector<Cell> cells(s.npoints);
    for (int i = 0; i < s.npoints; ++i) {
        Cell& c = cells[i];
        c.x = s.x[i]; c.y = s.y[i]; c.eta = s.eta[i];
        c.tau = s.tau[i];
        c.tau_sq = c.tau * c.tau;
        c.T = s.T[i];
        c.E = s.E[i];
        c.P = s.P[i];
        c.muB = s.muB[i]; c.muS = s.muS[i]; c.muQ = s.muQ[i];
        c.Pi = opt.bulk ? s.bulk[i] : 0.0;
        c.u    = {s.ut[i], s.ux[i], s.uy[i], s.ueta[i]};
        c.dsig = {s.dsigma_t[i], s.dsigma_x[i], s.dsigma_y[i], s.dsigma_eta[i]};
        c.pi   = {s.shv_tt[i], s.shv_tx[i], s.shv_ty[i], s.shv_teta[i],
                  s.shv_xx[i], s.shv_xy[i], s.shv_xeta[i],
                  s.shv_yy[i], s.shv_yeta[i], s.shv_etaeta[i]};
        c.VB = {s.diff_B0[i], s.diff_Bx[i], s.diff_By[i], s.diff_Beta[i]};
        c.VQ = {s.diff_Q0[i], s.diff_Qx[i], s.diff_Qy[i], s.diff_Qeta[i]};
        c.VS = {s.diff_S0[i], s.diff_Sx[i], s.diff_Sy[i], s.diff_Seta[i]};

        if (!in_table_grid(c.T, c.muB, c.muQ, c.muS)) continue;
        auto A = [&](int k) { return table.interpolate(c.muB, c.muQ, c.muS, c.T, k); };
        if (opt.bulk) {
            c.A_T = A(0); c.A_E = A(1); c.A_b = A(2); c.A_q = A(3); c.A_s = A(4);
        }
        if (opt.diffusion) {
            c.A_V_bb = A(5); c.A_V_bq = A(6); c.A_V_bs = A(7);
            c.A_V_qq = A(8); c.A_V_qs = A(9); c.A_V_ss = A(10);
            c.A_q_b  = A(11); c.A_q_q = A(12); c.A_q_s = A(13);
        }
    }
    return cells;
}
