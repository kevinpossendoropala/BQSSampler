#ifndef ANA_CELL_H
#define ANA_CELL_H

#include <vector>

#include "geometry.h"
#include "options.h"
#include "surface.h"
#include "tables.h"

/// One freeze-out cell as the integrand sees it, in GeV / fm units.
struct Cell {
    double x, y, eta;               // position (eta: the cell's space-time rapidity, dimension 3)
    double tau, tau_sq;
    double T, E, P;                 // temperature, energy density, pressure
    double muB, muQ, muS;
    double Pi;                      // bulk pressure (0 unless bulk delta-f is on)
    Vec4 u, dsig;                   // flow (contravariant), surface element (covariant)
    Sym4 pi;                        // shear stress (contravariant)
    Vec4 VB, VQ, VS;                // diffusion currents (contravariant)
    // Grad delta-f coefficients at this cell's (T, mu), grad_coeffs.dat columns 0..13.
    // Left at zero outside the table's grid: no bulk/diffusion correction there.
    double A_T = 0, A_E = 0, A_b = 0, A_q = 0, A_s = 0;                           // bulk
    double A_V_bb = 0, A_V_bq = 0, A_V_bs = 0, A_V_qq = 0, A_V_qs = 0, A_V_ss = 0; // diffusion
    double A_q_b = 0, A_q_q = 0, A_q_s = 0;
};

/// The cells of the surface, with the delta-f coefficients interpolated once per cell.
std::vector<Cell> load_cells(const Surface& s, const AnaOptions& opt, const Table4D& table);

#endif // ANA_CELL_H
