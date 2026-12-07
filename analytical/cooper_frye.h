#ifndef ANA_COOPER_FRYE_H
#define ANA_COOPER_FRYE_H

#include <string>
#include <vector>

#include "cell.h"
#include "distribution.h"
#include "options.h"

/// The Cooper-Frye integrals over the surface's cells.
class CooperFrye {
public:
    CooperFrye(const std::vector<Cell>& cells, const AnaOptions& opt) : cells_(cells), opt_(opt) {}

    /// d^3N / (dy pT dpT dphi) of species `sp` at particle rapidity y, on the
    /// (pT, phi) grid: result[ipT][iphi].
    std::vector<std::vector<double>> spectrum(const Species& sp, double y) const;

    /// Per-cell inward/outward Cooper-Frye flux of the equilibrium f0, written to `outname`.
    void write_flux_map(const Species& sp, const std::string& outname) const;

private:
    const std::vector<Cell>& cells_;
    const AnaOptions& opt_;
};

#endif // ANA_COOPER_FRYE_H
