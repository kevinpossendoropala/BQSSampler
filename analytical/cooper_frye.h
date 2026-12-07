#ifndef ANA_COOPER_FRYE_H
#define ANA_COOPER_FRYE_H

#include <string>
#include <vector>

#include "cell.h"
#include "distribution.h"
#include "options.h"

/// d^3N / (dy pT dpT dphi) on the (pT, phi) grid, [ipT][iphi], split by the sign of
/// p.dsigma. `neg` is the magnitude of the p.dsigma < 0 part, so the net
/// Cooper-Frye result is pos - neg; the sampler's normal output corresponds to pos,
/// its sample_negative file to neg.
struct Spectrum {
    std::vector<std::vector<double>> pos, neg;
};

/// pT- and phi-integrated quantities of a Spectrum.
struct Yield {
    double dNdy_pos = 0.0, dNdy_neg = 0.0;
    double mean_pT_pos = 0.0;
};

/// The Cooper-Frye integrals over the surface's cells.
class CooperFrye {
public:
    CooperFrye(const std::vector<Cell>& cells, const AnaOptions& opt) : cells_(cells), opt_(opt) {}

    /// Spectrum of species `sp` at particle rapidity y.
    Spectrum spectrum(const Species& sp, double y) const;

    /// Integrate a spectrum over pT (Simpson if n_pT is odd) and phi.
    Yield integrate(const Spectrum& s) const;

    /// Per-cell inward/outward Cooper-Frye flux of the equilibrium f0, written to `outname`.
    void write_flux_map(const Species& sp, const std::string& outname) const;

private:
    const std::vector<Cell>& cells_;
    const AnaOptions& opt_;

    /// 4-momentum components in the cell's coordinates, for a cell at space-time rapidity eta_s
    Vec4 momentum(const Cell& c, double eta_s, double y, double mT, double px, double py) const {
        return opt_.cartesian ? momentum_cartesian(y, mT, px, py)
                              : momentum_milne(eta_s - y, mT, px, py, c.tau);
    }
};

#endif // ANA_COOPER_FRYE_H
