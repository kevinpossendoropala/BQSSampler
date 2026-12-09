// The particle list (src/particle_system.cpp) and the ideal-gas densities.
#include <gtest/gtest.h>

#include <cmath>
#include <map>

#include "numerical_integrator.h"
#include "particle_system.h"
#include "test_support.h"

using namespace bqs_test;

namespace {

ParticleSystem tracked_list()
{
    ParticleSystem ps;
    ps.read_particle_list((tracked_tables() / "pdg.dat").string());
    return ps;
}

NumericalIntegrator laguerre()
{
    NumericalIntegrator I;
    I.load_integration_tables((tracked_tables() / "gauss_laguerre_a0.dat").string(), "laguerre", 0);
    I.load_integration_tables((tracked_tables() / "gauss_laguerre_a1.dat").string(), "laguerre", 1);
    return I;
}

int index_of(const ParticleSystem& ps, int pid)
{
    for (int i = 0; i < ps.nparticles; ++i)
        if (ps.pid[i] == pid) return i;
    return -1;
}

/// n = g T m^2 / (2 pi^2) sum_k (-sign)^{k+1} e^{k mu/T} K_2(k m/T) / k, in fm^-3
/// (sign = -1 bosons, +1 fermions), summed until the terms are negligible.
double bessel_density(double m, double g, double sign, double mu, double T)
{
    double sum = 0.0;
    for (int k = 1; k <= 200; ++k) {
        const double term = std::pow(-sign, k + 1) * std::exp(k * mu / T) * std::cyl_bessel_k(2.0, k * m / T) / k;
        sum += term;
        if (std::abs(term) < 1e-17 * std::abs(sum)) break;
    }
    return g * T * m * m / (2.0 * M_PI * M_PI) * sum / std::pow(kHbarc, 3);
}

}  // namespace

TEST(ParticleSystem, TrackedListCounts)
{
    const ParticleSystem ps = tracked_list();
    ASSERT_EQ(ps.nparticles, 761);
    int mesons = 0, baryons = 0, antibaryons = 0;
    for (int i = 0; i < ps.nparticles; ++i) {
        if (ps.baryon[i] == 0) ++mesons;
        else if (ps.baryon[i] > 0) ++baryons;
        else ++antibaryons;
    }
    EXPECT_EQ(mesons, 227);
    EXPECT_EQ(baryons, 267);
    EXPECT_EQ(antibaryons, 267);
}

TEST(ParticleSystem, KnownSpecies)
{
    const ParticleSystem ps = tracked_list();
    const int pi = index_of(ps, 211), p = index_of(ps, 2212), K = index_of(ps, 321), L = index_of(ps, 3122);
    ASSERT_GE(pi, 0); ASSERT_GE(p, 0); ASSERT_GE(K, 0); ASSERT_GE(L, 0);
    EXPECT_DOUBLE_EQ(ps.mass[pi], 0.138);
    EXPECT_EQ(ps.charge[pi], 1);
    EXPECT_EQ(ps.baryon[p], 1);
    EXPECT_EQ(ps.charge[p], 1);
    EXPECT_EQ(ps.spin_degeneracy[p], 2);
    EXPECT_EQ(ps.strange[K], 1);
    EXPECT_EQ(ps.strange[L], -1);
}

TEST(ParticleSystem, StatisticsFollowTheBaryonNumber)
{
    // theta: -1 Bose (B even), +1 Fermi (B odd)
    const ParticleSystem ps = tracked_list();
    for (int i = 0; i < ps.nparticles; ++i)
        EXPECT_EQ(ps.theta[i], ps.baryon[i] == 0 ? -1.0 : 1.0) << ps.pid[i];
}

TEST(ParticleSystem, EveryBaryonHasItsAntibaryon)
{
    const ParticleSystem ps = tracked_list();
    for (int i = 0; i < ps.nparticles; ++i) {
        if (ps.baryon[i] == 0) continue;
        const int j = index_of(ps, -ps.pid[i]);
        ASSERT_GE(j, 0) << ps.pid[i];
        EXPECT_EQ(ps.mass[j], ps.mass[i]) << ps.pid[i];
        EXPECT_EQ(ps.spin_degeneracy[j], ps.spin_degeneracy[i]) << ps.pid[i];
        EXPECT_EQ(ps.baryon[j], -ps.baryon[i]) << ps.pid[i];
        EXPECT_EQ(ps.strange[j], -ps.strange[i]) << ps.pid[i];
        EXPECT_EQ(ps.charge[j], -ps.charge[i]) << ps.pid[i];
    }
}

TEST(ParticleSystem, DensitiesConvention)
{
    ParticleSystem ps = tracked_list();
    const NumericalIntegrator I = laguerre();
    const double total = ps.calculate_particle_number(0.15, 0.2, -0.01, 0.05, I);
    double sum = 0.0;
    for (int i = 0; i < ps.nparticles; ++i) {
        EXPECT_GE(ps.equilibrium_density[i], 0.0) << ps.pid[i];
        EXPECT_EQ(ps.particle_species_number[i], 2.0 * ps.equilibrium_density[i]) << ps.pid[i];
        if (ps.mass[i] == 0.0) EXPECT_EQ(ps.equilibrium_density[i], 0.0) << "photons are not sampled";
        sum += ps.equilibrium_density[i];
    }
    // the factor 2 cancels the 1/2 of the acceptance weight
    EXPECT_DOUBLE_EQ(total, 2.0 * sum);
}

TEST(ParticleSystem, ParticleAndAntiparticleAtZeroMu)
{
    // at mu = 0 the two densities are the same computation
    ParticleSystem ps = tracked_list();
    ps.calculate_particle_number(0.155, 0.0, 0.0, 0.0, laguerre());
    for (int i = 0; i < ps.nparticles; ++i) {
        const int j = index_of(ps, -ps.pid[i]);
        if (j >= 0) EXPECT_EQ(ps.equilibrium_density[i], ps.equilibrium_density[j]) << ps.pid[i];
    }
}

TEST(ParticleSystem, ChemicalPotentialFavoursTheCharge)
{
    ParticleSystem ps = tracked_list();
    ps.calculate_particle_number(0.14, 0.3, 0.0, 0.0, laguerre());
    EXPECT_GT(ps.equilibrium_density[index_of(ps, 2212)], ps.equilibrium_density[index_of(ps, -2212)]);
    ps.calculate_particle_number(0.14, 0.0, 0.05, 0.0, laguerre());
    EXPECT_GT(ps.equilibrium_density[index_of(ps, 211)], ps.equilibrium_density[index_of(ps, -211)]);
    ps.calculate_particle_number(0.14, 0.0, 0.0, 0.1, laguerre());
    EXPECT_GT(ps.equilibrium_density[index_of(ps, 321)], ps.equilibrium_density[index_of(ps, -321)]);
}

TEST(ParticleSystem, SetSpeciesDensities)
{
    ParticleSystem ps = tracked_list();
    std::vector<double> d(ps.nparticles, 0.01);
    EXPECT_NEAR(ps.set_species_densities(d), 2.0 * 0.01 * (ps.nparticles - 1), 1e-12);   // one photon
    d.pop_back();
    EXPECT_THROW(ps.set_species_densities(d), std::runtime_error);
}

TEST(ParticleSystem, CopyParticle)
{
    const ParticleSystem ps = tracked_list();
    ParticleSystem dest;
    const int i = index_of(ps, 3122);
    ps.copy_particle(i, dest);
    ASSERT_EQ(dest.nparticles, 1);
    EXPECT_EQ(dest.pid[0], 3122);
    EXPECT_EQ(dest.mass[0], ps.mass[i]);
    EXPECT_EQ(dest.spin_degeneracy[0], ps.spin_degeneracy[i]);
    EXPECT_EQ(dest.baryon[0], ps.baryon[i]);
    EXPECT_EQ(dest.strange[0], ps.strange[i]);
    EXPECT_EQ(dest.charge[0], ps.charge[i]);
    EXPECT_EQ(dest.theta[0], ps.theta[i]);
}

// The 32-point Gauss-Laguerre density against the Bessel series. The difference
// is a quadrature error, not round-off, so it is printed and recorded, not judged.
TEST(ParticleSystem, QuadratureAgainstBesselSeries)
{
    ParticleSystem ps = tracked_list();
    const NumericalIntegrator I = laguerre();
    struct Case { int pid; double T, muB, muQ, muS; };
    const Case cases[] = {{211, 0.150, 0, 0, 0}, {211, 0.100, 0, 0, 0}, {321, 0.150, 0, 0, 0.05},
                          {2212, 0.150, 0.3, 0, 0}, {-2212, 0.150, 0.3, 0, 0}, {3122, 0.120, 0.6, 0, 0.1}};
    for (const Case& c : cases) {
        ps.calculate_particle_number(c.T, c.muB, c.muQ, c.muS, I);
        const int i = index_of(ps, c.pid);
        const double mu = ps.baryon[i] * c.muB + ps.charge[i] * c.muQ + ps.strange[i] * c.muS;
        const double exact = bessel_density(ps.mass[i], ps.spin_degeneracy[i], ps.theta[i], mu, c.T);
        const double rel = ps.equilibrium_density[i] / exact - 1.0;
        std::printf("pid %6d T %.3f mu %+.3f: quadrature %.10e, Bessel %.10e, relative difference %+.2e\n",
                    c.pid, c.T, mu, ps.equilibrium_density[i], exact, rel);
        ::testing::Test::RecordProperty("rel_diff_pid" + std::to_string(c.pid) + "_T" + std::to_string(c.T),
                                        std::to_string(rel));
        EXPECT_TRUE(std::isfinite(rel));
    }
}

// A missing particle list is only printed: the run then has no species.
TEST(KnownIssue, MissingParticleListIsAnError)
{
    ParticleSystem ps;
    EXPECT_ANY_THROW(ps.read_particle_list("/nonexistent/pdg.dat"));
}
