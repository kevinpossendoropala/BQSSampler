// Quadrature (src/numerical_integrator.cpp) with the tracked rules in tables/.
// A 32-point Gauss rule integrates polynomials up to degree 63 exactly, so these
// comparisons are at round-off.
#include <gtest/gtest.h>

#include <cmath>

#include "numerical_integrator.h"
#include "test_support.h"

using namespace bqs_test;

namespace {
// x^k as an integrand of the form gauss_quadrature expects
int g_power = 0;
double power_integrand(double x, const ThermalParams&) { return std::pow(x, g_power); }
}  // namespace

TEST(Integrator, GaussLaguerreMoments)
{
    // int_0^inf x^alpha e^{-x} x^k dx = Gamma(k + alpha + 1)
    NumericalIntegrator I;
    for (int alpha = 0; alpha <= 6; ++alpha)
        I.load_integration_tables((tracked_tables() / ("gauss_laguerre_a" + std::to_string(alpha) + ".dat")).string(),
                                  "laguerre", alpha);
    ASSERT_EQ(I.roots_gauss_laguerre.size(), 7u);
    const ThermalParams unused{};
    for (int alpha = 0; alpha <= 6; ++alpha) {
        ASSERT_EQ(I.roots_gauss_laguerre[alpha].size(), 32u) << alpha;
        for (int k = 0; k <= 10; ++k) {
            g_power = k;
            const double got = I.gauss_quadrature(power_integrand, unused, I.roots_gauss_laguerre[alpha],
                                                  I.weights_gauss_laguerre[alpha]);
            const double exact = std::tgamma(k + alpha + 1.0);
            EXPECT_NEAR(got / exact, 1.0, 1e-12) << "alpha " << alpha << " k " << k;
        }
    }
}

TEST(Integrator, GaussLegendreMoments)
{
    NumericalIntegrator I;
    I.load_integration_tables((tracked_tables() / "gauss_legendre.dat").string(), "legendre");
    ASSERT_EQ(I.roots_gauss_legendre.size(), 32u);
    for (int k = 0; k <= 12; ++k) {
        const double got = I.Gauss_Legendre([k](double x) { return std::pow(x, k); }, -1.0, 1.0);
        const double exact = (k % 2) ? 0.0 : 2.0 / (k + 1);
        EXPECT_NEAR(got, exact, 1e-14) << k;
    }
    // a shifted interval
    EXPECT_NEAR(I.Gauss_Legendre([](double x) { return x * x; }, 1.0, 3.0), 26.0 / 3.0, 1e-13);
}

TEST(Integrator, TrapezoidIsExactForLinear)
{
    NumericalIntegrator I;
    EXPECT_NEAR(I.trapezoidal([](double x) { return 2.0 * x - 1.0; }, 0.0, 3.0, 7), 6.0, 1e-14);
}

// A missing quadrature file is only printed; the tables stay empty and the code
// later indexes them (ParticleSystem::calculate_particle_number uses alpha 1).
TEST(KnownIssue, MissingQuadratureFileIsAnError)
{
    NumericalIntegrator I;
    EXPECT_ANY_THROW(I.load_integration_tables("/nonexistent/gauss_laguerre_a1.dat", "laguerre", 1));
}
