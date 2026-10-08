#include "../fixed_ion_phase_jet.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
const std::array<double, 3> displacement = {{2.0, -1.0, 0.3}};
const std::array<double, 3> a = {{0.1, 0.02, -0.3}};
const std::array<double, 3> e = {{0.2, -0.04, 0.1}};
const std::array<double, 3> edot = {{0.07, 0.01, -0.02}};
const std::array<double, 3> eddot = {{-0.06, 0.03, 0.04}};

Complex exact_at(const double t)
{
    double angle = 0.37;
    for (int i = 0; i < 3; ++i)
    {
        angle += displacement[i] * (a[i] - e[i] * t - edot[i] * t * t / 2 - eddot[i] * t * t * t / 6);
    }
    return std::exp(Complex(0.0, angle));
}
}

TEST(FixedIonPhaseJet, ConstantFieldAndConjugateTranslation)
{
    const std::array<double, 3> zero = {{0.0, 0.0, 0.0}};
    const auto result = module_rt::fixed_ion_phase_jet(0.37, displacement, a, e, zero, zero);
    const double x = 0.47;
    const Complex phase = exact_at(0.0);
    const Complex multiplier(0.0, -x);
    Complex expected = phase;
    for (int order = 0; order < 4; ++order)
    {
        EXPECT_LT(std::abs(result[order] - expected), 2e-14);
        expected *= multiplier;
    }
    const std::array<double, 3> negative_displacement = {{-2.0, 1.0, -0.3}};
    const auto opposite = module_rt::fixed_ion_phase_jet(-0.37, negative_displacement, a, e, zero, zero);
    for (int order = 0; order < 4; ++order)
    {
        EXPECT_LT(std::abs(opposite[order] - std::conj(result[order])), 2e-14);
    }
}

TEST(FixedIonPhaseJet, PolynomialTimeFiniteDifference)
{
    const auto result = module_rt::fixed_ion_phase_jet(0.37, displacement, a, e, edot, eddot);
    const double h1 = 1e-5;
    const double h2 = 1e-3;
    const double h3 = 3e-3;
    const Complex first = (exact_at(h1) - exact_at(-h1)) / (2 * h1);
    const Complex second = (exact_at(h2) - 2.0 * exact_at(0.0) + exact_at(-h2)) / (h2 * h2);
    const Complex third = (exact_at(2 * h3) - 2.0 * exact_at(h3) + 2.0 * exact_at(-h3)
                           - exact_at(-2 * h3)) / (2 * h3 * h3 * h3);
    EXPECT_LT(std::abs(result[1] - first), 2e-10);
    EXPECT_LT(std::abs(result[2] - second), 2e-7);
    EXPECT_LT(std::abs(result[3] - third), 2e-6);
}

TEST(FixedIonPhaseJet, RejectsNonfiniteAndOverflow)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::fixed_ion_phase_jet(nan, displacement, a, e, edot, eddot), std::runtime_error);
    auto broken = e;
    broken[1] = nan;
    const auto before = broken;
    EXPECT_THROW(module_rt::fixed_ion_phase_jet(0.37, displacement, a, broken, edot, eddot), std::runtime_error);
    EXPECT_EQ(broken[0], before[0]);
    EXPECT_TRUE(std::isnan(broken[1]));
    broken[0] = 1e200;
    broken[1] = 0.0;
    EXPECT_THROW(module_rt::fixed_ion_phase_jet(0.37, displacement, a, broken, edot, eddot), std::runtime_error);
}
