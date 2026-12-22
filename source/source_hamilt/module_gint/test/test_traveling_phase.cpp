#include "source_hamilt/module_gint/traveling_phase.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
using Vector = ModuleBase::Vector3<double>;
using Complex = std::complex<double>;
Complex gaussian(const Vector& x, const Vector& velocity)
{
    const double envelope = std::exp(-0.7 * x.norm2());
    const double phase = velocity * x;
    return envelope * std::polar(1.0, phase);
}
}

TEST(TravelingPhase, ZeroVelocityAndAcceleration)
{
    ModuleGint::TravelingRate rate;
    const Vector x(1.0, -2.0, 0.5);
    const auto phase = ModuleGint::traveling_phase(x, rate);
    EXPECT_EQ(phase.value, Complex(1.0, 0.0));
    EXPECT_EQ(phase.increment, Complex(0.0, 0.0));
    EXPECT_EQ(phase.time_derivative, Complex(0.0, 0.0));
    for (const auto derivative : phase.gradient) { EXPECT_EQ(derivative, Complex(0.0, 0.0)); }
}

TEST(TravelingPhase, SpatialDerivativeOfBoostedGaussian)
{
    ModuleGint::TravelingRate rate;
    rate.velocity = Vector(0.17, -0.31, 0.09);
    const Vector x(0.4, -0.7, 1.1);
    const auto phase = ModuleGint::traveling_phase(x, rate);
    const double envelope = std::exp(-0.7 * x.norm2());
    const double epsilon = 1.0e-5;
    for (int d = 0; d < 3; ++d)
    {
        Vector plus = x;
        Vector minus = x;
        plus[d] += epsilon;
        minus[d] -= epsilon;
        const Complex difference = (gaussian(plus, rate.velocity) - gaussian(minus, rate.velocity)) / (2.0 * epsilon);
        const Complex derivative = envelope * (phase.gradient[d] - 1.4 * x[d] * phase.value);
        EXPECT_LT(std::abs(difference - derivative), 1.0e-9);
    }
}

TEST(TravelingPhase, AccelerationAndMovingCenterCountedOnce)
{
    ModuleGint::TravelingRate rate;
    rate.velocity = Vector(0.17, -0.31, 0.09);
    rate.acceleration = Vector(-0.08, 0.04, 0.11);
    rate.center_velocity = Vector(0.13, -0.27, 0.05);
    const Vector x(0.4, -0.7, 1.1);
    const double epsilon = 1.0e-5;
    const Vector x_plus = x - epsilon * rate.center_velocity;
    const Vector x_minus = x + epsilon * rate.center_velocity;
    const Vector velocity_plus = rate.velocity + epsilon * rate.acceleration;
    const Vector velocity_minus = rate.velocity - epsilon * rate.acceleration;
    const Complex difference = (gaussian(x_plus, velocity_plus) - gaussian(x_minus, velocity_minus)) / (2.0 * epsilon);
    const auto phase = ModuleGint::traveling_phase(x, rate);
    const double envelope = std::exp(-0.7 * x.norm2());
    const double translation = 1.4 * (x * rate.center_velocity);
    const Complex derivative = envelope * (phase.time_derivative + translation * phase.value);
    EXPECT_LT(std::abs(difference - derivative), 1.0e-9);
}

TEST(TravelingPhase, CommonBoostHasExactPairPhase)
{
    ModuleGint::TravelingRate rate;
    rate.velocity = Vector(0.17, -0.31, 0.09);
    const Vector x(0.4, -0.7, 1.1);
    const Vector separation(1.0, 0.3, -0.2);
    const Vector right_coordinate = x - separation;
    const auto left = ModuleGint::traveling_phase(x, rate);
    const auto right = ModuleGint::traveling_phase(right_coordinate, rate);
    const double angle = -(rate.velocity * separation);
    const Complex expected = std::polar(1.0, angle);
    EXPECT_LT(std::abs(std::conj(left.value) * right.value - expected), 1.0e-14);
}
