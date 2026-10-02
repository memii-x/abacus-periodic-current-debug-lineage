#include "source_lcao/module_ri/hybrid_gauge_phase.h"

#include "gtest/gtest.h"

#include <cmath>

TEST(HybridGaugePhase, NegativeRIConventionAndRoundTrip)
{
    const ModuleBase::Vector3<double> source_A(0.3, -0.1, 0.2);
    const ModuleBase::Vector3<double> translation(2.0, 3.0, -1.0);
    const std::complex<double> phase = RI_2D_Comm::hybrid_input_phase(source_A, translation);
    EXPECT_NEAR(phase.real(), std::cos(0.1), 1e-15);
    EXPECT_NEAR(phase.imag(), -std::sin(0.1), 1e-15);
    const ModuleBase::Vector3<double> reverse_A(-0.3, 0.1, -0.2);
    const std::complex<double> reverse = RI_2D_Comm::hybrid_input_phase(reverse_A, translation);
    EXPECT_NEAR(std::abs(phase * reverse - std::complex<double>(1.0, 0.0)), 0.0, 1e-15);
}

TEST(HybridGaugePhase, ExplicitSourceFrameAndUnchangedCache)
{
    const std::array<int, 3> cell = {{1, -1, 0}};
    const auto key = std::make_pair(2, cell);
    RI_2D_Comm::HybridGaugeComplexDensity original(2);
    original[1][0][key] = RI::Tensor<std::complex<double>>({1, 2});
    original[1][0][key](0, 0) = std::complex<double>(0.7, 0.4);
    original[1][0][key](0, 1) = std::complex<double>(-0.2, 0.1);
    auto transformed = original;
    const ModuleBase::Matrix3 lattice(2.0, 0.5, 0.0,
                                     0.0, 3.0, 0.2,
                                     0.0, 0.0, 4.0);
    const ModuleBase::Vector3<double> source_A(0.2, 0.1, -0.3);
    RI_2D_Comm::apply_hybrid_input_phase(lattice, 2.0, source_A, transformed);
    // R=(a1-a2)*lat0=(4,-5,-0.4), A.R=0.42.
    const std::complex<double> expected_phase(std::cos(0.42), -std::sin(0.42));
    const std::complex<double> source(0.7, 0.4);
    EXPECT_NEAR(std::abs(transformed[1][0][key](0, 0) - source * expected_phase), 0.0, 1e-15);
    EXPECT_EQ(original[1][0][key](0, 0), source);
    EXPECT_NE(original[1][0][key].ptr(), transformed[1][0][key].ptr());
    EXPECT_TRUE(transformed[0].empty());
}

TEST(HybridGaugePhase, EqualPhysicalDensityAcrossTwoSourceFrames)
{
    const ModuleBase::Vector3<double> translation(1.1, -0.5, 0.3);
    const ModuleBase::Vector3<double> left_A(0.1, 0.2, -0.1);
    const ModuleBase::Vector3<double> right_A(0.4, -0.1, 0.2);
    const std::complex<double> physical(0.7, -0.2);
    const auto left_phase = RI_2D_Comm::hybrid_input_phase(left_A, translation);
    const auto right_phase = RI_2D_Comm::hybrid_input_phase(right_A, translation);
    const auto left_raw = physical / left_phase;
    const auto right_raw = physical / right_phase;
    const auto common_mixed = 0.4 * left_raw * left_phase + 0.6 * right_raw * right_phase;
    EXPECT_NEAR(std::abs(common_mixed - physical), 0.0, 1e-15);
    const auto wrong_stage_mixed = (0.4 * left_raw + 0.6 * right_raw) * right_phase;
    EXPECT_GT(std::abs(wrong_stage_mixed - physical), 0.01);
}
