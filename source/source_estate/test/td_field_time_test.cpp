#include "../module_pot/td_field_time.h"

#include <cmath>

#include <gtest/gtest.h>

namespace
{

using elecstate::td_field_time::PropagationInterval;
using elecstate::td_field_time::SampleSide;

TEST(TDFieldTimeTest, Q0NeverIntegratesFutureInterval)
{
    const PropagationInterval interval = elecstate::td_field_time::make_interval(0, 0, 3, 2);
    EXPECT_FALSE(interval.propagates);
    EXPECT_FALSE(interval.active);
    EXPECT_EQ(interval.first_sample, 0);
    EXPECT_EQ(interval.last_sample, 2);
}

TEST(TDFieldTimeTest, EndpointUsesArrivalInterval)
{
    const PropagationInterval q1 = elecstate::td_field_time::make_interval(1, 1, 3, 2);
    const PropagationInterval q2 = elecstate::td_field_time::make_interval(2, 1, 3, 2);

    ASSERT_TRUE(q1.active);
    EXPECT_EQ(q1.first_sample, 0);
    EXPECT_EQ(q1.last_sample, 2);
    ASSERT_TRUE(q2.active);
    EXPECT_EQ(q2.first_sample, 2);
    EXPECT_EQ(q2.last_sample, 4);

    const double q1_simpson = (elecstate::td_field_time::sample_position(q1.first_sample, 2)
                                + 4.0 * elecstate::td_field_time::sample_position(q1.first_sample + 1, 2)
                                + elecstate::td_field_time::sample_position(q1.last_sample, 2))
                               / 6.0;
    const double q2_simpson = (elecstate::td_field_time::sample_position(q2.first_sample, 2)
                                + 4.0 * elecstate::td_field_time::sample_position(q2.first_sample + 1, 2)
                                + elecstate::td_field_time::sample_position(q2.last_sample, 2))
                               / 6.0;
    EXPECT_DOUBLE_EQ(q1_simpson, 0.5);
    EXPECT_DOUBLE_EQ(q2_simpson, 1.5);
}

TEST(TDFieldTimeTest, DelayedStartAndInclusiveEndSelectIntervals)
{
    EXPECT_FALSE(elecstate::td_field_time::make_interval(2, 3, 4, 2).active);
    EXPECT_TRUE(elecstate::td_field_time::make_interval(3, 3, 4, 2).active);
    EXPECT_TRUE(elecstate::td_field_time::make_interval(4, 3, 4, 2).active);
    EXPECT_FALSE(elecstate::td_field_time::make_interval(5, 3, 4, 2).active);
}

TEST(TDFieldTimeTest, TrapezoidUsesEverySamplePosition)
{
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(0.0, 1.0, 2.0, 4.0), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(0.5, 1.0, 2.0, 4.0), 0.5);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(1.0, 1.0, 2.0, 4.0), 1.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(2.0, 1.0, 2.0, 4.0), 1.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(3.0, 1.0, 2.0, 4.0), 0.5);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::trapezoid_envelope(4.0, 1.0, 2.0, 4.0), 0.0);
}

TEST(TDFieldTimeTest, HeavisideSeparatesArrivalAndPublicValues)
{
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::heaviside_envelope(2.5, 3.0, SampleSide::Interior), 1.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::heaviside_envelope(3.0, 3.0, SampleSide::Minus), 1.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::heaviside_envelope(3.0, 3.0, SampleSide::Plus), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::heaviside_envelope(3.0, 3.0, SampleSide::Public), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::heaviside_envelope(3.5, 3.0, SampleSide::Interior), 0.0);
}

TEST(TDFieldTimeTest, ShiftedErfUsesPhysicalCenterAndIsNormalizedAtZero)
{
    const double steepness = 0.7;
    const double center = 6.25;
    const double tail = elecstate::td_field_time::shifted_erf_left_tail(steepness, center);

    EXPECT_DOUBLE_EQ(tail, 0.5 * std::erfc(steepness * center));
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_envelope(0.0, steepness, center), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_envelope(center, steepness, center),
                     (0.5 - tail) / (1.0 - tail));
    EXPECT_NEAR(elecstate::td_field_time::shifted_erf_envelope(center + 12.0 / steepness, steepness, center),
                1.0,
                1.0e-14);
}

TEST(TDFieldTimeTest, ShiftedErfSamplesTheSamePhysicalFieldAtDifferentTimeSteps)
{
    const double steepness = 0.45;
    const double center = 7.0;
    for (int coarse_step = 0; coarse_step <= 300; ++coarse_step)
    {
        const double time_at_004_fs = static_cast<double>(coarse_step) * 0.04;
        const double time_at_002_fs = static_cast<double>(2 * coarse_step) * 0.02;
        EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_envelope(time_at_004_fs, steepness, center),
                         elecstate::td_field_time::shifted_erf_envelope(time_at_002_fs, steepness, center));
    }
}

TEST(TDFieldTimeTest, ShiftedErfAcceptsAnUnderflowedLeftTail)
{
    const double steepness = 1.0;
    const double center = 30.0;

    EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_left_tail(steepness, center), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_envelope(0.0, steepness, center), 0.0);
    EXPECT_DOUBLE_EQ(elecstate::td_field_time::shifted_erf_envelope(center, steepness, center), 0.5);
    EXPECT_TRUE(std::isfinite(elecstate::td_field_time::shifted_erf_envelope(center + 12.0, steepness, center)));
}

} // namespace
