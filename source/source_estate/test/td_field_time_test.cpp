#include "../module_pot/td_field_time.h"

#include <gtest/gtest.h>

#include <cmath>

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

TEST(TDFieldTimeTest, InverseErfcRoundTrips)
{
    const double values[] = {2.0e-8, 2.0e-4, 0.2, 1.0, 1.8};
    for (const double value : values)
    {
        EXPECT_NEAR(std::erfc(elecstate::td_field_time::inverse_erfc(value)), value, 1.0e-14);
    }
    const double small_value = 1.0e-100;
    EXPECT_NEAR(std::erfc(elecstate::td_field_time::inverse_erfc(small_value)) / small_value, 1.0, 1.0e-12);
}

TEST(TDFieldTimeTest, ShiftedErfStartsAtZeroAndApproachesPlateau)
{
    const double k = 0.7;
    const double c = 1.0e-4;
    const double center = elecstate::td_field_time::shifted_erf_center(k, c);
    EXPECT_NEAR(elecstate::td_field_time::shifted_erf_envelope(0.0, k, c), 0.0, 1.0e-15);
    EXPECT_NEAR(elecstate::td_field_time::shifted_erf_envelope(center, k, c),
                (0.5 - c) / (1.0 - c),
                1.0e-14);
    EXPECT_NEAR(elecstate::td_field_time::shifted_erf_envelope(center + 12.0 / k, k, c), 1.0, 1.0e-14);
}

} // namespace
