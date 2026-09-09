#include "source_lcao/module_rt/td_observable_sampling.h"

#include <cmath>

#include <gtest/gtest.h>

TEST(TDObservableSamplingTest, ZeroIntervalSamplesEveryElectronicStep)
{
    EXPECT_TRUE(module_rt::should_sample_td_observable(0, 0.05, 0.0, 0.0, -1.0, -1.0));
    EXPECT_TRUE(module_rt::should_sample_td_observable(7, 0.05, 0.0, 0.0, -1.0, -1.0));
}

TEST(TDObservableSamplingTest, RegularIntervalUsesPhysicalTime)
{
    EXPECT_TRUE(module_rt::should_sample_td_observable(0, 0.05, 0.2, 0.0, -1.0, -1.0));
    EXPECT_TRUE(module_rt::should_sample_td_observable(4, 0.05, 0.2, 0.0, -1.0, -1.0));
    EXPECT_TRUE(module_rt::should_sample_td_observable(8, 0.05, 0.2, 0.0, -1.0, -1.0));
    EXPECT_FALSE(module_rt::should_sample_td_observable(2, 0.05, 0.2, 0.0, -1.0, -1.0));
}

TEST(TDObservableSamplingTest, DenseWindowOverridesRegularInterval)
{
    const double regular_interval = 0.2;
    const double dense_interval = 0.1;
    const double dense_start = 0.4;
    const double dense_end = 0.8;

    EXPECT_TRUE(module_rt::should_sample_td_observable(8, 0.05, regular_interval, dense_interval, dense_start, dense_end));
    EXPECT_FALSE(module_rt::should_sample_td_observable(9, 0.05, regular_interval, dense_interval, dense_start, dense_end));
    EXPECT_TRUE(module_rt::should_sample_td_observable(10, 0.05, regular_interval, dense_interval, dense_start, dense_end));
    EXPECT_TRUE(module_rt::should_sample_td_observable(16, 0.05, regular_interval, dense_interval, dense_start, dense_end));
    EXPECT_FALSE(module_rt::should_sample_td_observable(18, 0.05, regular_interval, dense_interval, dense_start, dense_end));
    EXPECT_TRUE(module_rt::should_sample_td_observable(20, 0.05, regular_interval, dense_interval, dense_start, dense_end));
}

TEST(TDObservableSamplingTest, NonIntegralPhysicalIntervalUsesNearestElectronicStride)
{
    // 0.13 fs is rounded to three 0.05 fs electronic steps (0.15 fs).
    EXPECT_TRUE(module_rt::should_sample_td_observable(0, 0.05, 0.13, 0.0, -1.0, -1.0));
    EXPECT_FALSE(module_rt::should_sample_td_observable(2, 0.05, 0.13, 0.0, -1.0, -1.0));
    EXPECT_TRUE(module_rt::should_sample_td_observable(3, 0.05, 0.13, 0.0, -1.0, -1.0));
}

TEST(TDObservableSamplingTest, InvalidElectronicStepIsNotSampled)
{
    EXPECT_FALSE(module_rt::should_sample_td_observable(-1, 0.05, 0.2, 0.0, -1.0, -1.0));
    EXPECT_FALSE(module_rt::should_sample_td_observable(1, 0.0, 0.2, 0.0, -1.0, -1.0));
    EXPECT_FALSE(module_rt::should_sample_td_observable(1, std::nan(""), 0.2, 0.0, -1.0, -1.0));
}
