#include "source_lcao/module_rt/density_predictor.h"
#include <gtest/gtest.h>

namespace
{
using module_rt::DensityPredictor;

TEST(DensityPredictor, OnlyConsecutiveAcceptedFramesInOneInterval)
{
    DensityPredictor history(true);
    double dm[2] = {};
    double values[4][3] = {};
    double* rho[] = {values[0], values[1], values[2], values[3]};
    const DensityPredictor::View v{dm, 2, rho, 3};
    for (int q = 1; q <= 5; ++q)
    {
        dm[1] = -1.0;
        EXPECT_EQ(history.apply(q, v), q >= 4);
        const double expected = q * q;
        if (q >= 4)
        {
            EXPECT_DOUBLE_EQ(dm[1], expected);
            EXPECT_DOUBLE_EQ(rho[0][2], 2.0 + expected);
            EXPECT_DOUBLE_EQ(rho[3][1], 1.0 - 2.0 * expected);
        }
        else
        {
            EXPECT_DOUBLE_EQ(dm[1], -1.0);
        }
        dm[1] = expected;
        rho[0][2] = 2.0 + expected;
        rho[3][1] = 1.0 - 2.0 * expected;
        history.accept(q, v);
    }
    EXPECT_FALSE(history.apply(7, v));
    history.accept(7, v);
    EXPECT_FALSE(history.apply(8, v));
    DensityPredictor next(true);
    EXPECT_FALSE(next.apply(6, v));
}

TEST(DensityPredictor, AutomaticRequestHonorsExplicitOverrides)
{
    unsetenv("ABACUS_RT_PREDICT");
    unsetenv("ABACUS_RT_ZONE");
    EXPECT_EQ(DensityPredictor::request_auto(false, true), nullptr);
    EXPECT_EQ(DensityPredictor::request_auto(true, false), nullptr);
    std::unique_ptr<DensityPredictor> automatic = DensityPredictor::request_auto(true, true);
    ASSERT_NE(automatic, nullptr);

    double dm[1] = {};
    double values[4][1] = {};
    double* rho[] = {values[0], values[1], values[2], values[3]};
    const DensityPredictor::View v{dm, 1, rho, 1};
    for (int q = 1; q <= 3; ++q)
    {
        dm[0] = static_cast<double>(q * q);
        for (int s = 0; s < 4; ++s)
        {
            rho[s][0] = static_cast<double>((s + 1) * q * q);
        }
        automatic->accept(q, v);
    }
    EXPECT_TRUE(automatic->apply(4, v));
    EXPECT_DOUBLE_EQ(dm[0], 16.0);
    for (int s = 0; s < 4; ++s)
    {
        EXPECT_DOUBLE_EQ(rho[s][0], static_cast<double>((s + 1) * 16));
    }

    setenv("ABACUS_RT_PREDICT", "off", 1);
    EXPECT_EQ(DensityPredictor::request_auto(true, true), nullptr);
    unsetenv("ABACUS_RT_PREDICT");
}
} // namespace
