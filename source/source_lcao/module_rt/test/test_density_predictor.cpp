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
} // namespace
