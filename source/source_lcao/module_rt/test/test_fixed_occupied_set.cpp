#include "source_lcao/module_rt/fixed_occupied_set.h"
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

TEST(FixedOccupiedSet, KeepsTinyWeightsAndFreezesNonprefixBands)
{
    module_rt::FixedOccupiedSet set;
    double weights[] = {0.0, 1e-300, 0.0, 0.2, 0.0, 0.0, 0.0, 0.0};
    set.capture(2, 4, weights);
    ASSERT_TRUE(set.ready());
    EXPECT_EQ(set.bands()[0], (std::vector<int>{1, 3}));
    EXPECT_TRUE(set.bands()[1].empty());
    EXPECT_EQ(set.positive_weights()[0], (std::vector<double>{1e-300, 0.2}));
    EXPECT_TRUE(set.positive_weights()[1].empty());
    set.validate(2, 4, weights);
    weights[1] = 0.0;
    EXPECT_THROW(set.validate(2, 4, weights), std::logic_error);
    EXPECT_EQ(set.bands()[0], (std::vector<int>{1, 3}));
    EXPECT_THROW(set.capture(2, 4, weights), std::logic_error);
}

TEST(FixedOccupiedSet, RejectsInvalidCaptureTransactionally)
{
    module_rt::FixedOccupiedSet set;
    double weights[] = {1.0, -0.1};
    EXPECT_THROW(set.validate(1, 2, weights), std::logic_error);
    EXPECT_THROW(set.capture(1, 2, weights), std::invalid_argument);
    EXPECT_FALSE(set.ready());
    weights[1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(set.capture(1, 2, weights), std::invalid_argument);
    EXPECT_FALSE(set.ready());
    weights[1] = 0.0;
    set.capture(1, 2, weights);
    EXPECT_THROW(set.validate(2, 1, weights), std::logic_error);
}
