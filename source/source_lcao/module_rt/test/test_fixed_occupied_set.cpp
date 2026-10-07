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

TEST(FixedOccupiedSet, ReinitializationDropsOldSelectionAndAcceptsNewLayout)
{
    module_rt::FixedOccupiedSet set;
    const double old_weights[] = {0, .7, 0, 1e-300};
    set.capture(1,4,old_weights);
    EXPECT_EQ(set.bands()[0], (std::vector<int>{1,3}));
    set.reset();
    EXPECT_FALSE(set.ready());
    EXPECT_TRUE(set.bands().empty());
    EXPECT_TRUE(set.positive_weights().empty());
    EXPECT_THROW(set.validate(1,4,old_weights), std::logic_error);
    const double new_weights[] = {.2,0,0,.3};
    set.capture(2,2,new_weights);
    set.validate(2,2,new_weights);
    EXPECT_EQ(set.bands()[0], (std::vector<int>{0}));
    EXPECT_EQ(set.bands()[1], (std::vector<int>{1}));
    EXPECT_THROW(set.validate(1,4,old_weights), std::logic_error);
    set.reset();
    set.reset();
    EXPECT_FALSE(set.ready());
    set.capture(1,4,old_weights);
    set.validate(1,4,old_weights);
}
