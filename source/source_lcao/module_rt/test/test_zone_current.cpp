#include "source_lcao/module_rt/zone_current.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <stdexcept>

#if 1 // Run the same oracle with both integer interfaces
namespace
{
using module_rt::CurrentFrame;
using module_rt::ZonePair;
using module_rt::ZoneVector;

CurrentFrame spinor()
{
    CurrentFrame frame;
    frame.n = 2;
    frame.bands = 2;
    frame.lat0 = 1.6;
    frame.field = ZoneVector(.03, -.05, .07);
    frame.lattice = {{ZoneVector(1, .1, .2), ZoneVector(.3, 1, 0), ZoneVector(0, .4, .9)}};
    const ZonePair full{0, 0, 2, 2, 0, {{0, 0, 0}, {-1, 2, 0}}};
    const ZonePair image{0, 0, 2, 2, 0, {{-1, 2, 0}}};
    frame.banks[0].pairs = {full};
    frame.banks[0].values = {.7, {.3, -.4}, {0, .2}, -.9, .1, {0, .4}, {.07, -.2}, -.2};
    frame.banks[1].pairs = {full};
    frame.banks[1].values = {1.1, {0, .02}, {0, -.02}, 1.3, .004, 0., 0., .01};
    for (int d = 1; d <= 3; ++d)
    {
        frame.banks[1 + d].pairs = {image};
        frame.banks[1 + d].values = {.06 * d, .08 * d, .01 * d, -.1 * d};
    }
    for (int k = 0; k < 13; ++k)
    {
        frame.points.emplace_back(.07 * k, .19, 0);
        frame.coefficients.insert(frame.coefficients.end(), {{0, .3}, {.2, -.7}, .41, {0, .05}});
        frame.weights.insert(frame.weights.end(), {.2, .04});
    }
    return frame;
}

TEST(ZoneCurrent, NonHermitianUnequalWeightsAndTail)
{
    // Independent direct 2x2 inverse, full velocity and diagonal band trace.
    const auto frame = spinor();
    module_rt::CurrentTimes timing;
    const auto values = module_rt::local_current(frame, timing);
    ASSERT_EQ(13u, values.size());
    const int index[] = {0, 1, 12};
    const double expected[][3] = {{.00242850895948414, -.0106088439088694, .00155742990517919},
                                  {.00265583698699668, -.0220397603796082, -.00216264991071426},
                                  {-.000552381815104668, .0174982880923864, .00523287371120292}};
    for (int i = 0; i < 3; ++i)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(expected[i][d], values[index[i]][d], 1.e-13);
        }
    }
}

TEST(ZoneCurrent, ScalarOverlapAndPositionsKeepSpinMixingInH)
{
    auto frame = spinor();
    frame.banks[1].values = {1.2, 0., 0., 1.2, .04, 0., 0., .04};
    for (int d = 1; d <= 3; ++d)
    {
        frame.banks[1 + d].values = {.1 * d, 0., 0., .1 * d};
    }
    module_rt::CurrentTimes timing;
    const auto small = module_rt::local_current(frame, timing);
    EXPECT_EQ(2, timing.spin);
    // Even a tiny spin mixing term must disable compression.
    frame.banks[4].values[1] = 1.e-200;
    const auto full = module_rt::local_current(frame, timing);
    EXPECT_EQ(1, timing.spin);
    for (std::size_t k = 0; k < full.size(); ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(small[k][d], full[k][d], 1.e-13);
        }
    }
}

TEST(ZoneCurrent, RejectsSingularOverlapAndIncompleteColumns)
{
    auto frame = spinor();
    module_rt::CurrentTimes timing;
    auto& s = frame.banks[1].values;
    std::fill(s.begin(), s.end(), module_rt::ZoneScalar{});
    EXPECT_THROW(module_rt::local_current(frame, timing), std::runtime_error);
    auto odd = spinor();
    odd.n = 3;
    odd.coefficients.resize(odd.points.size() * 3 * odd.bands);
    EXPECT_THROW(module_rt::local_current(odd, timing), std::invalid_argument);
    frame.coefficients.pop_back();
    EXPECT_THROW(module_rt::local_current(frame, timing), std::invalid_argument);
}
} // namespace
#endif
