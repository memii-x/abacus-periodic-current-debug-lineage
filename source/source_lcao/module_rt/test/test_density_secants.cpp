#include "source_lcao/module_rt/density_secants.h"
#include "source_base/parallel_comm.h"
#include <gtest/gtest.h>

namespace
{
class DensitySecantsTest : public ::testing::Test
{
  protected:
#ifdef __MPI
    // The zone math test driver intentionally initializes POOL_WORLD to null.
    MPI_Comm saved = MPI_COMM_NULL;
    void SetUp() override
    {
        saved = POOL_WORLD;
        POOL_WORLD = MPI_COMM_WORLD;
    }
    void TearDown() override { POOL_WORLD = saved; }
#endif
    module_rt::DensitySecants history;
    std::vector<double> delta;
};

TEST_F(DensitySecantsTest, ExactAffineMapAndChangeOfField)
{
    // F(x) = b + diag(-.05, .02) x, first b=(1,0), then b=(3,2).
    const double zero[] = {0., 0.};
    const double first[] = {1., 0.};
    const double next[] = {.95, 0.};
    history.begin(4, 2, 4, true);
    history.observe(zero, first, true, delta, false);
    EXPECT_TRUE(delta.empty());
    history.observe(first, next, true, delta, false);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(next[0] + delta[0], 1. / 1.05, 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);

    history.begin(5, 2, 4, true);
    const double field[] = {3., 2.};
    history.observe(zero, field, true, delta, false);
    EXPECT_EQ(history.rank(), 1);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(field[0] + delta[0], 3. / 1.05, 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);

    const double x[] = {1., 1.};
    const double y[] = {2.95, 2.02};
    history.observe(x, y, true, delta, false);
    EXPECT_EQ(history.rank(), 2);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(y[0] + delta[0], 3. / 1.05, 1e-13);
    EXPECT_NEAR(y[1] + delta[1], 2. / .98, 1e-13);

    history.observe(x, y, false, delta, false);
    EXPECT_EQ(history.rank(), 2);
    EXPECT_TRUE(delta.empty());
    history.begin(7, 2, 4, true);
    EXPECT_EQ(history.rank(), 0);
    history.observe(zero, first, true, delta, false);
    history.observe(first, next, true, delta, false);
    ASSERT_EQ(history.rank(), 1);
    history.begin(8, 2, 4, false);
    EXPECT_EQ(history.rank(), 0);
}

TEST_F(DensitySecantsTest, ExpandingResponseDoesNotModifyPicard)
{
    const double x = 0.;
    const double y = 1.;
    const double z = 3.;
    history.begin(1, 1, 4, false);
    history.observe(&x, &y, true, delta, false);
    history.observe(&y, &z, true, delta, false);
    EXPECT_TRUE(delta.empty());
    EXPECT_EQ(history.rank(), 0);
}

#ifdef __MPI
TEST_F(DensitySecantsTest, FitsOneCoefficientAcrossUnequalSlabs)
{
    int ranks = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, rank);
    const int local = rank + 1;
    const auto slope = [](int r) { return r % 2 == 0 ? -.05 : .02; };
    std::vector<double> x(local, 0.);
    std::vector<double> y(local, 1.);
    std::vector<double> z(local, 1. + slope(rank));
    history.begin(2, local, 4, true);
    history.observe(x.data(), y.data(), true, delta, false);
    history.observe(y.data(), z.data(), true, delta, false);
    double numerator = 0.;
    double denominator = 0.;
    for (int r = 0; r < ranks; ++r)
    {
        const double v = 1. - slope(r);
        numerator += (r + 1) * v * slope(r);
        denominator += (r + 1) * v * v;
    }
    ASSERT_EQ(delta.size(), x.size());
    for (double d : delta)
    {
        EXPECT_NEAR(d, slope(rank) * numerator / denominator, 1e-13);
    }
}
#endif

TEST_F(DensitySecantsTest, SpectralScaleActsOnUnmeasuredDirection)
{
    const double x[] = {0., 0.};
    const double first[] = {1., 0.};
    const double next[] = {.95, 0.};
    history.begin(0, 2, 3, true);
    history.observe(x, first, true, delta, true);
    history.observe(first, next, true, delta, true);
    history.begin(1, 2, 3, true);
    const double rotated[] = {0., 1.};
    history.observe(x, rotated, true, delta, true);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(delta[0], 0., 1.e-13);
    EXPECT_NEAR(delta[1], -.05/1.05, 1.e-13);
}
} // namespace
