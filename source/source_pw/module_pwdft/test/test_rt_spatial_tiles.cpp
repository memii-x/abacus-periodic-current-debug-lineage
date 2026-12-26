#include "../rt_spatial_tiles.h"
#include "gtest/gtest.h"

namespace
{
using pw::spatial::Shape;
using pw::spatial::choose;

TEST(SpatialTiles, KeepsMeshAndUsesAllRanks)
{
    const std::array<double, 3> ratios = {{0.008,0.008,0.008}};
    const Shape base = {{3,3,3}};
    for (const int ranks : {2,4,5,7,8})
    {
        for (const Shape& mesh : {Shape{{72,72,72}}, Shape{{45,45,45}}, Shape{{72,108,108}}, Shape{{108,72,45}}})
        {
            const auto b = choose(mesh, base, ranks, ratios);
            for (int i = 0; i < 3; ++i) { EXPECT_EQ(0, mesh[i] % b[i]); }
            EXPECT_GE(mesh[2] / b[2], ranks);
            EXPECT_LE(b[0]*b[1]*b[2], 125);
            EXPECT_LE(pw::spatial::cost(b, mesh[2], ranks, ratios),
                      pw::spatial::cost(base, mesh[2], ranks, ratios));
        }
    }
    const auto b = choose({{72,72,72}}, base, 4, ratios);
    EXPECT_NE(base, b);
    EXPECT_EQ(0, (72 / b[2]) % 4);
}

TEST(SpatialTiles, RepairsEmptySlabsBeforeComparingCost)
{
    const Shape mesh = {{100, 100, 50}};
    const Shape bulk = {{5, 5, 5}};
    const Shape thin = {{5, 5, 2}};
    const Shape single = {{5, 5, 1}};
    const std::array<double, 3> ratios = {{0.011, 0.011, 0.011}};
    EXPECT_EQ(thin, choose(mesh, bulk, 16, ratios));
    EXPECT_EQ(single, choose(mesh, thin, 32, ratios));
    EXPECT_EQ(single, choose(mesh, bulk, 50, ratios));
    EXPECT_EQ(thin, choose(mesh, thin, 51, ratios));
    EXPECT_FALSE(pw::spatial::needs_split(50, 5, 10));
    EXPECT_FALSE(pw::spatial::needs_split(50, 2, 25));
    EXPECT_FALSE(pw::spatial::needs_split(50, 0, 16));
    EXPECT_FALSE(pw::spatial::needs_split(50, 3, 17));
    EXPECT_FALSE(pw::spatial::needs_split(50, 2, 51));
}

TEST(SpatialTiles, SplitOnlyChangesDepthAndPreservesAllPlanes)
{
    const std::array<double, 3> ratios = {{0.011, 0.013, 0.017}};
    for (int nz = 6; nz <= 100; ++nz)
    {
        for (int bz = 2; bz <= 5; ++bz)
        {
            if (nz % bz) { continue; }
            const Shape mesh = {{72, 80, nz}};
            const Shape original = {{3, 4, bz}};
            for (int ranks = nz / bz + 1; ranks <= nz; ++ranks)
            {
                const Shape result = choose(mesh, original, ranks, ratios);
                ASSERT_EQ(original[0], result[0]);
                ASSERT_EQ(original[1], result[1]);
                ASSERT_GT(result[2], 0);
                ASSERT_EQ(0, nz % result[2]);
                ASSERT_GE(nz / result[2], ranks);
            }
        }
    }
}

TEST(SpatialTiles, RetainsEquivalentOrientations)
{
    const Shape mesh = {{72, 72, 72}};
    const std::array<double, 3> scale = {{0.007, 0.007, 0.007}};
    for (const Shape& current : {Shape{{6, 3, 6}}, Shape{{3, 6, 6}}, Shape{{6, 6, 3}}})
    {
        EXPECT_EQ(current, choose(mesh, current, 4, scale));
    }
    for (const double score : {1.e-18, 1., 1.e18})
    {
        EXPECT_FALSE(pw::spatial::improves(std::nextafter(score, 0.), score));
        EXPECT_TRUE(pw::spatial::improves(0.99 * score, score));
    }
    EXPECT_FALSE(pw::spatial::improves(std::numeric_limits<double>::quiet_NaN(), 1.));
}

TEST(SpatialTiles, PreservesUnsupportedGeometry)
{
    const Shape prime = {{47,53,61}};
    const Shape base = {{1,1,1}};
    EXPECT_EQ(base, choose(prime, base, 4, {{0.01,0.02,0.03}}));
    EXPECT_EQ(base, choose({{72,72,72}}, base, 4, {{0.01,0.0,0.03}}));
}
} // namespace
