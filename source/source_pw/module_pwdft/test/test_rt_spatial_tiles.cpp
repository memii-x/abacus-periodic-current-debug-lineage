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

TEST(SpatialTiles, PreservesUnsupportedGeometry)
{
    const Shape prime = {{47,53,61}};
    const Shape base = {{1,1,1}};
    EXPECT_EQ(base, choose(prime, base, 4, {{0.01,0.02,0.03}}));
    EXPECT_EQ(base, choose({{72,72,72}}, base, 4, {{0.01,0.0,0.03}}));
}
} // namespace
