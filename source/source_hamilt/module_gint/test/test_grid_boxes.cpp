#include "../grid_boxes.h"
#include <gtest/gtest.h>

namespace
{
using ModuleGint::GridBox;
using ModuleGint::GridCuts;

TEST(GridBoxes, SamePeakSavingsDifferentTraffic)
{
    std::vector<int> widths(40, 100);
    std::fill_n(widths.begin(), 3, 120);
    const GridCuts cuts(1, 1, 40, widths);
    std::vector<GridBox> old_boxes;
    for (int r = 0; r < 4; ++r)
    {
        old_boxes.push_back({{0, 0, 10*r}, {1, 1, 10*r+10}});
    }
    auto grid = old_boxes;
    grid[0].hi[2] = grid[1].lo[2] = 9;
    EXPECT_TRUE(cuts.worth_exchange(old_boxes, grid));
    std::swap(grid[0], grid[1]);
    EXPECT_FALSE(cuts.worth_exchange(old_boxes, grid));
    EXPECT_FALSE(cuts.worth_exchange(old_boxes, old_boxes));
}

TEST(GridBoxes, CopyFloorAndVacuumRecovery)
{
    const std::vector<GridBox> fft = {{{0, 0, 0}, {1, 1, 4}}, {{0, 0, 4}, {1, 1, 8}}};
    const std::vector<GridBox> grid = {{{0, 0, 0}, {1, 1, 2}}, {{0, 0, 2}, {1, 1, 4}}};
    std::vector<int> widths = {1, 1, 1, 1, 0, 0, 0, 0};
    EXPECT_FALSE(GridCuts(1, 1, 8, widths).worth_exchange(fft, grid));
    std::fill_n(widths.begin(), 4, 20);
    EXPECT_TRUE(GridCuts(1, 1, 8, widths).worth_exchange(fft, grid));
}

TEST(GridBoxes, BalancedBulkAndThinSlab)
{
    std::vector<GridBox> fft;
    std::vector<GridBox> grid;
    std::vector<int> widths(8*8*16, 100);
    widths[0] += 1;
    const GridCuts bulk(8, 8, 16, widths);
    EXPECT_FALSE(bulk.plan(4, fft, grid) && bulk.worth_exchange(fft, grid));
    for (int i = 0; i < int(widths.size()); ++i)
    {
        if (i%16 < 6 || i%16 >= 10) { widths[i] = 0; }
    }
    const GridCuts slab(8, 8, 16, widths);
    EXPECT_FALSE(slab.plan(2, fft, grid));
    for (int ranks : {4, 8, 16})
    {
        ASSERT_TRUE(slab.plan(ranks, fft, grid));
        EXPECT_TRUE(slab.worth_exchange(fft, grid));
    }
}
} // namespace
