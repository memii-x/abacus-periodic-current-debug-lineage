#include "../module_fft/fft_line_batch.h"
#include <gtest/gtest.h>

using ModuleBase::fft_line_batch;

TEST(FftLineBatch, WholePlanAndExplicitRequest)
{
    EXPECT_EQ(0, fft_line_batch(16, 68, 2, 64, false));
    EXPECT_EQ(64, fft_line_batch(16, 68, 2, 64, true));
    EXPECT_EQ(0, fft_line_batch(64, 0, 4, 64, true));
    EXPECT_EQ(0, fft_line_batch(64, 129, 1, 64, true));
    EXPECT_EQ(0, fft_line_batch(480, 64, 4, 64, true));
    EXPECT_EQ(256, fft_line_batch(108, 6480, 4, 256, false));
    EXPECT_EQ(64, fft_line_batch(480, 855, 4, 64, false));
}

TEST(FftLineBatch, BalancedTailAndAlignment)
{
    EXPECT_EQ(40, fft_line_batch(40, 148, 4, 64, false));
    EXPECT_EQ(76, fft_line_batch(40, 148, 2, 64, false));
    for (int threads : {2, 3, 4, 7, 16})
    {
        for (int lines = 65; lines < 64 * (threads+1); ++lines)
        {
            const int width = fft_line_batch(120, lines, threads, 64, false);
            ASSERT_GT(width, 0);
            EXPECT_EQ(width % 4, 0);
            EXPECT_LE((lines + width - 1) / width, threads);
        }
    }
}
