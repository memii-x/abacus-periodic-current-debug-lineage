#include "../hubbard_current.h"
#include <gtest/gtest.h>

namespace
{
using Complex = std::complex<double>;
using Moments = ModuleRT::HubbardProjectorMoments;

TEST(HubbardCurrent, SignAndRydbergUnits)
{
    const Moments left{{{2.0}, {3.0}, {0.0}, {0.0}}};
    const Moments right{{{5.0}, {7.0}, {0.0}, {0.0}}};
    const auto velocity = ModuleRT::hubbard_commutator(left, right, {2.0}, 1, 0, 0);
    // i[V_Ha,r] = i*(2*7-3*5) when V_Ry=2.
    EXPECT_EQ(velocity[0], Complex(0.0, -1.0));
    EXPECT_EQ(velocity[1], Complex());
    EXPECT_EQ(velocity[2], Complex());
}

TEST(HubbardCurrent, MatchesIndependentDenseCommutator)
{
    // Coordinate eigenbasis gives X_im = r_i B_im and lets us form the
    // independent full-space operator V=B U B^T, then i(V r-r V)/2.
    const double b[3][2] = {{0.2, -0.6}, {0.8, 0.3}, {-0.4, 0.7}};
    const double r[3] = {-1.2, 0.4, 2.7};
    const std::vector<Complex> u{1.4, Complex(0.2, 0.3), Complex(0.2, -0.3), -0.8};
    Complex v[3][3]{};
    Moments moments[3];
    for (int i = 0; i < 3; ++i)
    {
        for (int m = 0; m < 2; ++m)
        {
            moments[i][0].push_back(b[i][m]);
            moments[i][1].push_back(r[i] * b[i][m]);
            moments[i][2].push_back(0.0);
            moments[i][3].push_back(0.0);
        }
        for (int j = 0; j < 3; ++j)
        {
            for (int m = 0; m < 2; ++m)
            {
                for (int n = 0; n < 2; ++n)
                {
                    v[i][j] += b[i][m] * u[2 * m + n] * b[j][n];
                }
            }
        }
    }
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const auto actual = ModuleRT::hubbard_commutator(moments[i], moments[j], u, 1, 0, 0);
            const Complex expected = Complex(0.0, 0.5) * (v[i][j] * r[j] - r[i] * v[i][j]);
            EXPECT_NEAR(std::abs(actual[0] - expected), 0.0, 1e-14);
            const auto reverse = ModuleRT::hubbard_commutator(moments[j], moments[i], u, 1, 0, 0);
            EXPECT_NEAR(std::abs(actual[0] - std::conj(reverse[0])), 0.0, 1e-14);
        }
    }
}

TEST(HubbardCurrent, SpinorBlocksAndCollinearChannels)
{
    const Moments left{{{1.0}, {0.0}, {0.0}, {0.0}}};
    const Moments right{{{1.0}, {2.0}, {0.0}, {0.0}}};
    const std::vector<Complex> u{2.0, Complex(3.0, 4.0), Complex(3.0, -4.0), 5.0};
    for (int s = 0; s < 2; ++s)
    {
        for (int t = 0; t < 2; ++t)
        {
            const auto actual = ModuleRT::hubbard_commutator(left, right, u, 2, s, t);
            EXPECT_EQ(actual[0], Complex(0.0, 1.0) * u[2 * s + t]);
            const auto reverse = ModuleRT::hubbard_commutator(right, left, u, 2, t, s);
            EXPECT_EQ(actual[0], std::conj(reverse[0]));
        }
    }
    const auto up = ModuleRT::hubbard_commutator(left, right, {2.0}, 1, 0, 0);
    const auto down = ModuleRT::hubbard_commutator(left, right, {5.0}, 1, 0, 0);
    EXPECT_EQ(up[0], Complex(0.0, 2.0));
    EXPECT_EQ(down[0], Complex(0.0, 5.0));
}

TEST(HubbardCurrent, OriginShiftAndZeroPotential)
{
    Moments left{{{0.5, -1.0}, {2.0, 3.0}, {1.0, -2.0}, {3.0, 1.0}}};
    Moments right{{{1.0, 2.0}, {4.0, 5.0}, {-1.0, 2.0}, {1.0, -3.0}}};
    const std::vector<Complex> u{2.0, 0.7, 0.7, -1.0};
    const auto before = ModuleRT::hubbard_commutator(left, right, u, 1, 0, 0);
    for (int d = 1; d < 4; ++d)
    {
        for (int m = 0; m < 2; ++m)
        {
            left[d][m] += 8.0 * d * left[0][m];
            right[d][m] += 8.0 * d * right[0][m];
        }
    }
    const auto after = ModuleRT::hubbard_commutator(left, right, u, 1, 0, 0);
    const std::vector<Complex> zero(4);
    const auto absent = ModuleRT::hubbard_commutator(left, right, zero, 1, 0, 0);
    for (int d = 0; d < 3; ++d)
    {
        EXPECT_NEAR(std::abs(after[d] - before[d]), 0.0, 1e-13);
        EXPECT_EQ(absent[d], Complex());
    }
}

TEST(HubbardCurrent, RejectsInvalidLayout)
{
    const Moments one{{{1.0}, {0.0}, {0.0}, {0.0}}};
    EXPECT_THROW(ModuleRT::hubbard_commutator(one, one, {1.0}, 2, 0, 0), std::invalid_argument);
    EXPECT_THROW(ModuleRT::hubbard_commutator(one, one, {1.0}, 1, 1, 0), std::invalid_argument);
    Moments bad = one;
    bad[2].clear();
    EXPECT_THROW(ModuleRT::hubbard_commutator(one, bad, {1.0}, 1, 0, 0), std::invalid_argument);
}
}
