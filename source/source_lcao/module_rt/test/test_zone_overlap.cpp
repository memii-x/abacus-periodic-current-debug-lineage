#include "source_lcao/module_rt/zone_overlap.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>

#if 1 // Run the same oracle with both integer interfaces
namespace
{
using namespace module_rt;

void check_force(bool scalar)
{
    CurrentFrame frame;
    frame.n = 6;
    frame.bands = 4;
    frame.lat0 = 2;
    frame.field = {0.2, 0.1, 0};
    frame.lattice = {{ZoneVector(1, 0.5, 0), ZoneVector(0, 1, 0), ZoneVector(0, 0, 1)}};
    const ZoneVector electric(0.15, 0.2, 0.0);
    const ZonePair center{0, 0, 6, 6, 0, {{0, 0, 0}}};
    const ZonePair shifted{0, 0, 6, 6, 0, {{-1, 0, 0}}};
    for (int j = 0; j < 5; ++j)
    {
        auto& bank = frame.banks[j];
        const auto& pair = j < 2 ? center : shifted;
        bank.pairs.push_back(pair);
        bank.values.resize(36);
    }
    for (int i = 0; i < 6; ++i)
    {
        const double real = 1.0 + 0.1 * (i / 2);
        frame.banks[1].values[7 * i] = ZoneScalar(real, 0.07);
        for (int j = 0; j < 6; ++j)
        {
            frame.banks[0].values[i * 6 + j] = ZoneScalar(.04 * (i - j), .17 * (i + 1));
            if (i % 2 == j % 2 || !scalar)
            {
                for (int d = 0; d < 3; ++d)
                {
                    frame.banks[d + 2].values[i * 6 + j] = .1 * (d + 1) + .03 * (i / 2) - .07 * (j / 2);
                }
            }
        }
    }
    // Split gradients by atom row. Each rectangular pair has both images.
    const auto oracle = frame.banks;
    for (int d = 2; d < 5; ++d)
    {
        auto& bank = frame.banks[d];
        bank.pairs = {{0, 0, 2, 6, 0, {{-1, 0, 0}, {1, 0, 0}}},
                      {2, 0, 4, 6, 24, {{-1, 0, 0}, {1, 0, 0}}}};
        bank.values.clear();
        for (const auto& block : bank.pairs)
        {
            for (double scale : {1.0, -0.37})
            {
                for (int i = 0; i < block.rows * block.cols; ++i)
                {
                    bank.values.push_back(scale * oracle[d].values[6 * block.row + i]);
                }
            }
        }
    }
    for (int k = 0; k < 13; ++k)
    {
        frame.points.emplace_back(.031 * k, 0, 0);
        for (int b = 0; b < 4; ++b)
        {
            frame.weights.push_back(.02 * (4 - b));
            for (int i = 0; i < 6; ++i)
            {
                frame.coefficients.emplace_back(.09 * (i - b), .02 * (i + k + b));
            }
        }
    }
    const std::vector<int> starts{0, 2, 6};
    CurrentTimes times;
    const auto force = local_overlap(frame, electric, starts, times);
    const int expected_spin = scalar ? 2 : 1;
    EXPECT_EQ(times.spin, expected_spin);
    ASSERT_EQ(force.size(), 78u);
    // Direct uncompressed diagonal of D^T (2 H^H S^-1 G - partial_dot).
    for (int k = 0; k < 13; ++k)
    {
        const auto* c = frame.coefficients.data() + 24 * k;
        const auto phase = std::polar(1.0, -ModuleBase::TWO_PI * .031 * k - .5);
        for (int d = 0; d < 3; ++d)
        {
            double result[2] = {};
            for (int i = 0; i < 6; ++i)
            {
                for (int j = 0; j < 6; ++j)
                {
                    const auto value = oracle[d + 2].values[6 * j + i];
                    const auto g = (phase - .37 * std::conj(phase)) * value;
                    const auto p = -.5 * (phase + .37 * std::conj(phase)) * value;
                    for (int b = 0; b < 4; ++b)
                    {
                        const auto wc = c[i + 6 * b] * frame.weights[4 * k + b];
                        ZoneScalar row = 0;
                        for (int m = 0; m < 6; ++m)
                        {
                            row += std::conj(c[m + 6 * b] * frame.banks[0].values[6 * j + m]);
                        }
                        const auto z = 2.0 * row / frame.banks[1].values[7 * j];
                        result[i < 2 ? 0 : 1] += std::real(wc * (z * g - p * std::conj(c[j + 6 * b])));
                    }
                }
            }
            EXPECT_NEAR(force[6 * k + d], result[0], 1.e-13);
            EXPECT_NEAR(force[6 * k + 3 + d], result[1], 1.e-13);
        }
    }
}

TEST(ZoneOverlap, ComplexMetricScalarSpinAndTail) { check_force(true); }
TEST(ZoneOverlap, FullSpinGradientAndTwoAtoms) { check_force(false); }
} // namespace
#endif
