#include "source_lcao/module_rt/zone_overlap.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>
#include <stdexcept>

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
    CurrentTimes ordinary;
    const auto scalar_terms = scalar_overlap(frame, electric, starts, ordinary);
    EXPECT_EQ(ordinary.spin, 1);
    ASSERT_EQ(scalar_terms.size(), force.size());
    for (std::size_t i = 0; i < force.size(); ++i)
    {
        EXPECT_NEAR(scalar_terms[i], force[i], 1.e-13);
    }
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

TEST(ZoneOverlap, ScalarOddBasisWeightedTailAndPhysicalEndpoint)
{
    CurrentFrame frame;
    frame.n = 3;
    frame.bands = 3;
    frame.lat0 = 2;
    frame.lattice = {{ZoneVector(1, .5, 0), ZoneVector(0, 1, 0), ZoneVector(0, 0, 1)}};
    frame.field = {.14, -.02, 0};
    const ZoneVector electric(.04, .12, 0);
    const std::vector<int> starts{0, 1, 3};
    for (int t = 0; t < 5; ++t)
    {
        const int shift = t == 0 ? 1 : -1;
        auto& bank = frame.banks[t];
        bank.pairs.push_back({0, 0, 3, 3, 0, {{shift, 0, 0}}});
        bank.values.resize(9);
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                if (t == 1)
                {
                    bank.values[3 * i + j] = i == j ? 1.25 + .17 * i : 0.;
                }
                else
                {
                    bank.values[3 * i + j] = .07 * (t + 1) + .02 * i - .05 * j;
                }
            }
        }
    }

    // No k owned locally, even though this spin has three occupied slots globally.
    CurrentTimes timing;
    EXPECT_TRUE(scalar_overlap(frame, electric, starts, timing).empty());
    std::vector<ZoneScalar> h;
    std::vector<ZoneScalar> s;
    std::vector<double> expected(17 * 6);
    for (int k = 0; k < 17; ++k)
    {
        frame.points.emplace_back(.013 * k, 0., 0.);
        const auto phase = std::polar(1., .013 * k * ModuleBase::TWO_PI + .26);
        for (int j = 0; j < 3; ++j)
        {
            for (int i = 0; i < 3; ++i)
            {
                h.push_back(phase * frame.banks[0].values[3 * i + j]);
                s.push_back(std::conj(phase) * frame.banks[1].values[3 * i + j]);
            }
        }
        for (int b = 0; b < 3; ++b)
        {
            const double weight = b == 0 ? .45 : (b == 1 ? 0. : .031 * (k % 3));
            frame.weights.push_back(weight);
            for (int i = 0; i < 3; ++i)
            {
                frame.coefficients.emplace_back(.16 * (b + 1) - .03 * i, .02 * (k + i + b));
            }
            const auto* c = frame.coefficients.data() + 9 * k + 3 * b;
            for (int j = 0; j < 3; ++j)
            {
                ZoneScalar hc = 0.;
                for (int u = 0; u < 3; ++u)
                {
                    hc += h[9 * k + 3 * u + j] * c[u];
                }
                const auto z_conj = std::conj(hc) / s[9 * k + 4 * j];
                for (int i = 0; i < 3; ++i)
                {
                    const int atom = i == 0 ? 0 : 1;
                    for (int d = 0; d < 3; ++d)
                    {
                        const auto g = std::conj(phase) * frame.banks[2 + d].values[3 * j + i];
                        // R = -a1, so E_Ry . R = -0.2 for each derivative.
                        const auto term = weight * c[i] * (2. * z_conj + .20 * std::conj(c[j])) * g;
                        expected[6 * k + 3 * atom + d] += term.real();
                    }
                }
            }
        }
    }
    const auto actual = scalar_overlap(frame, electric, starts, timing);
    EXPECT_EQ(timing.spin, 1);
    ASSERT_EQ(actual.size(), expected.size());
    const auto original = s;
    frame.banks[0] = CurrentBank{};
    frame.banks[1] = CurrentBank{};
    const auto physical = scalar_overlap_folded(frame, electric, starts, timing, h, s);
    EXPECT_EQ(s, original);
    ASSERT_EQ(physical.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        EXPECT_NEAR(actual[i], expected[i], 2.e-13);
        EXPECT_NEAR(physical[i], expected[i], 2.e-13);
    }
    s.back() = 0.;
    EXPECT_THROW(scalar_overlap_folded(frame, electric, starts, timing, h, s), std::runtime_error);
    s.pop_back();
    EXPECT_THROW(scalar_overlap_folded(frame, electric, starts, timing, h, s), std::invalid_argument);
}

TEST(ZoneOverlap, ComplexMetricScalarSpinAndTail) { check_force(true); }
TEST(ZoneOverlap, FullSpinGradientAndTwoAtoms) { check_force(false); }
} // namespace
#endif
