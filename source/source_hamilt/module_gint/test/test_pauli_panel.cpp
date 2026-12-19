#include "source_hamilt/module_gint/pauli_panel.h"
#include "source_hamilt/module_gint/periodic_trial.h"
#include <gtest/gtest.h>
#include "source_base/ylm.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace
{
using ModuleGint::PauliPanel;
using ModuleGint::PanelTile;

TEST(PauliPanel, SpdContractionMatchesIndividualSolidHarmonicGradients)
{
    // Include an exact origin, the radial clamp, a point on either side,
    // a generic direction and an axis. Use smooth radial data f_l ~ r^l.
    const double points[][3] = {{0., 0., 0.}, {3.e-10, -4.e-10, 0.}, {0., 1.e-9, 0.},
                                 {0., 0., 2.e-9}, {1.2, -0.73, 2.15}, {0., 0., -6.}};
    for (const auto& point : points)
    {
        const double x = point[0];
        const double y = point[1];
        const double z = point[2];
        const double r = std::max(1.e-9, std::sqrt(x * x + y * y + z * z));
        double value[9];
        double gradient[27];
        ModuleBase::Ylm::grad_rl_sph_harm(2, x, y, z, value, gradient);
        double f[5];
        double df[5];
        for (int shell = 0; shell < 5; ++shell)
        {
            const int l = shell / 2;
            const double power = std::pow(r, l);
            f[shell] = power * (shell + 1.0 + r);
            df[shell] = l * f[shell] / r + power;
        }
        for (double weight : {0.0, -0.73})
        {
            double phi[13];
            ModuleGint::SpdGradient compact;
            compact.prepare(x, y, z, r, f, df, weight, phi);
            int orbital = 0;
            for (int shell = 0; shell < 5; ++shell)
            {
                const int l = shell / 2;
                const double power = std::pow(r, l);
                const double scale = f[shell] / power;
                const double slope = (df[shell] - f[shell] * l / r) / power;
                for (int m = 0; m < 2 * l + 1; ++m, ++orbital)
                {
                    const int lm = l * l + m;
                    double unit[13] = {};
                    unit[orbital] = 1.0;
                    double result[3] = {};
                    compact.add(unit, result[0], result[1], result[2]);
                    EXPECT_NEAR(weight * scale * value[lm], phi[orbital], 1.e-12);
                    for (int d = 0; d < 3; ++d)
                    {
                        const double expected = slope * value[lm] / r * point[d] + scale * gradient[3 * lm + d];
                        EXPECT_NEAR(expected, result[d], 1.e-12);
                    }
                }
            }
        }
    }
}

PanelTile tile()
{
    PanelTile t;
    t.rows = 3;
    t.cols = 3;
    t.index = {2, 0, 1};
    t.atoms = {{0, 2}, {2, 1}};
    t.density = {{0, 0, 0, 3, 0}, {0, 1, 1, 1, 4}, {1, 1, 0, 3, 6}};
    t.potential = {{0, 1, 1, 1, 4}};
    const double phi[] = {2, 5, 0, 3, 7, 11, 0, 0, 13};
    PauliPanel::pack(t, phi);
    return t;
}

TEST(PauliPanel, NativeTrialFollowsRepairedSlabsAndHonorsOverrides)
{
    using ModuleGint::PeriodicTrial;
    EXPECT_FALSE(PeriodicTrial::use_native_slab(nullptr, 0));
    EXPECT_TRUE(PeriodicTrial::use_native_slab(nullptr, 6));
    EXPECT_TRUE(PeriodicTrial::use_native_slab(nullptr, 7));
    EXPECT_TRUE(PeriodicTrial::use_native_slab("split", 0));
    EXPECT_FALSE(PeriodicTrial::use_native_slab("off", 6));
    EXPECT_FALSE(PeriodicTrial::use_native_slab("boxes", 7));
    PeriodicTrial trial;
    EXPECT_FALSE(trial.init(100, 100, 0));
    for (int depth : {1, 2, 4})
    {
        ASSERT_TRUE(trial.init(100, 100, depth));
        const int count = 100 * 100 * depth;
        double* values = trial.increment();
        values[count - 1] = 3.0;
        std::vector<double> rho(count);
        trial.add_density(rho.data(), false);
        EXPECT_DOUBLE_EQ(3.0, rho.back());
    }
}

TEST(PauliPanel, NativeSpinLayoutAndSpatialTriangle)
{
    const PanelTile t = tile();
    double dm[28] = {};
    for (int s = 0; s < 4; ++s)
    {
        const double w = s + 1;
        const int q = 4 * (s / 2) + s % 2;
        dm[q] = 2 * w;
        dm[q + 2] = -9000;
        dm[q + 8] = 5 * w;
        dm[q + 10] = -3 * w;
        dm[16 + s] = -4 * w;
        dm[20 + s] = 6 * w;
        dm[24 + s] = 8 * w;
    }
    ModuleGint::panel_diagonal(dm, 2);
    ModuleGint::panel_diagonal(dm + 24, 1);
    for (bool jit : {false, true})
    {
        double result[4][3] = {};
        double* out[] = {result[0], result[1], result[2], result[3]};
        PauliPanel panel;
        panel.density(t, dm, out, jit);
        for (int s = 0; s < 4; ++s)
        {
            const double w = s + 1;
            EXPECT_DOUBLE_EQ(out[s][2], (2 * 4 + 10 * 10 - 3 * 25) * w);
            EXPECT_DOUBLE_EQ(out[s][0], (2 * 9 + 10 * 21 - 3 * 49 + 2 * 11 * (-4 * 3 + 6 * 7) + 8 * 121) * w);
            EXPECT_DOUBLE_EQ(out[s][1], 8 * 169 * w);
        }
    }
}

TEST(PauliPanel, OppositeSameAtomImagesTransposeOnlySpatialIndices)
{
    std::vector<std::vector<double>> partial(2, std::vector<double>(48));
    std::array<std::array<double,12>,4> out{};
    double* target[] = {out[0].data(), out[1].data(), out[2].data(), out[3].data()};
    for (int s = 0; s < 4; ++s)
    {
        partial[0][2 * s + 1] = 3 + s;
        partial[1][16 + 8 + 2 * s] = -2 - 2 * s;
        partial[1][32 + 2 * s + 1] = 5 + s;
    }
    ModuleGint::panel_merge(partial, target, 2, 2, 0, 4, 12);
    ModuleGint::panel_merge(partial, target, 2, 2, 4, 0, 12);
    ModuleGint::panel_merge(partial, target, 2, 2, 8, 12, 12);
    for (int s = 0; s < 4; ++s)
    {
        EXPECT_DOUBLE_EQ(out[s][1], 1 - s);
        EXPECT_DOUBLE_EQ(out[s][6], 1 - s);
        EXPECT_DOUBLE_EQ(out[s][2], 0);
        EXPECT_DOUBLE_EQ(out[s][9], 5 + s);
        EXPECT_DOUBLE_EQ(out[s][10], 0);
    }
}

TEST(PauliPanel, WeightedPotentialUsesLocalMeshAndAccumulates)
{
    const PanelTile t = tile();
    const double a[] = {1, 5, 2};
    const double b[] = {-2, 0, 4};
    const double c[] = {3, 9, .5};
    const double d[] = {4, -5, 0};
    const double* v[] = {a, b, c, d};
    for (bool jit : {false, true})
    {
        std::vector<double> destination(28, 1.0);
        PauliPanel panel;
        panel.potential(t, v, .5, destination.data(), jit);
        for (int s = 0; s < 4; ++s)
        {
            EXPECT_DOUBLE_EQ(destination[16 + s], 1 + 3 * 11 * .5 * v[s][0]);
            EXPECT_DOUBLE_EQ(destination[20 + s], 1 + 7 * 11 * .5 * v[s][0]);
        }
        EXPECT_DOUBLE_EQ(destination[15], 1);
        EXPECT_DOUBLE_EQ(destination[24], 1);
    }
}
}
