#include "source_estate/module_charge/radial_table.h"
#include "source_estate/module_charge/chg_tools.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
using namespace module_charge::radial;

struct Sample
{
    double r[5] = {0., .25, .5, .75, 1.};
    double rab[5] = {.25, .25, .25, .25, .25};
    double density[5] = {2., 1., .5, .25, .125};
    double gg[3] = {0., 1., 3.};
    Input input() const { return {0, 5, r, rab, density, true, 3, gg, .5, 2.}; }
};

TEST(RadialTable, KeysUseAllNumericalInputsIncludingInPlaceChanges)
{
    Sample a;
    Table cache;
    auto in = a.input();
    double values[] = {3., 7., 9.};
    cache.save(in, values);
    values[0] = -10.;
    ASSERT_NE(cache.find(in), nullptr);
    EXPECT_EQ((*cache.find(in))[0], 3.);
    Sample b;
    auto alt = b.input();
    EXPECT_NE(cache.find(alt), nullptr); // new addresses, identical bits
    a.gg[0] = -0.0;
    EXPECT_EQ(cache.find(in), nullptr);
    a.gg[0] = 0.;
    std::swap(a.gg[1], a.gg[2]);
    EXPECT_EQ(cache.find(in), nullptr);
    std::swap(a.gg[1], a.gg[2]);
    a.r[4] = .9;
    EXPECT_EQ(cache.find(in), nullptr);
    a.r[4] = 1.;
    a.rab[0] = .5;
    EXPECT_EQ(cache.find(in), nullptr);
    a.rab[0] = .25;
    a.density[4] = .5;
    EXPECT_EQ(cache.find(in), nullptr);
    a.density[4] = .125;
    EXPECT_NE(cache.find(in), nullptr);
    alt.omega = 2.001;
    EXPECT_EQ(cache.find(alt), nullptr);
    alt = b.input();
    alt.scale = .25;
    EXPECT_EQ(cache.find(alt), nullptr);
    alt = b.input();
    alt.mesh = 4;
    EXPECT_EQ(cache.find(alt), nullptr);
    alt = b.input();
    alt.shells = 2;
    EXPECT_EQ(cache.find(alt), nullptr);
    alt = b.input();
    alt.numeric = false;
    EXPECT_EQ(cache.find(alt), nullptr);
    alt = b.input();
    alt.species = 1;
    EXPECT_EQ(cache.find(alt), nullptr);
    cache.save(alt, values);
    EXPECT_EQ((*cache.find(in))[0], 3.);
    EXPECT_EQ((*cache.find(alt))[0], -10.);
    alt.scale = .75;
    cache.save(alt, values);
    EXPECT_EQ(cache.find(in), nullptr);
}

TEST(RadialTable, CoreUsesOriginalIntegralAndInvalidatesChangedShell)
{
    Sample a;
    auto in = a.input();
    tables<Path::Core>() = Table{};
    const module_charge::NlcCtx ctx{true, in.omega, in.scale, in.mesh, in.r, in.rab, in.density, in.gg, in.shells};
    std::vector<double> result(3);
    int calls = 0;
    const auto calculate = [&]() {
        ++calls;
        module_charge::non_linear_core_correction(ctx, result.data());
    };
    evaluate<Path::Core>(true, in, result, calculate);
    const auto reference = result;
    EXPECT_GT(reference[0], 0.);
    result.assign(3, -1.);
    evaluate<Path::Core>(true, in, result, calculate);
    EXPECT_EQ(calls, 1);
    EXPECT_EQ(reference, result);
    a.gg[0] = .125; // on a rank with no zero shell
    evaluate<Path::Core>(true, in, result, calculate);
    EXPECT_EQ(calls, 2);
    EXPECT_NE(result[0], reference[0]);
    const auto updated = result;
    evaluate<Path::Core>(false, in, result, calculate);
    EXPECT_EQ(calls, 3);
    EXPECT_EQ(result, updated);
}

TEST(RadialTable, IndependentForceAndChargeConventions)
{
    Sample a;
    const auto in = a.input();
    tables<Path::Atomic>() = Table{};
    tables<Path::ForceCC>() = Table{};
    tables<Path::ForceSCC>() = Table{};
    std::vector<double> atomic;
    std::vector<double> scc;
    double raw[3] = {};
    double* cc = raw;
    int calls = 0;
    for (int i = 0; i < 2; ++i)
    {
        atomic.clear();
        scc.clear();
        raw[0] = 0.;
        evaluate<Path::Atomic>(true, in, atomic, [&]() { ++calls; atomic = {9., 8., 7.}; });
        evaluate<Path::ForceCC>(true, in, cc, [&]() { ++calls; cc[0] = 1.; });
        evaluate<Path::ForceSCC>(true, in, scc, [&]() { ++calls; scc = {0., 2., 3.}; });
        EXPECT_EQ(atomic, (std::vector<double>{9., 8., 7.}));
        EXPECT_EQ(cc[0], 1.);
        EXPECT_EQ(scc, (std::vector<double>{0., 2., 3.}));
    }
    EXPECT_EQ(calls, 3);
}
} // namespace
