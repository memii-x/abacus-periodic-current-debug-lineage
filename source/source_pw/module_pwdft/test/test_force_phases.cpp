#include "../force_phases.h"
#include <gtest/gtest.h>

TEST(ForcePhases, RoundoffScalesWithProductsAndRejectsInvalidInput)
{
    using Check = ModulePW::ForcePhases;
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(Check::valid_index(-7., 7));
    EXPECT_FALSE(Check::valid_index(7.1, 8));
    EXPECT_FALSE(Check::valid_index(-8., 7));
    EXPECT_FALSE(Check::valid_index(nan, 7));
    EXPECT_FALSE(Check::valid_index(inf, 7));
    EXPECT_FALSE(Check::matches_component(nan, 0., 0., 0.));
    EXPECT_FALSE(Check::matches_component(1., 0., 0., inf));
    EXPECT_FALSE(Check::matches_component(0., 0., 0., 1.e-30));
    for (double s : {1.e-20, 1., 1.e20})
    {
        EXPECT_TRUE(Check::matches_component(s, -s, 0., 2.e-16*s));
        EXPECT_TRUE(Check::matches_component(s, s, s, std::nextafter(3*s, 0.)));
        EXPECT_FALSE(Check::matches_component(s, -s, 0., 1.e-10*s));
        EXPECT_FALSE(Check::matches_component(s, s, s, -3*s));
    }
}

TEST(ForcePhases, ScanCostDependsOnLocalWork)
{
    using Check = ModulePW::ForcePhases;
    EXPECT_FALSE(Check::worthwhile(32, 32, true, 0, 12, 12, 200));
    EXPECT_FALSE(Check::worthwhile(3, 0, false, 50, 12, 12, 200));
    EXPECT_TRUE(Check::worthwhile(3, 0, false, 10000, 12, 12, 200));
    EXPECT_FALSE(Check::worthwhile(1, 0, false, 100, 24, 24, 24));
    EXPECT_TRUE(Check::worthwhile(1, 1, true, 100, 24, 24, 24));
}

TEST(ForcePhases, SignedImageAgreesWithDirectPhase)
{
    ModulePW::ForcePhases view;
    std::complex<double> table[3][5];
    const double angles[] = {0.5, -0.7, 0.24};
    for (int d = 0; d < 3; ++d)
    {
        for (int h = -2; h <= 2; ++h) { table[d][h+2] = std::polar(1., -h*angles[d]); }
        view.axes[d] = table[d];
        view.stride[d] = 5;
    }
    view.indices.push_back({0, 3, 4});
    const double angle = -2*angles[0] + angles[1] + 2*angles[2];
    double sine;
    double cosine;
    view.evaluate(0, 0, sine, cosine);
    EXPECT_NEAR(sine, std::sin(angle), 1.e-15);
    EXPECT_NEAR(cosine, std::cos(angle), 1.e-15);
}

TEST(ForcePhases, RejectsStaleOrInvalidHarmonics)
{
    using Check = ModulePW::ForcePhases;
    const double angle = 0.31;
    std::complex<double> row[5];
    for (int h = -2; h <= 2; ++h) { row[h+2] = std::polar(1., -h*angle); }
    EXPECT_TRUE(Check::matches_axis(row, 2, angle));
    EXPECT_FALSE(Check::matches_axis(row, 2, angle + 1.e-6));
    EXPECT_FALSE(Check::matches_axis(row, 2, std::numeric_limits<double>::infinity()));
    row[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(Check::matches_axis(row, 2, angle));
}
