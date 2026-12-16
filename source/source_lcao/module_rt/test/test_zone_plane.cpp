#include "source_lcao/module_rt/zone_math.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>

#if 1 // Run the same oracle with both integer interfaces
namespace
{
using namespace module_rt;

TEST(ZonePlane, TwoShiftedPlanesAndImageCollision)
{
    // Images -1 and 3 share a bin at nx=4, but not their field phase.
    const std::vector<int> records{12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,1,0, 3,1,1};
    const ZoneMap graph(2, records, 0);
    ZoneBlocks h;
    ZoneBlocks s;
    graph.unpack({.3,{.1,.04},{.1,-.01},-.2, .08,.12,.13,.04, .01,.04,.02,.09}, h);
    graph.unpack({1,0,0,1,0,0,0,0,0,0,0,0}, s);
    const ZoneGeometry geometry{graph,graph,graph,graph,graph};
    const ZonePhases field{{1,.2,0},{0,1,0},{0,0,1},2,{.13,-.02,0},{.17,.01,.07}};
    ZoneDimensions shape{2,1,0,.02,{},{}};
    ZoneBlocks input;
    for (int i = 0; i < 24; ++i)
    {
        shape.points.emplace_back(.03 + (i % 4) * .25, .17 + ((i / 4) % 3) / 3.0, i / 12 * .37);
        shape.weights.push_back(1.0 / 24);
        input.emplace_back(.6,0);
        input.emplace_back(0,.8);
    }
    ZoneMath base(shape, geometry, field);
    ZoneMath fast(shape, geometry, field, false, true);
    base.bind_interval(s,h,s,input,false);
    fast.bind_interval(s,h,s,input,false);
    ZoneTrial a;
    ZoneTrial b;
    for (double change : {.01,-.04})
    {
        h[0] += change;
        base.propose_interval(h,a);
        fast.propose_interval(h,b);
#ifdef __FFTW3
        EXPECT_EQ(b.plane_points,12);
#endif
        for (std::size_t i = 0; i < a.coefficients.size(); ++i)
        {
            EXPECT_LE(std::abs(a.coefficients[i] - b.coefficients[i]), 1.e-12);
        }
        for (std::size_t i = 0; i < a.energies.size(); ++i)
        {
            EXPECT_NEAR(a.energies[i], b.energies[i], 1.e-12);
        }
        for (std::size_t i = 0; i < a.pauli.size(); ++i)
        {
            EXPECT_NEAR(a.pauli[i], b.pauli[i], 1.e-12);
        }
    }
    shape.points[11].z += .001;
    EXPECT_FALSE(ZonePlane::create(2,graph,shape.points,1));
}

TEST(ZonePlane, JointTrialUsesTheArrivalMetricAcrossTileBoundaries)
{
    const std::vector<int> records{12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,0,0, 1,0,0};
    const ZoneMap graph(2, records, 0);
    ZoneBlocks h;
    ZoneBlocks s;
    graph.unpack({.3,.1,.1,-.2, .08,.12,.13,.04, .08,.13,.12,.04}, h);
    graph.unpack({1,0,0,1, 5.e-5,0,0,5.e-5, 5.e-5,0,0,5.e-5}, s);
    const ZoneGeometry geometry{graph,graph,graph,graph,graph};
    const ZonePhases field{{1,0,0},{0,1,0},{0,0,1},1,{.1,0,0},{.4,0,0}};
    ZoneDimensions shape{2,1,0,.05,{},{}};
    ZoneBlocks input;
    for (int k = 0; k < 40; ++k)
    {
        shape.points.emplace_back((k % 5) / 5., ((k / 5) % 4) / 4., k / 20 * .4);
        shape.weights.push_back(.025);
        input.emplace_back(.6,0);
        input.emplace_back(0,.8);
    }
    ZoneMath base(shape,geometry,field);
    ZoneMath fast(shape,geometry,field,true,true);
    base.bind_interval(s,h,s,input,false);
    fast.bind_interval(s,h,s,input,false);
    ZoneTrial a;
    ZoneTrial b;
    for (double change : {.07,-.11})
    {
        h[4] += change;
        base.propose_interval(h,a);
        fast.propose_interval(h,b);
        EXPECT_EQ(b.series_hits,40);
#ifdef __FFTW3
        EXPECT_EQ(b.plane_points,20);
#endif
        EXPECT_GT(b.max_defect_squared,1.e-10);
        for (int k = 0; k < 40; ++k)
        {
            const double angle = shape.points[k].x * ModuleBase::TWO_PI + field.arrival.x;
            const double scale = 1.0 + 1.e-4 * std::cos(angle);
            const auto* c = b.coefficients.data() + 2 * k;
            const double gram = scale * (std::norm(c[0]) + std::norm(c[1]));
            EXPECT_NEAR(gram,1.0,1.e-13);
            EXPECT_NEAR(a.energies[k],b.energies[k],1.e-13);
            for (int j = 0; j < 2; ++j)
            {
                EXPECT_LT(std::abs(c[j]-a.coefficients[2*k+j]),1.e-13);
            }
        }
        for (std::size_t j = 0; j < a.pauli.size(); ++j)
        {
            EXPECT_NEAR(a.pauli[j],b.pauli[j],1.e-13);
        }
    }
}

TEST(ZonePlane, OccupiedSeriesAndSpectralFallback)
{
    const ZoneBlocks s{1,0,0,1};
    const ZoneBlocks h(4);
    DenseInterval fixed;
    DenseKWorkspace work(2,2);
    const double dt = .1;
    double energy[2] = {};
    const int offsets[] = {1,3,5};
    for (int offset : offsets)
    {
        std::copy(s.begin(),s.end(),work.input.begin() + 4 * offset);
    }
    const ZoneBlocks identity = s;
    work.prepare_interval(identity.data(), false, fixed);
    for (double shift : {1.e-4, .03})
    {
        ZoneBlocks a{1., {0.,shift}, -.5 * shift, 1.};
        std::copy(h.begin(), h.end(), work.input.begin());
        work.propagate_interval(dt, energy, a.data(), fixed);
        const auto expected = work.result;
        MetricResult info;
        ZoneBlocks trial = h;
        const TrialHamiltonian values{trial.data(), h.data()};
        work.propagate_interval(dt, energy, a.data(), fixed, values, &info);
        EXPECT_EQ(info.used, shift < .01);
        for (int i = 0; i < 4; ++i)
        {
            EXPECT_NEAR(std::abs(expected[i]-work.result[i]),0.,1.e-13);
        }
        for (int i=0;i<2;++i)
        {
            for (int j=0;j<2;++j)
            {
                ZoneScalar gram = 0.0;
                for (int m=0;m<2;++m)
                {
                    gram += std::conj(work.result[m+2*i])*work.result[m+2*j];
                }
                const double goal = i==j ? 1.0 : 0.0;
                EXPECT_LE(std::abs(gram-goal),1.e-13);
            }
        }
    }
}
} // namespace
#endif
