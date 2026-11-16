#include "source_basis/module_nao/two_center_bundle.h"
#include "source_base/ylm.h"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
void build_orbitals(TwoCenterBundle& bundle)
{
    ModuleBase::Ylm::set_coefficients();
    bundle.orb_.reset(new RadialCollection);
    bundle.orb_->build(0, 2, 3.0, 0.0, 0.01);
}
}

TEST(TwoCenterFftGrid, DefaultPreservesHistoricalMeshAndExplicitDefault)
{
    TwoCenterBundle original;
    TwoCenterBundle explicit_default;
    build_orbitals(original);
    build_orbitals(explicit_default);
    const int expected = static_cast<int>(original.orb_->rcut_max()/0.01) + 1;
    original.tabulate();
    explicit_default.tabulate(0.02);
    EXPECT_EQ((*original.orb_)(0,0,0).nr(), expected);
    EXPECT_EQ((*explicit_default.orb_)(0,0,0).nr(), expected);
    for (const double distance : {0.0, 0.37, 1.01, 2.21, 4.73})
    {
        const ModuleBase::Vector3<double> displacement(distance,0.1,0.2);
        double first = 0.0;
        double second = 0.0;
        double first_gradient[3];
        double second_gradient[3];
        original.overlap_orb->calculate(0,0,0,0,0,0,1,0,displacement,&first,first_gradient);
        explicit_default.overlap_orb->calculate(0,0,0,0,0,0,1,0,displacement,&second,second_gradient);
        EXPECT_DOUBLE_EQ(first, second);
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_DOUBLE_EQ(first_gradient[axis], second_gradient[axis]);
        }
        original.kinetic_orb->calculate(0,0,0,0,0,0,1,0,displacement,&first,nullptr);
        explicit_default.kinetic_orb->calculate(0,0,0,0,0,0,1,0,displacement,&second,nullptr);
        EXPECT_DOUBLE_EQ(first, second);
    }
}

TEST(TwoCenterFftGrid, RefinementResamplesEachPresentCollection)
{
    TwoCenterBundle bundle;
    build_orbitals(bundle);
    bundle.beta_.reset(new RadialCollection(*bundle.orb_));
    bundle.alpha_.reset(new RadialCollection(*bundle.orb_));
    bundle.orb_onsite_.reset(new RadialCollection(*bundle.orb_));
    const double cutoff = 2.0*bundle.orb_->rcut_max();
    const int expected = static_cast<int>(cutoff/0.01) + 1;
    bundle.tabulate(0.01);
    const RadialCollection* collections[] = {bundle.orb_.get(),bundle.beta_.get(),bundle.alpha_.get(),bundle.orb_onsite_.get()};
    for (const auto* collection : collections)
    {
        for (auto radial = collection->cbegin(); radial != collection->cend(); ++radial)
        {
            EXPECT_EQ((*radial)->nr(), expected);
            EXPECT_DOUBLE_EQ((*radial)->rgrid(expected-1), cutoff);
        }
    }
    const TwoCenterIntegrator* integrators[] = {bundle.kinetic_orb.get(),bundle.overlap_orb.get(),
        bundle.overlap_orb_beta.get(),bundle.overlap_orb_alpha.get(),bundle.overlap_orb_onsite.get()};
    const ModuleBase::Vector3<double> displacement(0.37,0.19,0.23);
    for (const auto* integrator : integrators)
    {
        ASSERT_NE(integrator,nullptr);
        double value = 0.0;
        integrator->calculate(0,0,0,0,0,0,0,0,displacement,&value,nullptr);
        EXPECT_TRUE(std::isfinite(value));
    }
}

TEST(TwoCenterFftGrid, RejectsInvalidSpacingBeforeRetabulating)
{
    TwoCenterBundle bundle;
    EXPECT_THROW(bundle.tabulate(0.02), std::invalid_argument);
    build_orbitals(bundle);
    const int initial_points = (*bundle.orb_)(0,0,0).nr();
    const double invalid[] = {0.0, -0.01, 1e-300, 1e100,
        std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()};
    for (const double value : invalid)
    {
        EXPECT_THROW(bundle.tabulate(value), std::invalid_argument);
        EXPECT_EQ((*bundle.orb_)(0,0,0).nr(), initial_points);
    }
}
