#include "source_cell/module_symmetry/static_magnetic_plan.h"
#include <gtest/gtest.h>
#include <cmath>
#include <algorithm>
#include <numeric>

namespace
{
using V = ModuleBase::Vector3<double>;
using M = ModuleBase::Matrix3;
using namespace ModuleSymmetry;

StaticMagneticGeometry geometry()
{
    StaticMagneticGeometry g;
    g.positions = {V(0,0,0)};
    g.moments = {V(0,0,0)};
    g.species = {0};
    g.mobility = {{{1,1,1}}};
    g.fft = {{6,6,6}};
    return g;
}

StaticMagneticOperation operation(const int id, const M& rotation, const bool anti)
{
    StaticMagneticOperation op;
    op.id = id;
    op.direct = rotation;
    op.antiunitary = anti;
    return op;
}

std::vector<V> grid()
{
    std::vector<V> k;
    for (int z = 0; z < 3; ++z)
    {
        for (int y = 0; y < 3; ++y)
        {
            for (int x = 0; x < 3; ++x) { k.emplace_back(x/3.0,y/3.0,z/3.0); }
        }
    }
    return k;
}

std::vector<std::vector<int>> strings()
{
    std::vector<std::vector<int>> s;
    for (int xy = 0; xy < 9; ++xy) { s.push_back({xy,xy+9,xy+18}); }
    return s;
}

TEST(StaticMagneticPlan, GreyGroupWeightsAndReverseStrings)
{
    const auto identity = operation(7,M(),false);
    const auto theta = operation(91,M(),true);
    const auto plan = make_static_magnetic_plan(geometry(),{identity,theta},V(0,0,0.01),grid(),strings(),1e-9);
    ASSERT_EQ(plan.maps.size(),2u);
    EXPECT_EQ(plan.maps[0].operation.id,7);
    EXPECT_EQ(plan.point_representatives.size(),14u);
    EXPECT_EQ(plan.string_representatives.size(),5u);
    EXPECT_EQ(std::accumulate(plan.point_multiplicity.begin(),plan.point_multiplicity.end(),0),27);
    bool reversed = false;
    for (const auto& image : plan.strings)
    {
        if (plan.maps[image.operation].operation.antiunitary) { EXPECT_EQ(image.orientation,-1); reversed = true; }
    }
    EXPECT_TRUE(reversed);
    const auto twofold = operation(33,M(-1,0,0,0,-1,0,0,0,1),false);
    const auto anti_twofold = operation(105,twofold.direct,true);
    const auto four = make_static_magnetic_plan(geometry(),{identity,twofold,theta,anti_twofold},V(0,0,0.01),grid(),strings(),1e-9);
    EXPECT_EQ(four.point_representatives.size(),10u);
    EXPECT_EQ(four.string_representatives.size(),5u);
}

TEST(StaticMagneticPlan, AntiferromagneticTranslationAndForceTimeParity)
{
    auto g = geometry();
    g.positions.push_back(V(0.5,0,0));
    g.moments = {V(0,0,3),V(0,0,-3)};
    g.species.push_back(0);
    g.mobility.push_back({{1,1,1}});
    auto anti = operation(101,M(),true);
    anti.translation = V(0.5,0,0);
    const auto identity = operation(0,M(),false);
    const auto plan = make_static_magnetic_plan(g,{identity,anti},V(0.01,0,0),grid(),strings(),1e-9);
    ASSERT_EQ(plan.maps.size(),2u);
    EXPECT_EQ(plan.maps[1].atoms[0],1);
    EXPECT_EQ(plan.maps[1].atom_returns[1].x,1);
    const auto forces = static_magnetic_force_average(plan,{V(1,2,3),V(3,4,5)});
    EXPECT_DOUBLE_EQ(forces[0].z,4.0);
    EXPECT_DOUBLE_EQ(forces[1].z,4.0);
    g.moments[1].x = 0.1;
    EXPECT_EQ(make_static_magnetic_plan(g,{identity,anti},V(0.01,0,0),grid(),strings(),1e-9).maps.size(),1u);
    g.moments[1].x = 0.0;
    g.fft[0] = 5;
    EXPECT_EQ(make_static_magnetic_plan(g,{identity,anti},V(0.01,0,0),grid(),strings(),1e-9).maps.size(),1u);
    g.fft[0] = 6;
    g.mobility[1] = {{0,0,0}};
    EXPECT_EQ(make_static_magnetic_plan(g,{identity,anti},V(0.01,0,0),grid(),strings(),1e-9).maps.size(),1u);
}

TEST(StaticMagneticPlan, FourfoldForwardRouteAndClosure)
{
    const M r(0,1,0,-1,0,0,0,0,1);
    const std::vector<StaticMagneticOperation> ops = {
        operation(0,M(),false),operation(2,r,false),operation(4,r*r,false),operation(6,r*r*r,false)};
    const auto plan = make_static_magnetic_plan(geometry(),ops,V(0,0,1),grid(),strings(),1e-9);
    EXPECT_EQ(plan.maps[1].points[1],3);
    EXPECT_NE(plan.maps[1].points[1],plan.maps[3].points[1]);
    EXPECT_THROW(make_static_magnetic_plan(geometry(),{ops[0],ops[1]},V(0,0,1),grid(),strings(),1e-9),std::invalid_argument);
    EXPECT_EQ(make_static_magnetic_plan(geometry(),ops,V(1,0,0),grid(),strings(),1e-9).maps.size(),1u);
}

TEST(StaticMagneticPlan, NonorthogonalCellReciprocalRoute)
{
    auto g = geometry();
    g.lattice = M(1,0,0,-0.5,std::sqrt(3.0)/2.0,0,0,0,1);
    const M r(0,1,0,-1,-1,0,0,0,1);
    const auto plan = make_static_magnetic_plan(g,{operation(0,M(),false),operation(1,r,false),operation(2,r*r,false)},V(0,0,1),grid(),strings(),1e-9);
    ASSERT_EQ(plan.maps.size(),3u);
    EXPECT_EQ(plan.maps[1].points[1],5);
}

TEST(StaticMagneticPlan, RejectsIncompleteLoopsAndDuplicateOperations)
{
    auto broken = strings();
    broken[0].pop_back();
    const auto identity = operation(0,M(),false);
    EXPECT_THROW(make_static_magnetic_plan(geometry(),{identity},V(0,0,1),grid(),broken,1e-9),std::invalid_argument);
    EXPECT_THROW(make_static_magnetic_plan(geometry(),{identity,operation(9,M(),false)},V(0,0,1),grid(),strings(),1e-9),std::invalid_argument);
    M bad;
    bad.Zero();
    const auto filtered = make_static_magnetic_plan(geometry(),{identity,operation(9,bad,false)},V(0,0,1),grid(),strings(),1e-9);
    EXPECT_EQ(filtered.maps.size(),1u);
}
TEST(StaticMagneticPlan, ActualPauliDensityRejectsBrokenTimeReversal)
{
    const auto identity = operation(0, M(), false);
    const auto theta = operation(1, M(), true);
    const auto g = geometry();
    const auto plan = make_static_magnetic_plan(g, {identity, theta}, V(0, 0, 0.01), grid(), strings(), 1e-9);
    std::array<std::vector<double>, 4> density;
    for (auto& component : density) { component.assign(216, 0.0); }
    std::fill(density[0].begin(), density[0].end(), 1.0);
    EXPECT_DOUBLE_EQ(static_magnetic_density_error(plan, g.fft, density), 0.0);
    density[2][17] = 0.03;
    EXPECT_NEAR(static_magnetic_density_error(plan, g.fft, density), 0.06, 1e-14);
    EXPECT_DOUBLE_EQ(density[2][17], 0.03);
}

TEST(StaticMagneticPlan, DiscreteMaskCannotKeepAnUnclosedSetOfGenerators)
{
    const M quarter(0, 1, 0, -1, 0, 0, 0, 0, 1);
    const M half = quarter * quarter;
    const M three = half * quarter;
    const auto plan = make_static_magnetic_plan(geometry(),
        {operation(0, M(), false), operation(1, quarter, false), operation(2, half, false), operation(3, three, false)},
        V(0, 0, 0.01), grid(), strings(), 1e-9);
    EXPECT_EQ(static_magnetic_closed_subset(plan, {true, true, false, true}, 1e-9), std::vector<int>({0}));
    EXPECT_EQ(static_magnetic_closed_subset(plan, {true, false, true, true}, 1e-9), std::vector<int>({0, 2}));
    EXPECT_EQ(static_magnetic_closed_subset(plan, {true, true, true, true}, 1e-9), std::vector<int>({0, 1, 2, 3}));
    EXPECT_THROW(static_magnetic_closed_subset(plan, {false, true, true, true}, 1e-9), std::domain_error);
}

}
