#include "source_cell/klist.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <cstdint>

namespace
{
void make_mesh(K_Vectors& kv, const double offset)
{
    kv.is_mp = true;
    kv.kd_done = true;
    kv.nmp[0] = 4;
    kv.nmp[1] = 1;
    kv.nmp[2] = 1;
    kv.set_nks(4);
    kv.set_nkstot(4);
    kv.set_nkstot_nospin(4);
    kv.wk.assign(4, 0.25);
    for (int i = 0; i < 4; ++i)
    {
        kv.kvec_d.push_back({offset + 0.25 * i, 0.0, 0.0});
    }
}

void make_operations(ModuleSymmetry::Symmetry& symm)
{
    symm.epsilon = 1e-8;
    symm.nrotk = 3;
    symm.kgmatrix[0] = ModuleBase::Matrix3();
    symm.kgmatrix[1] = ModuleBase::Matrix3(-1,0,0,0,-1,0,0,0,-1);
    symm.kgmatrix[2] = ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1);
}

void make_gamma_mesh(K_Vectors& kv, const int dimension)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        kv.nmp[axis] = dimension;
    }
    const double offset[3] = {0.0, 0.0, 0.0};
    kv.Monkhorst_Pack(kv.nmp, offset, 0);
    kv.is_mp = true;
    kv.set_nks(kv.get_nkstot());
    kv.set_nkstot_nospin(kv.get_nkstot());
}

void check_gamma_mirror_route(const int dimension, const int expected_representatives,
                              const bool permute_points)
{
    SCOPED_TRACE(::testing::Message() << "Gamma " << dimension << "^3, permuted=" << permute_points);
    K_Vectors kv;
    make_gamma_mesh(kv, dimension);
    const int full_count = dimension * dimension * dimension;
    if (permute_points)
    {
        const auto generated = kv.kvec_d;
        // Five is coprime to both tested mesh sizes; the first point also moves.
        for (int index = 0; index < full_count; ++index)
        {
            kv.kvec_d[index] = generated[(5 * index + 7) % full_count];
        }
    }
    const auto full_points = kv.kvec_d;
    const auto full_weights = kv.wk;
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0, 2}; // I and Mx both preserve a field along z.
    K_Vectors::UnitaryStarMap mapping;
    ASSERT_TRUE(kv.reduce_by_unitary_operations(symm, 1, permitted, mapping));
    ASSERT_EQ(kv.get_nkstot(), expected_representatives);
    EXPECT_EQ(kv.get_nks(), expected_representatives);
    EXPECT_EQ(kv.get_nkstot_nospin(), full_count);
    EXPECT_EQ(mapping.permitted_operations, permitted);
    ASSERT_EQ(mapping.full_points.size(), full_count);
    ASSERT_EQ(mapping.full_weights.size(), full_count);
    ASSERT_EQ(mapping.representative_indices.size(), full_count);
    ASSERT_EQ(mapping.member_operations.size(), full_count);
    ASSERT_EQ(mapping.restoration_indices.size(), full_count);
    ASSERT_EQ(mapping.representative_points.size(), expected_representatives);
    ASSERT_EQ(mapping.star_sizes.size(), expected_representatives);
    ASSERT_EQ(kv.kstars.size(), expected_representatives);
    std::vector<int> members(expected_representatives, 0);
    std::vector<int> identity_members(expected_representatives, 0);
    std::vector<int> source_full_indices(expected_representatives, -1);
    std::vector<bool> packed_used(full_count, false);
    std::vector<ModuleBase::Vector3<double>> packed_points;
    for (const auto& star : kv.kstars)
    {
        for (const auto& member : star)
        {
            packed_points.push_back(member.second);
        }
    }
    ASSERT_EQ(packed_points.size(), full_count);
    long double restored_weight = 0.0L;
    for (int full = 0; full < full_count; ++full)
    {
        SCOPED_TRACE(::testing::Message() << "full index " << full);
        EXPECT_DOUBLE_EQ(mapping.full_points[full].x, full_points[full].x);
        EXPECT_DOUBLE_EQ(mapping.full_points[full].y, full_points[full].y);
        EXPECT_DOUBLE_EQ(mapping.full_points[full].z, full_points[full].z);
        EXPECT_DOUBLE_EQ(mapping.full_weights[full], full_weights[full]);
        const double coordinates[3] = {full_points[full].x, full_points[full].y, full_points[full].z};
        for (const double coordinate : coordinates)
        {
            EXPECT_GE(coordinate, 0.0);
            EXPECT_LT(coordinate, 1.0);
        }
        const int representative = mapping.representative_indices[full];
        ASSERT_GE(representative, 0);
        ASSERT_LT(representative, expected_representatives);
        ++members[representative];
        const int operation = mapping.member_operations[full];
        ASSERT_TRUE(operation == 0 || operation == 2);
        if (operation == 0)
        {
            ++identity_members[representative];
            source_full_indices[representative] = full;
        }
        const auto difference = full_points[full] * symm.kgmatrix[operation] - kv.kvec_d[representative];
        EXPECT_NEAR(difference.x, std::round(difference.x), 1e-12);
        EXPECT_NEAR(difference.y, std::round(difference.y), 1e-12);
        EXPECT_NEAR(difference.z, std::round(difference.z), 1e-12);
        const int packed = mapping.restoration_indices[full];
        ASSERT_GE(packed, 0);
        ASSERT_LT(packed, full_count);
        EXPECT_FALSE(packed_used[packed]);
        packed_used[packed] = true;
        EXPECT_DOUBLE_EQ(packed_points[packed].x, full_points[full].x);
        EXPECT_DOUBLE_EQ(packed_points[packed].y, full_points[full].y);
        EXPECT_DOUBLE_EQ(packed_points[packed].z, full_points[full].z);
        ASSERT_GT(mapping.star_sizes[representative], 0);
        const double weight = kv.wk[representative] / mapping.star_sizes[representative];
        EXPECT_NEAR(weight, full_weights[full], 1e-12 * full_weights[full]);
        restored_weight += weight;
    }
    EXPECT_NEAR(static_cast<double>(restored_weight), 1.0, 1e-12);
    int shifted_representatives = 0;
    int covered_members = 0;
    for (int representative = 0; representative < expected_representatives; ++representative)
    {
        SCOPED_TRACE(::testing::Message() << "representative " << representative);
        // Invert the actual native operation route, never full_to_rep's index direction.
        ASSERT_EQ(identity_members[representative], 1);
        const int source = source_full_indices[representative];
        ASSERT_GE(source, 0);
        EXPECT_EQ(mapping.representative_indices[source], representative);
        EXPECT_EQ(mapping.member_operations[source], 0);
        EXPECT_EQ(mapping.star_sizes[representative], members[representative]);
        EXPECT_EQ(kv.kstars[representative].size(), members[representative]);
        covered_members += members[representative];
        const auto identity = kv.kstars[representative].find(0);
        ASSERT_NE(identity, kv.kstars[representative].end());
        EXPECT_DOUBLE_EQ(identity->second.x, full_points[source].x);
        EXPECT_DOUBLE_EQ(identity->second.y, full_points[source].y);
        EXPECT_DOUBLE_EQ(identity->second.z, full_points[source].z);
        const auto& target = kv.kvec_d[representative];
        EXPECT_DOUBLE_EQ(mapping.representative_points[representative].x, target.x);
        EXPECT_DOUBLE_EQ(mapping.representative_points[representative].y, target.y);
        EXPECT_DOUBLE_EQ(mapping.representative_points[representative].z, target.z);
        const double target_coordinates[3] = {target.x, target.y, target.z};
        const double source_coordinates[3] = {full_points[source].x, full_points[source].y, full_points[source].z};
        std::array<std::int64_t, 3> shift;
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_GT(target_coordinates[axis], -0.5 - 1e-12);
            EXPECT_LE(target_coordinates[axis], 0.5 + 1e-12);
            shift[axis] = std::llround(target_coordinates[axis] - source_coordinates[axis]);
            EXPECT_NEAR(target_coordinates[axis], source_coordinates[axis] + shift[axis], 1e-12);
        }
        shifted_representatives += shift != (std::array<std::int64_t, 3>{{0, 0, 0}});
    }
    EXPECT_EQ(covered_members, full_count);
    EXPECT_GT(shifted_representatives, 0);

    // Exercise the native independent normalizations too: 1/27 and 1/1728
    // are nonbinary weights, so a target/source ratio need not equal an integer bitwise.
    K_Vectors mother;
    make_gamma_mesh(mother, dimension);
    mother.normalize_wk(2);
    kv.normalize_wk(2);
    long double normalized_weight = 0.0L;
    for (int representative = 0; representative < expected_representatives; ++representative)
    {
        const double source_weight = mother.wk[source_full_indices[representative]];
        EXPECT_NEAR(kv.wk[representative] / source_weight, mapping.star_sizes[representative], 1e-12);
        normalized_weight += kv.wk[representative];
    }
    EXPECT_NEAR(static_cast<double>(normalized_weight), 2.0, 1e-12);
}
}

TEST(KlistUnitary, GammaThreeMirrorStarsHaveUniqueModuloGSource)
{
    check_gamma_mirror_route(3, 18, false);
}

TEST(KlistUnitary, GammaTwelveMirrorStarsHaveUniqueModuloGSource)
{
    check_gamma_mirror_route(12, 1008, false);
}

TEST(KlistUnitary, PermutedGammaThreeMirrorStarsRetainSourceStorageOrder)
{
    check_gamma_mirror_route(3, 18, true);
}

TEST(KlistUnitary, RetainsOriginalOrderAndOperationIdsWithWeights)
{
    K_Vectors kv;
    make_mesh(kv, 0.0);
    const auto full_points = kv.kvec_d;
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0, 2};
    K_Vectors::UnitaryStarMap mapping;
    ASSERT_TRUE(kv.reduce_by_unitary_operations(symm, 1, permitted, mapping));
    EXPECT_EQ(kv.get_nkstot(), 3);
    EXPECT_EQ(kv.get_nkstot_nospin(), 4);
    ASSERT_EQ(mapping.full_points.size(), full_points.size());
    double total = 0.0;
    for (std::size_t i = 0; i < full_points.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(mapping.full_points[i].x, full_points[i].x);
        const int representative = mapping.representative_indices[i];
        const int operation = mapping.member_operations[i];
        EXPECT_TRUE(operation == 0 || operation == 2);
        const auto delta = full_points[i] * symm.kgmatrix[operation] - kv.kvec_d[representative];
        EXPECT_NEAR(delta.x - std::round(delta.x), 0.0, 1e-8);
        const double restored_weight = kv.wk[representative] / mapping.star_sizes[representative];
        EXPECT_NEAR(restored_weight, mapping.full_weights[i], 1e-12);
        total += restored_weight;
    }
    EXPECT_NEAR(total, 1.0, 1e-12);
    EXPECT_EQ(mapping.representative_indices[1], mapping.representative_indices[3]);
    std::vector<ModuleBase::Vector3<double>> packed_points;
    for (const auto& star : kv.kstars)
    {
        for (const auto& member : star)
        {
            packed_points.push_back(member.second);
        }
    }
    for (std::size_t i = 0; i < full_points.size(); ++i)
    {
        const int packed_index = mapping.restoration_indices[i];
        ASSERT_GE(packed_index, 0);
        ASSERT_LT(packed_index, packed_points.size());
        EXPECT_DOUBLE_EQ(packed_points[packed_index].x, full_points[i].x);
    }
}

TEST(KlistUnitary, IdentityDoesNotImplicitlyAddTimeReversal)
{
    K_Vectors kv;
    make_mesh(kv, 0.0);
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0};
    K_Vectors::UnitaryStarMap mapping;
    ASSERT_TRUE(kv.reduce_by_unitary_operations(symm, 2, permitted, mapping));
    EXPECT_EQ(kv.get_nkstot(), 4);
    EXPECT_EQ(mapping.member_operations, (std::vector<int>{0,0,0,0}));
    EXPECT_EQ(mapping.star_sizes, (std::vector<int>{1,1,1,1}));
    EXPECT_EQ(mapping.representative_indices, (std::vector<int>{0,1,2,3}));
    EXPECT_EQ(mapping.restoration_indices, (std::vector<int>{0,1,2,3}));
    ASSERT_EQ(mapping.representative_points.size(), kv.kvec_d.size());
    ASSERT_EQ(kv.kstars.size(), kv.kvec_d.size());
    for (std::size_t index = 0; index < mapping.representative_points.size(); ++index)
    {
        EXPECT_DOUBLE_EQ(mapping.representative_points[index].x, kv.kvec_d[index].x);
        ASSERT_EQ(kv.kstars[index].size(), 1u);
        EXPECT_EQ(kv.kstars[index].begin()->first, 0);
        EXPECT_DOUBLE_EQ(kv.kstars[index].begin()->second.x, kv.kvec_d[index].x);
    }
}

TEST(KlistUnitary, RejectsIncompatibleOffsetWithoutChangingGridOrMap)
{
    K_Vectors kv;
    make_mesh(kv, 0.05);
    const auto before = kv.kvec_d;
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0, 2};
    K_Vectors::UnitaryStarMap mapping;
    mapping.member_operations = {42};
    EXPECT_FALSE(kv.reduce_by_unitary_operations(symm, 1, permitted, mapping));
    EXPECT_EQ(kv.get_nkstot(), 4);
    EXPECT_EQ(mapping.member_operations, (std::vector<int>{42}));
    for (std::size_t i = 0; i < before.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(kv.kvec_d[i].x, before[i].x);
    }
}

TEST(KlistUnitary, RejectsUnequalWeightsAndUnsupportedSpin)
{
    K_Vectors kv;
    make_mesh(kv, 0.0);
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0, 2};
    K_Vectors::UnitaryStarMap mapping;
    EXPECT_FALSE(kv.reduce_by_unitary_operations(symm, 3, permitted, mapping));
    kv.wk[1] = 0.3;
    EXPECT_FALSE(kv.reduce_by_unitary_operations(symm, 1, permitted, mapping));
    EXPECT_EQ(kv.get_nkstot(), 4);
}

TEST(KlistUnitary, RequiresClosedSubgroupAndPhysicalIdentity)
{
    const ModuleBase::Matrix3 quarter(0,1,0,-1,0,0,0,0,1);
    std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(), quarter, quarter * quarter, quarter * quarter * quarter};
    const std::vector<int> not_closed = {0,1};
    const std::vector<int> closed = {0,2};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(operations, not_closed, 1e-8));
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(operations, closed, 1e-8));
    operations[0] = quarter;
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(operations, closed, 1e-8));
}
