#include "source_cell/klist.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#include <gtest/gtest.h>
#include <cmath>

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

TEST(KlistUnitary, RejectsUnequalWeightsAndSpinorMode)
{
    K_Vectors kv;
    make_mesh(kv, 0.0);
    ModuleSymmetry::Symmetry symm;
    make_operations(symm);
    const std::vector<int> permitted = {0, 2};
    K_Vectors::UnitaryStarMap mapping;
    EXPECT_FALSE(kv.reduce_by_unitary_operations(symm, 4, permitted, mapping));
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
