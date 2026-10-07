#include "../field_symmetry.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <gtest/gtest.h>

namespace
{

TEST(FieldSymmetryTest, SelectsOnlyUnitaryOperationsThatPreserveFieldVector)
{
    const ModuleBase::Matrix3 operations[] = {
        ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1),
        ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, 1),
        ModuleBase::Matrix3(1, 0, 0, 0, -1, 0, 0, 0, -1),
        ModuleBase::Matrix3(-1, 0, 0, 0, 1, 0, 0, 0, -1),
    };
    const ModuleBase::Matrix3 lattice;
    const ModuleBase::Vector3<double> field(0.0, 0.0, 1.0);

    const std::vector<int> selected = ModuleSymmetry::FieldSymmetry::preserving_operation_indices(
        operations, 4, lattice, field, 1.0e-12);

    ASSERT_EQ(selected.size(), 2U);
    EXPECT_EQ(selected[0], 0);
    EXPECT_EQ(selected[1], 1);
}

TEST(FieldSymmetryTest, ConvertsDirectOperationForNonorthogonalLattice)
{
    const ModuleBase::Matrix3 lattice(2.0, 0.0, 0.0,
                                      0.5, 1.5, 0.0,
                                      0.0, 0.0, 3.0);
    const ModuleBase::Matrix3 direct(1.0, 0.0, 0.0,
                                     0.0, -1.0, 0.0,
                                     0.0, 0.0, -1.0);
    const ModuleBase::Matrix3 cartesian = ModuleSymmetry::FieldSymmetry::cartesian_rotation(direct, lattice);
    const ModuleBase::Vector3<double> direct_vector(1.2, -0.4, 0.7);
    const ModuleBase::Vector3<double> cartesian_vector = direct_vector * lattice;

    const ModuleBase::Vector3<double> rotated_direct_then_cartesian = direct_vector * direct * lattice;
    const ModuleBase::Vector3<double> rotated_cartesian = cartesian_vector * cartesian;
    EXPECT_NEAR((rotated_direct_then_cartesian - rotated_cartesian).norm(), 0.0, 1.0e-13);
}

TEST(FieldSymmetryTest, ZeroFieldKeepsWholeSpatialGroup)
{
    const ModuleBase::Matrix3 operations[] = {
        ModuleBase::Matrix3(),
        ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1),
    };
    const std::vector<int> selected = ModuleSymmetry::FieldSymmetry::preserving_operation_indices(
        operations, 2, ModuleBase::Matrix3(), ModuleBase::Vector3<double>(0.0, 0.0, 0.0), 1.0e-12);
    EXPECT_EQ(selected.size(), 2U);
}

TEST(FieldSymmetryTest, RejectsAtomPermutationAlongFieldDirection)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.0, 0.0, 0.25)};
    const std::vector<int> swap = {1, 0};
    const ModuleBase::Matrix3 lattice;

    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        positions, swap, lattice, ModuleBase::Vector3<double>(0.0, 0.0, 1.0), 1.0e-12));
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        positions, swap, lattice, ModuleBase::Vector3<double>(1.0, 0.0, 0.0), 1.0e-12));
}

TEST(FieldSymmetryTest, AcceptsPermutationWithinEqualFieldCoordinatePlane)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.25),
        ModuleBase::Vector3<double>(0.5, 0.5, 0.25)};
    const std::vector<int> swap = {1, 0};

    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        positions,
        swap,
        ModuleBase::Matrix3(),
        ModuleBase::Vector3<double>(0.0, 0.0, 1.0),
        1.0e-12));
}

TEST(FieldSymmetryTest, CenterSewingUsesCartesianProjectionInSkewCell)
{
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.5,
                                      0.0, 1.0, 0.0,
                                      0.0, 0.0, 1.0);
    const std::vector<int> swap = {1, 0};
    const std::vector<ModuleBase::Vector3<double>> equal_direct_z = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.25),
        ModuleBase::Vector3<double>(0.5, 0.0, 0.25)};
    const std::vector<ModuleBase::Vector3<double>> equal_cartesian_z = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.25),
        ModuleBase::Vector3<double>(0.5, 0.0, 0.0)};
    const ModuleBase::Vector3<double> field(0.0, 0.0, 1.0);

    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        equal_direct_z, swap, lattice, field, 1.0e-12));
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        equal_cartesian_z, swap, lattice, field, 1.0e-12));
}

} // namespace
