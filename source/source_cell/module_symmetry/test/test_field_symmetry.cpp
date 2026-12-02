#include "../field_symmetry.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <limits>

namespace
{

TEST(FieldSymmetryTest, ShgCenterPhaseIncludesFractionalTranslationGaugeFactor)
{
    const ModuleBase::Matrix3 lattice(2.7,0.4,0,0,2.1,0,0,0,1);
    const ModuleBase::Vector3<double> a(0.15,0.32,0);
    const ModuleBase::Vector3<double> original(0,0.5,0);
    const ModuleBase::Vector3<double> rotated(0,0,0);
    const double lat0 = 1.0;
    const auto phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        original, rotated, lattice, lat0, a);
    // Independent affine route: t=(0,.5,0), L=(0,1,0), A.(t-L)=-.336.
    const std::complex<double> affine = std::polar(1.0, -0.336);
    EXPECT_NEAR(std::abs(phase - affine), 0.0, 1e-14);
}

TEST(FieldSymmetryTest, ShgCenterPhaseUsesCartesianLatticeAndLat0)
{
    const ModuleBase::Matrix3 lattice(1,0.4,0,0.2,1.1,0,0,0,1);
    const ModuleBase::Vector3<double> a(0.3,-0.2,0);
    const ModuleBase::Vector3<double> original(0.1,0.2,0);
    const ModuleBase::Vector3<double> rotated(0.4,0.7,0);
    const double lat0 = 2.0;
    const auto phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        original, rotated, lattice, lat0, a);
    // delta_direct=(.3,.5), delta_cart=(.4,.67)*2 bohr.
    const std::complex<double> expected = std::polar(1.0, -0.028);
    EXPECT_NEAR(std::abs(phase - expected), 0.0, 1e-14);
}

TEST(FieldSymmetryTest, ShgCenterPhaseIsIdentityForConservativeSewing)
{
    const ModuleBase::Matrix3 lattice;
    const ModuleBase::Vector3<double> original(0,0,0);
    const ModuleBase::Vector3<double> rotated(0.5,0,0);
    const ModuleBase::Vector3<double> transverse(0,0.7,0);
    const ModuleBase::Vector3<double> zero;
    const double lat0 = 2.0;
    const auto transverse_phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        original, rotated, lattice, lat0, transverse);
    const auto zero_phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        original, rotated, lattice, lat0, zero);
    EXPECT_EQ(transverse_phase, (std::complex<double>(1,0)));
    EXPECT_EQ(zero_phase, (std::complex<double>(1,0)));
}

TEST(FieldSymmetryTest, ShgCenterPhaseRejectsInvalidMetadata)
{
    const ModuleBase::Matrix3 lattice;
    const ModuleBase::Vector3<double> center;
    const ModuleBase::Vector3<double> a(0.1,0,0);
    const double negative_lat0 = -1.0;
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        center, center, lattice, negative_lat0, a), std::invalid_argument);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const ModuleBase::Vector3<double> invalid(nan,0,0);
    const double lat0 = 1.0;
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        center, invalid, lattice, lat0, a), std::invalid_argument);
    const ModuleBase::Matrix3 singular(0,0,0,0,0,0,0,0,0);
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
        center, center, singular, lat0, a), std::invalid_argument);
}

TEST(FieldSymmetryTest, CompletePlannerKeepsFieldPreservingGlideBeyondStaticCenters)
{
    const std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0}, {0,0.5,0}};
    const ModuleBase::Matrix3 lattice;
    const std::vector<ModuleBase::Vector3<double>> positions = {{0,0,0}, {0,0.5,0}};
    const std::vector<int> types = {0,0};
    const std::vector<std::vector<int>> maps = {{0,1}, {1,0}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{0,1,0}};
    const auto conservative = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, maps, fields, 1e-12);
    EXPECT_EQ(conservative, (std::vector<int>{0}));
    const auto complete = ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, fields, 1e-12);
    EXPECT_EQ(complete, (std::vector<int>{0,1}));
}

TEST(FieldSymmetryTest, CompletePlannerRejectsRotationClosedButAffineNonclosedTable)
{
    // Both affine maps fit this four-site geometry, but g*g translates by 1/2
    // and that operation is missing: rotation-only closure is insufficient.
    const std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0}, {0,0.25,0}};
    const ModuleBase::Matrix3 lattice;
    const std::vector<ModuleBase::Vector3<double>> positions = {
        {0,0,0}, {0,0.25,0}, {0,0.5,0}, {0,0.75,0}};
    const std::vector<int> types = {0,0,0,0};
    const std::vector<std::vector<int>> maps = {{0,1,2,3}, {1,2,3,0}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{0,0,1}};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, fields, 1e-12),
        std::invalid_argument);
}

TEST(FieldSymmetryTest, CompletePlannerComposesFractionalTranslationsWithRepeatedRotations)
{
    const std::vector<ModuleBase::Matrix3> operations(4);
    const std::vector<ModuleBase::Vector3<double>> translations = {
        {0,0,0}, {0,0.25,0}, {0,0.5,0}, {0,0.75,0}};
    const ModuleBase::Matrix3 lattice;
    const auto positions = translations;
    const std::vector<int> types(4, 0);
    const std::vector<std::vector<int>> maps = {
        {0,1,2,3}, {1,2,3,0}, {2,3,0,1}, {3,0,1,2}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{0,1,0}};
    const auto selected = ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, fields, 1e-12);
    EXPECT_EQ(selected, (std::vector<int>{0,1,2,3}));
}

TEST(FieldSymmetryTest, CompletePlannerChecksEveryTrajectoryDirection)
{
    const std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0}, {0,0.5,0}};
    const ModuleBase::Matrix3 lattice;
    const auto positions = translations;
    const std::vector<int> types = {0,0};
    const std::vector<std::vector<int>> maps = {{0,1}, {1,0}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{0,1e-200,0}, {1e200,0,0}};
    const auto selected = ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, fields, 1e-12);
    EXPECT_EQ(selected, (std::vector<int>{0}));
}

TEST(FieldSymmetryTest, CompletePlannerRejectsInvalidGeometryAndDirections)
{
    const std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0}, {0,0.5,0}};
    const ModuleBase::Matrix3 lattice;
    const auto positions = translations;
    const std::vector<int> types = {0,0};
    const std::vector<std::vector<int>> maps = {{0,1}, {1,0}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{0,1,0}};
    const std::vector<int> mismatched_types = {0,1};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, mismatched_types, maps, fields, 1e-12),
        std::invalid_argument);
    const std::vector<std::vector<int>> stale_maps = {{0,1}, {0,1}};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, stale_maps, fields, 1e-12),
        std::invalid_argument);
    const std::vector<ModuleBase::Vector3<double>> zero_fields = {{0,0,0}};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, zero_fields, 1e-12),
        std::invalid_argument);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<ModuleBase::Vector3<double>> invalid_fields = {{nan,1,0}};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations, translations, lattice, positions, types, maps, invalid_fields, 1e-12),
        std::invalid_argument);
}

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

TEST(FieldSymmetryTest, StarMapUsesOriginalOperationIdsAndPrefersIdentity)
{
    const std::vector<ModuleBase::Vector3<double>> full = {
        {0.0, 0.0, 0.0}, {0.25, 0.0, 0.0}, {-0.25, 0.0, 0.0}};
    const std::vector<ModuleBase::Vector3<double>> reps = {full[0], full[1]};
    const std::vector<ModuleBase::Matrix3> ops = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(),
        ModuleBase::Matrix3(-1,0,0,0,-1,0,0,0,1)};
    const std::vector<int> allowed = {2, 0};
    const std::vector<int> indices = {0, 1, 1};
    std::vector<int> members;
    std::vector<int> sizes;
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::build_static_star_map(
        full, reps, ops, allowed, indices, 1e-12, members, sizes));
    EXPECT_EQ(members, (std::vector<int>{0, 0, 2}));
    EXPECT_EQ(sizes, (std::vector<int>{1, 2}));
}

TEST(FieldSymmetryTest, StarMapRebuildsForChangedFinalRepresentative)
{
    const std::vector<ModuleBase::Vector3<double>> full = {{0.25,0,0}, {-0.25,0,0}};
    const std::vector<ModuleBase::Vector3<double>> reps = {full[1]};
    const std::vector<ModuleBase::Matrix3> ops = {
        ModuleBase::Matrix3(), ModuleBase::Matrix3(-1,0,0,0,-1,0,0,0,1)};
    const std::vector<int> allowed = {0, 1};
    const std::vector<int> indices = {0, 0};
    std::vector<int> members;
    std::vector<int> sizes;
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::build_static_star_map(
        full, reps, ops, allowed, indices, 1e-12, members, sizes));
    EXPECT_EQ(members, (std::vector<int>{1, 0}));
    EXPECT_EQ(sizes, (std::vector<int>{2}));
}

TEST(FieldSymmetryTest, InvalidStarMapLeavesOutputsUnchanged)
{
    const std::vector<ModuleBase::Vector3<double>> full = {{0.25,0,0}};
    const std::vector<ModuleBase::Vector3<double>> reps = {{0.0,0,0}};
    const std::vector<ModuleBase::Matrix3> ops = {ModuleBase::Matrix3()};
    const std::vector<int> allowed = {0};
    const std::vector<int> indices = {0};
    std::vector<int> members = {42};
    std::vector<int> sizes = {43};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::build_static_star_map(
        full, reps, ops, allowed, indices, 1e-12, members, sizes));
    EXPECT_EQ(members, (std::vector<int>{42}));
    EXPECT_EQ(sizes, (std::vector<int>{43}));
}

TEST(FieldSymmetryTest, RestrictedSewingAcceptsOriginalIdsForBothCollinearSpins)
{
    const std::vector<int> allowed = {0, 3};
    const std::vector<int> members = {0, 3, 0};
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, allowed, members));
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 2, allowed, members));
}

TEST(FieldSymmetryTest, RestrictedSewingRejectsExcludedAndAntiunitaryStarMembers)
{
    const std::vector<int> allowed = {0, 3};
    const std::vector<int> excluded = {0, 2};
    const std::vector<int> antiunitary = {0, 4};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, allowed, excluded));
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, allowed, antiunitary));
}

TEST(FieldSymmetryTest, RestrictedSewingRejectsMalformedSubsetAndInvalidSpin)
{
    const std::vector<int> members = {0};
    const std::vector<int> no_identity = {3};
    const std::vector<int> duplicates = {0, 0};
    const std::vector<int> invalid = {0, -1};
    const std::vector<int> allowed = {0};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, no_identity, members));
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, duplicates, members));
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 1, invalid, members));
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 4, allowed, members));
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_unitary_star_operations(4, 3, allowed, members));
}

TEST(FieldSymmetryTest, CombinedStaticSelectionUsesAllFieldsAndCenterPermutation)
{
    const std::vector<ModuleBase::Matrix3> operations = {
        ModuleBase::Matrix3(),
        ModuleBase::Matrix3(-1, 0, 0, 0, 1, 0, 0, 0, 1),
        ModuleBase::Matrix3(1, 0, 0, 0, -1, 0, 0, 0, 1),
        ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, 1)};
    const ModuleBase::Matrix3 lattice;
    std::vector<ModuleBase::Vector3<double>> positions = {{-0.2, 0, 0}, {0.2, 0, 0}};
    std::vector<std::vector<int>> atom_maps = {{0,1}, {1,0}, {0,1}, {1,0}};
    const double tolerance = 1e-12;
    std::vector<ModuleBase::Vector3<double>> fields = {{0,0,1}};
    auto selected = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, atom_maps, fields, tolerance);
    const std::vector<int> whole = {0,1,2,3};
    EXPECT_EQ(selected, whole);
    fields = {{1,0,0}};
    selected = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, atom_maps, fields, tolerance);
    const std::vector<int> x_preserving = {0,2};
    EXPECT_EQ(selected, x_preserving);
    fields.push_back({0,1,0});
    selected = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, atom_maps, fields, tolerance);
    const std::vector<int> identity = {0};
    EXPECT_EQ(selected, identity);
    fields = {{0,0,1}};
    positions[1].z = 0.5;
    selected = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, atom_maps, fields, tolerance);
    EXPECT_EQ(selected, x_preserving); // field-preserving swaps fail the center condition
    atom_maps[0] = {0,0};
    EXPECT_THROW(ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        operations, lattice, positions, atom_maps, fields, tolerance), std::invalid_argument);
}

TEST(FieldSymmetryTest, RuntimeFieldsCheckStageEndpointAndZero)
{
    const std::vector<ModuleBase::Matrix3> operations = {ModuleBase::Matrix3(),
        ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<int> selected = {0,1};
    const ModuleBase::Matrix3 lattice;
    const std::vector<ModuleBase::Vector3<double>> positions = {{-.2,0,0},{.2,0,0}};
    const std::vector<std::vector<int>> maps = {{0,1},{1,0}};
    const double tolerance = 1e-12;
    const std::vector<ModuleBase::Vector3<double>> zeros = {{0,0,0},{0,0,0},{0,0,0}};
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,zeros,tolerance));
    std::vector<ModuleBase::Vector3<double>> fields = {{0,.12,0},{0,.08,0},{0,.02,0}};
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,fields,tolerance));
    for (int stage = 0; stage < 3; ++stage)
    {
        auto incompatible = fields;
        incompatible[stage].x = .01;
        EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
            operations,selected,lattice,positions,maps,incompatible,tolerance));
    }
    const std::vector<ModuleBase::Vector3<double>> tiny = {{1e-200,0,0}};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,tiny,tolerance));
    const std::vector<ModuleBase::Vector3<double>> large = {{0,1e200,0}};
    EXPECT_TRUE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,large,tolerance));
    fields[0].y = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,fields,tolerance));
}

TEST(FieldSymmetryTest, RuntimeCenterMapAndSubgroupAreStillRequired)
{
    const std::vector<ModuleBase::Matrix3> operations = {ModuleBase::Matrix3(),
        ModuleBase::Matrix3(1,0,0,0,-1,0,0,0,1)};
    const std::vector<int> selected = {0,1};
    const ModuleBase::Matrix3 lattice;
    const std::vector<ModuleBase::Vector3<double>> positions = {{-.2,0,0},{.2,0,0}};
    std::vector<std::vector<int>> maps = {{0,1},{1,0}};
    const std::vector<ModuleBase::Vector3<double>> fields = {{.1,0,0}};
    const double tolerance = 1e-12;
    // Rotation preserves x, but swapped centers do not have equal x projection.
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,fields,tolerance));
    maps[1] = {0,0};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,lattice,positions,maps,fields,tolerance));
    maps[1] = {0,1};
    const std::vector<int> invalid = {0,2};
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,invalid,lattice,positions,maps,fields,tolerance));
    const ModuleBase::Matrix3 singular(0,0,0,0,0,0,0,0,0);
    EXPECT_FALSE(ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(
        operations,selected,singular,positions,maps,fields,tolerance));
}

TEST(FieldSymmetryTest, GeometryAllowsSymmetricMotionAndRejectsStaleMaps)
{
    const std::vector<ModuleBase::Matrix3> operations = {ModuleBase::Matrix3(),
        ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1)};
    const std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0},{.5,0,0}};
    const std::vector<int> selected = {0,1};
    const ModuleBase::Matrix3 lattice;
    std::vector<ModuleBase::Vector3<double>> positions = {{.1,0,0},{.4,0,0}};
    std::vector<int> types = {0,0};
    std::vector<std::vector<int>> maps = {{0,1},{1,0}};
    const auto valid = [&]() {
        return ModuleSymmetry::FieldSymmetry::valid_unitary_geometry(
            operations,translations,selected,lattice,positions,types,maps,1e-12);
    };
    EXPECT_TRUE(valid());
    positions = {{.15,0,0},{.35,0,0}}; // retain the actual affine operation
    EXPECT_TRUE(valid());
    positions[0].x += 1; // periodic representation is irrelevant
    EXPECT_TRUE(valid());
    positions[1].x += .01; // field along y still passes the field-only gate
    EXPECT_FALSE(valid());
    positions[1].x -= .01;
    types[1] = 1;
    EXPECT_FALSE(valid());
    types[1] = 0;
    maps[1] = {0,0};
    EXPECT_FALSE(valid());
    maps[1] = {1,0};
    maps[0] = {1,0}; // identity must fix coefficient columns
    EXPECT_FALSE(valid());
}

TEST(FieldSymmetryTest, GeometryChecksLatticeMetricAndInvalidMetadata)
{
    const std::vector<ModuleBase::Matrix3> operations = {ModuleBase::Matrix3(),
        ModuleBase::Matrix3(0,1,0,1,0,0,0,0,1)};
    std::vector<ModuleBase::Vector3<double>> translations = {{0,0,0},{0,0,0}};
    const std::vector<int> selected = {0,1};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0,0,0}};
    const std::vector<int> types = {0};
    const std::vector<std::vector<int>> maps = {{0},{0}};
    ModuleBase::Matrix3 lattice;
    const auto valid = [&]() {
        return ModuleSymmetry::FieldSymmetry::valid_unitary_geometry(
            operations,translations,selected,lattice,positions,types,maps,1e-12);
    };
    EXPECT_TRUE(valid());
    lattice.e11 = 2; // atom map is unchanged, but axis swap is no longer an isometry
    EXPECT_FALSE(valid());
    lattice = ModuleBase::Matrix3(1,.2,0,.2,1,0,0,0,1);
    EXPECT_TRUE(valid()); // nonorthogonal symmetric lattice
    translations[1].x = .1;
    EXPECT_FALSE(valid());
    translations[1].x = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(valid());
    translations.pop_back();
    EXPECT_FALSE(valid());
}

} // namespace
