#include "../grid_compatibility.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <set>

namespace
{
using ModuleBase::Matrix3;
using ModuleBase::Vector3;
using ModuleSymmetry::check_uniform_grid_operation;

// Independent finite-node oracle: map every node and require a permutation.
bool node_permutation(const std::array<int, 3>& n, const Vector3<double>& origin,
                      const Matrix3& r, const Vector3<double>& t)
{
    std::set<std::array<int, 3>> images;
    for (int i = 0; i < n[0]; ++i)
    {
        for (int j = 0; j < n[1]; ++j)
        {
            for (int k = 0; k < n[2]; ++k)
            {
                const Vector3<double> offset(double(i) / n[0], double(j) / n[1], double(k) / n[2]);
                const Vector3<double> x = origin + offset;
                const Vector3<double> shifted = x * r + t - origin;
                std::array<int, 3> image;
                for (int axis = 0; axis < 3; ++axis)
                {
                    const double value = shifted[axis] * n[axis];
                    if (std::abs(value - std::round(value)) > 1e-10)
                    {
                        return false;
                    }
                    const int index = static_cast<int>(std::round(value));
                    image[axis] = ((index % n[axis]) + n[axis]) % n[axis];
                }
                images.insert(image);
            }
        }
    }
    const std::size_t count = static_cast<std::size_t>(n[0]) * n[1] * n[2];
    return images.size() == count;
}
}

TEST(GridCompatibility, FractionalTranslationScan)
{
    const Matrix3 identity;
    const Vector3<double> origin;
    const Vector3<double> quarter(0.25, -0.25, 0.0);
    for (const int size : {24, 25, 28, 32})
    {
        const std::array<int, 3> n = {{size, size, size}};
        const auto result = check_uniform_grid_operation(n, origin, identity, quarter, 1e-10);
        EXPECT_TRUE(result.input_valid);
        EXPECT_TRUE(result.rotation_compatible);
        EXPECT_EQ(result.compatible(), size != 25);
        const double expected = size == 25 ? 0.25 : 0.0;
        EXPECT_DOUBLE_EQ(result.translation_residual, expected);
    }
}

TEST(GridCompatibility, RowVectorUnequalAxesAgainstNodeOracle)
{
    const Matrix3 shear(1, 1, 0, 0, 1, 0, 0, 0, 1);
    const Vector3<double> zero;
    const std::array<int, 3> n = {{2, 4, 3}};
    const auto result = check_uniform_grid_operation(n, zero, shear, zero, 1e-10);
    EXPECT_TRUE(result.compatible());
    EXPECT_TRUE(node_permutation(n, zero, shear, zero));
    const std::array<int, 3> reversed = {{4, 2, 3}};
    const auto rejected = check_uniform_grid_operation(reversed, zero, shear, zero, 1e-10);
    EXPECT_FALSE(rejected.rotation_compatible);
    EXPECT_FALSE(node_permutation(reversed, zero, shear, zero));
    EXPECT_DOUBLE_EQ(rejected.rotation_residual, 0.5);
}

TEST(GridCompatibility, NonSelfInverseHexagonalOperation)
{
    const Matrix3 c3(-1, -1, 0, 1, 0, 0, 0, 0, 1);
    const Matrix3 inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    const Vector3<double> zero;
    for (int nx = 2; nx <= 5; ++nx)
    {
        for (int ny = 2; ny <= 5; ++ny)
        {
            const std::array<int, 3> n = {{nx, ny, 2}};
            for (const Matrix3& r : {c3, inversion})
            {
                for (const Vector3<double>& t : {zero, Vector3<double>(0.5, 0.0, 0.5)})
                {
                    const auto result = check_uniform_grid_operation(n, zero, r, t, 1e-10);
                    EXPECT_EQ(result.compatible(), node_permutation(n, zero, r, t));
                }
            }
        }
    }
}

TEST(GridCompatibility, OriginAndCoordinateRelabeling)
{
    const Matrix3 inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    const std::array<int, 3> n = {{4, 6, 2}};
    const Vector3<double> origin(0.125, 0.0, 0.0);
    const Vector3<double> zero;
    const auto compatible = check_uniform_grid_operation(n, origin, inversion, zero, 1e-10);
    EXPECT_TRUE(compatible.compatible());
    EXPECT_TRUE(node_permutation(n, origin, inversion, zero));
    const Vector3<double> incompatible_origin(0.1, 0.0, 0.0);
    const auto incompatible = check_uniform_grid_operation(n, incompatible_origin, inversion, zero, 1e-10);
    EXPECT_FALSE(incompatible.compatible());
    EXPECT_FALSE(node_permutation(n, incompatible_origin, inversion, zero));
    const Vector3<double> shift(0.173, -0.093, 0.021);
    const Vector3<double> new_origin = origin - shift;
    const Vector3<double> new_translation = zero + shift * inversion - shift;
    const auto relabeled = check_uniform_grid_operation(n, new_origin, inversion, new_translation, 1e-10);
    EXPECT_TRUE(relabeled.compatible());
    EXPECT_NEAR(relabeled.translation_residual, compatible.translation_residual, 1e-14);
}

TEST(GridCompatibility, WrappedTranslationsAndStructuralRoundoff)
{
    const Matrix3 identity;
    const Vector3<double> zero;
    const std::array<int, 3> n = {{4, 8, 2}};
    const Vector3<double> wrapped(-1.75, 3.125, -2.5);
    const auto result = check_uniform_grid_operation(n, zero, identity, wrapped, 1e-10);
    EXPECT_TRUE(result.compatible());
    EXPECT_TRUE(node_permutation(n, zero, identity, wrapped));
    const Vector3<double> near(0.25 + 1e-8, 0, 0);
    const auto accepted = check_uniform_grid_operation(n, zero, identity, near, 1e-6);
    const auto rejected = check_uniform_grid_operation(n, zero, identity, near, 1e-10);
    EXPECT_TRUE(accepted.compatible());
    EXPECT_FALSE(rejected.compatible());
    EXPECT_GT(accepted.translation_residual, 0.0);
    EXPECT_DOUBLE_EQ(near.x, 0.25 + 1e-8);
}

TEST(GridCompatibility, NodeResidualBoundExposesIndexAmplification)
{
    const Matrix3 near_identity(1, 5e-11, 0, 0, 1, 0, 0, 0, 1);
    const Vector3<double> zero;
    const std::array<int, 3> n = {{32, 32, 32}};
    const auto result = check_uniform_grid_operation(n, zero, near_identity, zero, 1e-10);
    EXPECT_TRUE(result.compatible());
    EXPECT_DOUBLE_EQ(result.rotation_residual, 5e-11);
    EXPECT_DOUBLE_EQ(result.translation_residual, 0.0);
    EXPECT_DOUBLE_EQ(result.node_residual_bounds[1], 31.0 * 5e-11);
    EXPECT_DOUBLE_EQ(result.max_node_residual_bound(), 31.0 * 5e-11);
}

TEST(GridCompatibility, InvalidMetadataFailsClosed)
{
    const Matrix3 identity;
    const Vector3<double> zero;
    const std::array<int, 3> n = {{4, 4, 4}};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double tolerance : {0.0, -1.0, 0.5, nan})
    {
        const auto result = check_uniform_grid_operation(n, zero, identity, zero, tolerance);
        EXPECT_FALSE(result.input_valid);
        EXPECT_FALSE(result.compatible());
    }
    const std::array<int, 3> empty = {{4, 0, 4}};
    EXPECT_FALSE(check_uniform_grid_operation(empty, zero, identity, zero, 1e-10).input_valid);
    const Vector3<double> nonfinite(nan, 0, 0);
    EXPECT_FALSE(check_uniform_grid_operation(n, nonfinite, identity, zero, 1e-10).input_valid);
    EXPECT_FALSE(check_uniform_grid_operation(n, zero, identity, nonfinite, 1e-10).input_valid);
    for (const Matrix3& r : {Matrix3(2, 0, 0, 0, 1, 0, 0, 0, 1),
                            Matrix3(1, 0.25, 0, 0, 1, 0, 0, 0, 1),
                            Matrix3(nan, 0, 0, 0, 1, 0, 0, 0, 1),
                            Matrix3(1, 65537, 0, 0, 1, 0, 0, 0, 1)})
    {
        EXPECT_FALSE(check_uniform_grid_operation(n, zero, r, zero, 1e-10).input_valid);
    }
}

TEST(GridCompatibility, NearestCanCoarsenOnlyIncompatibleAxis)
{
    const std::array<int, 3> base = {{25,25,25}};
    const auto blocks = [](const std::array<int,3>&) { return std::array<int,3>{{1,1,1}}; };
    const Vector3<double> zero;
    const std::vector<Matrix3> rotations = {Matrix3()};
    const std::vector<Vector3<double>> translations = {Vector3<double>(0.25,0,0)};
    const auto found = ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,translations,1e-10);
    ASSERT_TRUE(found.input_valid);
    ASSERT_FALSE(found.candidates.empty());
    const std::array<int,3> expected = {{24,25,25}};
    EXPECT_EQ(found.candidates.front().dimensions,expected);
    EXPECT_DOUBLE_EQ(found.candidates.front().volume_ratio,0.96);
    EXPECT_TRUE(node_permutation(expected,zero,rotations[0],translations[0]));
}

TEST(GridCompatibility, NearestThreeAxesAndCompatibleBase)
{
    const auto blocks = [](const std::array<int,3>&) { return std::array<int,3>{{1,1,1}}; };
    const Vector3<double> zero;
    const std::vector<Matrix3> rotations = {Matrix3()};
    const std::vector<Vector3<double>> translations = {Vector3<double>(0.25,0.25,0.25)};
    const std::array<int,3> base = {{25,25,25}};
    const std::array<int,3> expected = {{24,24,24}};
    const auto found = ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,translations,1e-10);
    ASSERT_FALSE(found.candidates.empty());
    EXPECT_EQ(found.candidates.front().dimensions,expected);
    const auto unchanged = ModuleSymmetry::nearest_uniform_grids(expected,blocks,zero,rotations,translations,1e-10);
    ASSERT_EQ(unchanged.candidates.size(),1u);
    EXPECT_EQ(unchanged.candidates.front().dimensions,expected);
}

TEST(GridCompatibility, NearestRotationCouplingAndBackendBlocks)
{
    const auto blocks = [](const std::array<int,3>&) { return std::array<int,3>{{4,4,1}}; };
    const Vector3<double> zero;
    const std::vector<Matrix3> rotations = {Matrix3(0,1,0,1,0,0,0,0,1),Matrix3()};
    const std::vector<Vector3<double>> translations = {zero,Vector3<double>(0.25,0,0)};
    const std::array<int,3> base = {{25,25,31}};
    const std::array<int,3> expected = {{24,24,31}};
    const auto found = ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,translations,1e-10);
    ASSERT_FALSE(found.candidates.empty());
    EXPECT_EQ(found.candidates.front().dimensions,expected);
    EXPECT_TRUE(node_permutation(expected,zero,rotations[0],translations[0]));
}

TEST(GridCompatibility, NearestBoundsNoCandidateAndInvalidMetadata)
{
    const auto blocks = [](const std::array<int,3>&) { return std::array<int,3>{{1,1,1}}; };
    const Vector3<double> zero;
    const std::vector<Matrix3> rotations = {Matrix3()};
    const std::array<int,3> base = {{25,25,25}};
    const std::vector<Vector3<double>> impossible = {Vector3<double>(1.0/17,0,0)};
    const auto failed = ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,impossible,1e-10);
    EXPECT_TRUE(failed.input_valid);
    EXPECT_TRUE(failed.candidates.empty());
    EXPECT_FALSE(ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,{},1e-10).input_valid);
    const std::vector<Vector3<double>> all_quarter = {Vector3<double>(0.25,0.25,0.25)};
    const auto bounded = ModuleSymmetry::nearest_uniform_grids(base,blocks,zero,rotations,all_quarter,1e-10);
    for (const auto& candidate : bounded.candidates)
    {
        EXPECT_GE(candidate.volume_ratio,0.85);
        EXPECT_LE(candidate.volume_ratio,1.25);
        for (int axis=0;axis<3;++axis)
        {
            EXPECT_GE(candidate.dimensions[axis],24);
            EXPECT_LE(candidate.dimensions[axis],33);
        }
    }
    const std::array<int,3> fine_base = {{19,19,19}};
    const std::vector<Vector3<double>> thirds = {Vector3<double>(1.0/3,0,0)};
    const auto finer = ModuleSymmetry::nearest_uniform_grids(fine_base,blocks,zero,rotations,thirds,1e-10);
    ASSERT_FALSE(finer.candidates.empty());
    const std::array<int,3> next_finer = {{21,19,19}};
    EXPECT_EQ(finer.candidates.front().dimensions,next_finer);
}

TEST(GridCompatibility, RecommendationSiQuarterAndFrozenBlocks)
{
    const std::array<int, 3> base = {{45,45,45}};
    const std::array<int, 3> blocks = {{4,4,4}};
    const auto block_policy = [blocks](const std::array<int,3>&) { return blocks; };
    const Vector3<double> zero;
    const std::vector<Matrix3> rotations = {Matrix3(), Matrix3(0,1,0,0,0,1,1,0,0)};
    const std::vector<Vector3<double>> translations = {Vector3<double>(0.25,0.25,0.25), zero};
    const auto search = ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,rotations,translations,8,1.25,1e-10);
    ASSERT_TRUE(search.input_valid);
    ASSERT_FALSE(search.candidates.empty());
    const std::array<int,3> expected = {{48,48,48}};
    EXPECT_EQ(search.candidates.front().dimensions,expected);
    EXPECT_TRUE(node_permutation(expected,zero,rotations[0],translations[0]));
    EXPECT_TRUE(node_permutation(expected,zero,rotations[1],translations[1]));
    EXPECT_TRUE(ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,rotations,translations,8,1.1,1e-10).candidates.empty());
}

TEST(GridCompatibility, RecommendationAnisotropicAndBound)
{
    const std::array<int,3> base = {{40,40,480}};
    const std::array<int,3> blocks = {{5,5,4}};
    const auto block_policy = [blocks](const std::array<int,3>&) { return blocks; };
    const Vector3<double> zero;
    const std::vector<Matrix3> operations = {Matrix3(-1,-1,0,1,0,0,0,0,1)};
    const std::vector<Vector3<double>> translations = {zero};
    const auto search = ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,operations,translations,8,1.25,1e-10);
    ASSERT_TRUE(search.input_valid);
    ASSERT_FALSE(search.candidates.empty());
    EXPECT_EQ(search.candidates.front().dimensions,base);
    EXPECT_DOUBLE_EQ(search.candidates.front().volume_ratio,1.0);
    const std::vector<Matrix3> near = {Matrix3(1,5e-11,0,0,1,0,0,0,1)};
    const auto amplified = ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,near,translations,0,1.0,1e-10);
    EXPECT_TRUE(amplified.input_valid);
    EXPECT_TRUE(amplified.candidates.empty());
}

TEST(GridCompatibility, RecommendationInvalidAndCombinedFractionalTranslations)
{
    const std::array<int,3> base = {{25,25,25}};
    const std::array<int,3> blocks = {{1,1,1}};
    const auto block_policy = [blocks](const std::array<int,3>&) { return blocks; };
    const Vector3<double> zero;
    const std::vector<Matrix3> operations = {Matrix3(),Matrix3()};
    const std::vector<Vector3<double>> translations = {Vector3<double>(1.0/3,0,0),Vector3<double>(0.25,0,0)};
    const auto search = ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,operations,translations,12,2.0,1e-10);
    ASSERT_FALSE(search.candidates.empty());
    const std::array<int,3> expected = {{36,25,25}};
    EXPECT_EQ(search.candidates.front().dimensions,expected);
    EXPECT_TRUE(node_permutation(expected,zero,operations[0],translations[0]));
    EXPECT_TRUE(node_permutation(expected,zero,operations[1],translations[1]));
    EXPECT_FALSE(ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,operations,{},8,1.25,1e-10).input_valid);
    EXPECT_FALSE(ModuleSymmetry::recommend_uniform_grids(base,block_policy,zero,operations,translations,65,1.25,1e-10).input_valid);
    const std::array<int,3> huge = {{std::numeric_limits<int>::max(),2,2}};
    EXPECT_FALSE(ModuleSymmetry::recommend_uniform_grids(huge,block_policy,zero,operations,translations,8,1.25,1e-10).input_valid);
}
