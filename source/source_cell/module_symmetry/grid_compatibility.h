#ifndef MODULE_SYMMETRY_GRID_COMPATIBILITY_H
#define MODULE_SYMMETRY_GRID_COMPATIBILITY_H

#include <array>
#include <vector>
#include <functional>

namespace ModuleBase
{
class Matrix3;
template <class T> class Vector3;
}

namespace ModuleSymmetry
{
struct GridOperationCompatibility
{
    bool input_valid = false;
    bool rotation_compatible = false;
    bool translation_compatible = false;
    double rotation_residual = 0.0;
    double translation_residual = 0.0;
    std::array<double, 3> node_residual_bounds = {{0.0, 0.0, 0.0}};

    double max_node_residual_bound() const
    {
        const double xy_max = node_residual_bounds[0] > node_residual_bounds[1]
            ? node_residual_bounds[0] : node_residual_bounds[1];
        return xy_max > node_residual_bounds[2] ? xy_max : node_residual_bounds[2];
    }

    bool compatible() const
    {
        return input_valid && rotation_compatible && translation_compatible;
    }
};

// Read-only geometric diagnostic, NOT a quadrature/cutoff/force certificate.
// Row-vector convention: x' = x R + t, x_n = origin + n N^{-1}.
// Checks N^{-1} R N and (origin R + t - origin) N against integer indices.
// Tolerance is absolute in grid-index units; require 0 < tolerance < 0.5.
// R must represent an integer unimodular lattice map. Integer entries above
// 2^16 are rejected to keep its determinant evaluation exactly representable.
// No rounding of caller geometry, grid mutation, or operation filtering.
GridOperationCompatibility check_uniform_grid_operation(
    const std::array<int, 3>& dimensions,
    const ModuleBase::Vector3<double>& origin,
    const ModuleBase::Matrix3& direct_rotation,
    const ModuleBase::Vector3<double>& translation,
    double tolerance);

struct GridCandidate
{
    std::array<int, 3> dimensions;
    std::array<int, 3> block_dimensions;
    double volume_ratio = 0.0;
    double node_residual_bound = 0.0;
};

struct GridCandidateSearch
{
    bool input_valid = false;
    std::vector<GridCandidate> candidates;
};

// Advisory search: nondecreasing dimensions, at most 64 increments per axis.
// The caller supplies its real backend block policy (no MPI or grid mutation).
// Search all operations, including node-scale residual bounds; empty/invalid
// operation metadata fails closed. No production mutation or filtering.
GridCandidateSearch recommend_uniform_grids(
    const std::array<int, 3>& base_dimensions,
    const std::function<std::array<int, 3>(const std::array<int, 3>&)>& block_policy,
    const ModuleBase::Vector3<double>& origin,
    const std::vector<ModuleBase::Matrix3>& rotations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    int max_increment,
    double max_volume_ratio,
    double tolerance);

// Runtime policy: nearest index-space L1 distance, then maximum axis change,
// then lexicographic dimensions. Original compatible mesh is always retained.
// At most 8 indices either way and 5% downward per axis, volume ratio [0.85,1.25].
// Backend blocks are checked without mutating a live mesh or dropping operations.
GridCandidateSearch nearest_uniform_grids(
    const std::array<int, 3>& base_dimensions,
    const std::function<std::array<int, 3>(const std::array<int, 3>&)>& block_policy,
    const ModuleBase::Vector3<double>& origin,
    const std::vector<ModuleBase::Matrix3>& rotations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    double tolerance);
}

#endif
