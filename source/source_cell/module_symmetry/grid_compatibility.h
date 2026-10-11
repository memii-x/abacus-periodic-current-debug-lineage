#ifndef MODULE_SYMMETRY_GRID_COMPATIBILITY_H
#define MODULE_SYMMETRY_GRID_COMPATIBILITY_H

#include <array>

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
}

#endif
