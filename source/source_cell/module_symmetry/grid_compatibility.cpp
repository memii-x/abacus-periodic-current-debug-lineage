#include "grid_compatibility.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace ModuleSymmetry
{
GridOperationCompatibility check_uniform_grid_operation(
    const std::array<int, 3>& dimensions,
    const ModuleBase::Vector3<double>& origin,
    const ModuleBase::Matrix3& direct_rotation,
    const ModuleBase::Vector3<double>& translation,
    const double tolerance)
{
    GridOperationCompatibility result;
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 0.5)
    {
        return result;
    }
    const double r[3][3] = {
        {direct_rotation.e11, direct_rotation.e12, direct_rotation.e13},
        {direct_rotation.e21, direct_rotation.e22, direct_rotation.e23},
        {direct_rotation.e31, direct_rotation.e32, direct_rotation.e33}};
    const double o[3] = {origin.x, origin.y, origin.z};
    const double t[3] = {translation.x, translation.y, translation.z};
    double integer_r[3][3];
    for (int i = 0; i < 3; ++i)
    {
        if (dimensions[i] <= 0 || !std::isfinite(o[i]) || !std::isfinite(t[i]))
        {
            return result;
        }
        for (int j = 0; j < 3; ++j)
        {
            if (!std::isfinite(r[i][j]) || std::abs(r[i][j]) > 65536.0)
            {
                return result;
            }
            integer_r[i][j] = std::round(r[i][j]);
            if (std::abs(r[i][j] - integer_r[i][j]) > tolerance)
            {
                return result;
            }
        }
    }
    const double determinant =
        integer_r[0][0] * (integer_r[1][1] * integer_r[2][2] - integer_r[1][2] * integer_r[2][1])
        - integer_r[0][1] * (integer_r[1][0] * integer_r[2][2] - integer_r[1][2] * integer_r[2][0])
        + integer_r[0][2] * (integer_r[1][0] * integer_r[2][1] - integer_r[1][1] * integer_r[2][0]);
    if (std::abs(determinant) != 1.0)
    {
        return result;
    }
    // Evaluate the supplied (not rounded) operation. This keeps accepted
    // structural roundoff visible in the reported grid-index residuals.
    for (int j = 0; j < 3; ++j)
    {
        double shift = t[j] - o[j];
        double node_bound = 0.0;
        for (int i = 0; i < 3; ++i)
        {
            const double entry = r[i][j] * dimensions[j] / dimensions[i];
            if (!std::isfinite(entry))
            {
                return result;
            }
            const double residual = std::abs(entry - std::round(entry));
            result.rotation_residual = std::max(result.rotation_residual, residual);
            node_bound += static_cast<double>(dimensions[i] - 1) * residual;
            shift += o[i] * r[i][j];
        }
        const double index_shift = shift * dimensions[j];
        if (!std::isfinite(index_shift))
        {
            return result;
        }
        const double residual = std::abs(index_shift - std::round(index_shift));
        result.translation_residual = std::max(result.translation_residual, residual);
        result.node_residual_bounds[j] = residual + node_bound;
    }
    result.input_valid = true;
    result.rotation_compatible = result.rotation_residual <= tolerance;
    result.translation_compatible = result.translation_residual <= tolerance;
    return result;
}

GridCandidateSearch recommend_uniform_grids(
    const std::array<int, 3>& base_dimensions,
    const std::function<std::array<int, 3>(const std::array<int, 3>&)>& block_policy,
    const ModuleBase::Vector3<double>& origin,
    const std::vector<ModuleBase::Matrix3>& rotations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const int max_increment,
    const double max_volume_ratio,
    const double tolerance)
{
    GridCandidateSearch search;
    if (!block_policy || rotations.empty() || rotations.size() != translations.size()
        || max_increment < 0 || max_increment > 64
        || !std::isfinite(max_volume_ratio) || max_volume_ratio < 1.0)
    {
        return search;
    }
    long double base_volume = 1.0L;
    for (int axis = 0; axis < 3; ++axis)
    {
        if (base_dimensions[axis] <= 0
            || base_dimensions[axis] > std::numeric_limits<int>::max() - max_increment)
        {
            return search;
        }
        base_volume *= base_dimensions[axis];
    }
    if (base_volume > std::numeric_limits<int>::max()) { return search; }
    for (std::size_t op = 0; op < rotations.size(); ++op)
    {
        const auto initial = check_uniform_grid_operation(
            base_dimensions, origin, rotations[op], translations[op], tolerance);
        if (!initial.input_valid) { return search; }
    }
    search.input_valid = true;
    for (int dx = 0; dx <= max_increment; ++dx)
    {
        for (int dy = 0; dy <= max_increment; ++dy)
        {
            for (int dz = 0; dz <= max_increment; ++dz)
            {
                const std::array<int, 3> n = {{base_dimensions[0] + dx,
                    base_dimensions[1] + dy, base_dimensions[2] + dz}};
                const long double volume = static_cast<long double>(n[0]) * n[1] * n[2];
                if (volume > std::numeric_limits<int>::max()) { continue; }
                const long double ratio = volume / base_volume;
                if (ratio > max_volume_ratio) { continue; }
                const auto block_dimensions = block_policy(n);
                if (block_dimensions[0] <= 0 || block_dimensions[1] <= 0 || block_dimensions[2] <= 0)
                {
                    search.input_valid = false;
                    search.candidates.clear();
                    return search;
                }
                if (n[0] % block_dimensions[0] != 0 || n[1] % block_dimensions[1] != 0
                    || n[2] % block_dimensions[2] != 0) { continue; }
                double bound = 0.0;
                bool valid = true;
                for (std::size_t op = 0; op < rotations.size(); ++op)
                {
                    const auto result = check_uniform_grid_operation(
                        n, origin, rotations[op], translations[op], tolerance);
                    bound = std::max(bound, result.max_node_residual_bound());
                    if (!result.compatible() || bound > tolerance)
                    {
                        valid = false;
                        break;
                    }
                }
                if (valid)
                {
                    GridCandidate candidate;
                    candidate.dimensions = n;
                    candidate.block_dimensions = block_dimensions;
                    candidate.volume_ratio = static_cast<double>(ratio);
                    candidate.node_residual_bound = bound;
                    search.candidates.push_back(candidate);
                }
            }
        }
    }
    // Deterministic order: exact integer-volume ordering in long double,
    // then distance from base, then lexicographic dimensions.
    std::sort(search.candidates.begin(), search.candidates.end(),
        [&base_dimensions](const GridCandidate& left, const GridCandidate& right)
        {
            const auto& a = left.dimensions;
            const auto& b = right.dimensions;
            const long double va = static_cast<long double>(a[0]) * a[1] * a[2];
            const long double vb = static_cast<long double>(b[0]) * b[1] * b[2];
            if (va != vb) { return va < vb; }
            long long da = 0;
            long long db = 0;
            for (int i = 0; i < 3; ++i)
            {
                da += a[i] - base_dimensions[i];
                db += b[i] - base_dimensions[i];
            }
            if (da != db) { return da < db; }
            return a < b;
        });
    return search;
}

GridCandidateSearch nearest_uniform_grids(
    const std::array<int, 3>& base,
    const std::function<std::array<int, 3>(const std::array<int, 3>&)>& block_policy,
    const ModuleBase::Vector3<double>& origin,
    const std::vector<ModuleBase::Matrix3>& rotations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const double tolerance)
{
    // Validate metadata using the existing diagnostic; incompatibility is not
    // invalid metadata. One-point search also keeps already-compatible bases.
    const auto initial = recommend_uniform_grids(base, block_policy, origin,
        rotations, translations, 0, 1.0, tolerance);
    if (!initial.input_valid || !initial.candidates.empty()) { return initial; }
    GridCandidateSearch result;
    std::array<int, 3> lower;
    long double original_volume = 1.0L;
    for (int axis = 0; axis < 3; ++axis)
    {
        if (base[axis] > std::numeric_limits<int>::max() - 8) { return result; }
        // Integer arithmetic avoids floor/ceil disagreement near a 5% bound.
        lower[axis] = base[axis] - std::min(8, base[axis] / 20);
        original_volume *= base[axis];
    }
    result.input_valid = true;
    for (int x = lower[0]; x <= base[0] + 8; ++x)
    {
        for (int y = lower[1]; y <= base[1] + 8; ++y)
        {
            for (int z = lower[2]; z <= base[2] + 8; ++z)
            {
                const std::array<int, 3> dimensions = {{x, y, z}};
                const long double volume = static_cast<long double>(x) * y * z;
                if (volume > std::numeric_limits<int>::max()
                    || volume * 100 < original_volume * 85
                    || volume * 100 > original_volume * 125) { continue; }
                // Reuse the exact same node/bound/backend predicate as the
                // read-only diagnostic, with this candidate as a one-point box.
                const auto candidate = recommend_uniform_grids(dimensions, block_policy,
                    origin, rotations, translations, 0, 1.0, tolerance);
                if (!candidate.input_valid)
                {
                    result.input_valid = false;
                    result.candidates.clear();
                    return result;
                }
                if (!candidate.candidates.empty())
                {
                    GridCandidate accepted = candidate.candidates.front();
                    accepted.volume_ratio = static_cast<double>(volume / original_volume);
                    result.candidates.push_back(accepted);
                }
            }
        }
    }
    std::sort(result.candidates.begin(), result.candidates.end(),
        [&base](const GridCandidate& left, const GridCandidate& right)
        {
            int distance_left = 0;
            int distance_right = 0;
            int maximum_left = 0;
            int maximum_right = 0;
            for (int axis = 0; axis < 3; ++axis)
            {
                const int dl = std::abs(left.dimensions[axis] - base[axis]);
                const int dr = std::abs(right.dimensions[axis] - base[axis]);
                distance_left += dl;
                distance_right += dr;
                maximum_left = std::max(maximum_left, dl);
                maximum_right = std::max(maximum_right, dr);
            }
            if (distance_left != distance_right) { return distance_left < distance_right; }
            if (maximum_left != maximum_right) { return maximum_left < maximum_right; }
            return left.dimensions < right.dimensions;
        });
    return result;
}
}
