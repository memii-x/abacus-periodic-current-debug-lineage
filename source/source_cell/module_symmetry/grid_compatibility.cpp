#include "grid_compatibility.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <algorithm>
#include <cmath>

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
}
