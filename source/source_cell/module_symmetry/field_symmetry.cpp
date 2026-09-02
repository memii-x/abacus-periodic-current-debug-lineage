#include "field_symmetry.h"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace ModuleSymmetry
{
namespace FieldSymmetry
{

ModuleBase::Matrix3 cartesian_rotation(const ModuleBase::Matrix3& direct_rotation,
                                       const ModuleBase::Matrix3& lattice_vectors)
{
    return lattice_vectors.Inverse() * direct_rotation * lattice_vectors;
}

bool preserves_field(const ModuleBase::Matrix3& rotation,
                     const ModuleBase::Vector3<double>& field_direction,
                     const double tolerance)
{
    assert(tolerance >= 0.0);
    const double norm = field_direction.norm();
    if (norm == 0.0)
    {
        return true;
    }
    const ModuleBase::Vector3<double> rotated = field_direction * rotation;
    return (rotated - field_direction).norm() <= tolerance * norm;
}

std::vector<int> preserving_operation_indices(const ModuleBase::Matrix3* direct_rotations,
                                              const int operation_count,
                                              const ModuleBase::Matrix3& lattice_vectors,
                                              const ModuleBase::Vector3<double>& field_direction,
                                              const double tolerance)
{
    assert(direct_rotations != nullptr);
    assert(operation_count > 0);
    std::vector<int> selected;
    for (int index = 0; index < operation_count; ++index)
    {
        const ModuleBase::Matrix3 rotation = cartesian_rotation(direct_rotations[index], lattice_vectors);
        if (preserves_field(rotation, field_direction, tolerance))
        {
            selected.push_back(index);
        }
    }
    // The identity operation is the anchor used by the star-restoration map
    // (operation id 0 means "leave the representative untouched").  Crystal
    // symmetry normally stores it first, but make that contract explicit so a
    // reordered framework operation table cannot rotate the representative.
    const auto identity = std::find(selected.begin(), selected.end(), 0);
    if (identity != selected.end() && identity != selected.begin())
    {
        selected.erase(identity);
        selected.insert(selected.begin(), 0);
    }
    return selected;
}

} // namespace FieldSymmetry
} // namespace ModuleSymmetry
