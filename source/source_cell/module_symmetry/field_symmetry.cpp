#include "field_symmetry.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <set>

namespace ModuleSymmetry
{
namespace FieldSymmetry
{

bool valid_unitary_star_operations(const int operation_count, const int nspin,
    const std::vector<int>& permitted_operations,
    const std::vector<int>& star_operations)
{
    if ((nspin != 1 && nspin != 2) || operation_count <= 0 || permitted_operations.empty())
    {
        return false;
    }
    std::set<int> allowed;
    for (const int operation : permitted_operations)
    {
        if (operation < 0 || operation >= operation_count || !allowed.insert(operation).second)
        {
            return false;
        }
    }
    if (allowed.count(0) == 0)
    {
        return false;
    }
    for (const int operation : star_operations)
    {
        if (allowed.count(operation) == 0)
        {
            return false;
        }
    }
    return true;
}

ModuleBase::Matrix3 cartesian_rotation(const ModuleBase::Matrix3& direct_rotation,
                                       const ModuleBase::Matrix3& lattice_vectors)
{
    return lattice_vectors.Inverse() * direct_rotation * lattice_vectors;
}

bool valid_unitary_subgroup(const std::vector<ModuleBase::Matrix3>& operations,
    const std::vector<int>& permitted_operations, const double tolerance)
{
    const std::vector<int> no_members;
    const bool ids_valid = valid_unitary_star_operations(
        operations.size(), 1, permitted_operations, no_members);
    if (!ids_valid || !std::isfinite(tolerance) || tolerance <= 0.0)
    {
        return false;
    }
    const auto equal = [tolerance](const ModuleBase::Matrix3& left,
                                   const ModuleBase::Matrix3& right) {
        const ModuleBase::Matrix3 delta = left - right;
        const ModuleBase::Vector3<double> row1(delta.e11, delta.e12, delta.e13);
        const ModuleBase::Vector3<double> row2(delta.e21, delta.e22, delta.e23);
        const ModuleBase::Vector3<double> row3(delta.e31, delta.e32, delta.e33);
        const double distance2 = row1.norm2() + row2.norm2() + row3.norm2();
        return std::isfinite(distance2) && distance2 < tolerance * tolerance;
    };
    const ModuleBase::Matrix3 identity;
    if (!equal(operations[0], identity))
    {
        return false;
    }
    for (const int left : permitted_operations)
    {
        bool inverse_found = false;
        for (const int right : permitted_operations)
        {
            const ModuleBase::Matrix3 product = operations[left] * operations[right];
            bool product_found = false;
            for (const int candidate : permitted_operations)
            {
                if (equal(product, operations[candidate]))
                {
                    product_found = true;
                    break;
                }
            }
            if (!product_found)
            {
                return false;
            }
            if (equal(product, identity))
            {
                inverse_found = true;
            }
        }
        if (!inverse_found)
        {
            return false;
        }
    }
    return true;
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

bool has_time_independent_center_sewing(
    const std::vector<ModuleBase::Vector3<double>>& atom_positions_direct,
    const std::vector<int>& rotated_atom_indices,
    const ModuleBase::Matrix3& lattice_vectors,
    const ModuleBase::Vector3<double>& field_direction,
    const double tolerance)
{
    assert(tolerance >= 0.0);
    assert(atom_positions_direct.size() == rotated_atom_indices.size());
    const double field_norm = field_direction.norm();
    if (field_norm == 0.0)
    {
        return true;
    }
    for (std::size_t iat = 0; iat < atom_positions_direct.size(); ++iat)
    {
        const int rotated_iat = rotated_atom_indices[iat];
        if (rotated_iat < 0
            || rotated_iat >= static_cast<int>(atom_positions_direct.size()))
        {
            return false;
        }
        const ModuleBase::Vector3<double> center_shift_cart
            = (atom_positions_direct[static_cast<std::size_t>(rotated_iat)]
               - atom_positions_direct[iat])
              * lattice_vectors;
        if (std::abs(center_shift_cart * field_direction) > tolerance * field_norm)
        {
            return false;
        }
    }
    return true;
}

bool build_static_star_map(
    const std::vector<ModuleBase::Vector3<double>>& full_points,
    const std::vector<ModuleBase::Vector3<double>>& representatives,
    const std::vector<ModuleBase::Matrix3>& reciprocal_operations,
    const std::vector<int>& allowed_operations,
    const std::vector<int>& representative_indices,
    const double tolerance,
    std::vector<int>& member_operations,
    std::vector<int>& star_sizes)
{
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || full_points.empty()
        || representatives.empty() || reciprocal_operations.empty()
        || full_points.size() != representative_indices.size()
        || !(reciprocal_operations[0] == ModuleBase::Matrix3())
        || std::find(allowed_operations.begin(), allowed_operations.end(), 0) == allowed_operations.end())
    {
        return false;
    }
    for (const int operation : allowed_operations)
    {
        if (operation < 0 || operation >= static_cast<int>(reciprocal_operations.size()))
        {
            return false;
        }
    }
    const auto equivalent = [tolerance](const ModuleBase::Vector3<double>& left,
                                       const ModuleBase::Vector3<double>& right) {
        const ModuleBase::Vector3<double> delta = left - right;
        return std::isfinite(delta.x) && std::isfinite(delta.y) && std::isfinite(delta.z)
            && std::abs(delta.x - std::round(delta.x)) < tolerance
            && std::abs(delta.y - std::round(delta.y)) < tolerance
            && std::abs(delta.z - std::round(delta.z)) < tolerance;
    };
    std::vector<int> operations(full_points.size(), -1);
    std::vector<int> sizes(representatives.size(), 0);
    for (std::size_t member = 0; member < full_points.size(); ++member)
    {
        const int representative = representative_indices[member];
        if (representative < 0 || representative >= static_cast<int>(representatives.size()))
        {
            return false;
        }
        const ModuleBase::Vector3<double>& target = representatives[representative];
        if (equivalent(full_points[member], target))
        {
            operations[member] = 0;
        }
        else
        {
            for (const int operation : allowed_operations)
            {
                const ModuleBase::Vector3<double> rotated = full_points[member] * reciprocal_operations[operation];
                if (equivalent(rotated, target))
                {
                    operations[member] = operation;
                    break;
                }
            }
        }
        if (operations[member] < 0)
        {
            return false;
        }
        ++sizes[representative];
    }
    if (std::find(sizes.begin(), sizes.end(), 0) != sizes.end())
    {
        return false;
    }
    member_operations.swap(operations);
    star_sizes.swap(sizes);
    return true;
}

} // namespace FieldSymmetry
} // namespace ModuleSymmetry
