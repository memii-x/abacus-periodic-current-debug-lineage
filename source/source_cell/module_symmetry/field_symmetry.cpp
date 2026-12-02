#include "field_symmetry.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <set>
#include <stdexcept>

namespace ModuleSymmetry
{
namespace FieldSymmetry
{

std::complex<double> shg_center_sewing_phase(
    const ModuleBase::Vector3<double>& original,
    const ModuleBase::Vector3<double>& rotated,
    const ModuleBase::Matrix3& lattice,
    const double lat0,
    const ModuleBase::Vector3<double>& a)
{
    const ModuleBase::Vector3<double> values[] = {
        original, rotated, a,
        {lattice.e11, lattice.e12, lattice.e13},
        {lattice.e21, lattice.e22, lattice.e23},
        {lattice.e31, lattice.e32, lattice.e33}};
    for (const auto& value : values)
    {
        if (!std::isfinite(value.x) || !std::isfinite(value.y) || !std::isfinite(value.z))
        {
            throw std::invalid_argument("Nonfinite sHG center-sewing metadata");
        }
    }
    const double determinant = lattice.Det();
    if (!std::isfinite(lat0) || lat0 <= 0.0
        || !std::isfinite(determinant) || determinant == 0.0)
    {
        throw std::invalid_argument("Invalid sHG center-sewing lattice");
    }
    const auto displacement = (rotated - original) * lattice;
    const double argument = (a * displacement) * lat0;
    if (!std::isfinite(argument))
    {
        throw std::invalid_argument("Nonfinite sHG center-sewing phase");
    }
    return std::complex<double>(std::cos(argument), std::sin(argument));
}

bool valid_unitary_star_operations(const int operation_count, const int nspin,
    const std::vector<int>& permitted_operations,
    const std::vector<int>& star_operations)
{
    if ((nspin != 1 && nspin != 2 && nspin != 4) || operation_count <= 0 || permitted_operations.empty())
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

std::vector<int> static_unitary_operation_indices(
    const std::vector<ModuleBase::Matrix3>& direct_operations,
    const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& atom_positions_direct,
    const std::vector<std::vector<int>>& rotated_atom_indices,
    const std::vector<ModuleBase::Vector3<double>>& field_directions,
    const double tolerance)
{
    if (direct_operations.empty() || atom_positions_direct.empty() || field_directions.empty()
        || rotated_atom_indices.size() != direct_operations.size()
        || !std::isfinite(tolerance) || tolerance <= 0.0)
    {
        throw std::invalid_argument("Invalid static field-subgroup metadata");
    }
    for (const auto& position : atom_positions_direct)
    {
        if (!std::isfinite(position.x) || !std::isfinite(position.y) || !std::isfinite(position.z))
        {
            throw std::invalid_argument("Invalid static atom position");
        }
    }
    for (const auto& field : field_directions)
    {
        const double norm = field.norm();
        if (!std::isfinite(field.x) || !std::isfinite(field.y) || !std::isfinite(field.z)
            || !std::isfinite(norm) || norm == 0.0)
        {
            throw std::invalid_argument("Invalid static field direction");
        }
    }
    std::vector<int> selected;
    for (std::size_t operation = 0; operation < direct_operations.size(); ++operation)
    {
        const auto& atom_map = rotated_atom_indices[operation];
        if (atom_map.size() != atom_positions_direct.size())
        {
            throw std::invalid_argument("Invalid static field atom-map shape");
        }
        std::set<int> seen;
        for (const int atom : atom_map)
        {
            if (atom < 0 || static_cast<std::size_t>(atom) >= atom_map.size() || !seen.insert(atom).second)
            {
                throw std::invalid_argument("Static field atom map must be a permutation");
            }
        }
        const auto rotation = cartesian_rotation(direct_operations[operation], lattice_vectors);
        bool preserves = true;
        for (const auto& field : field_directions)
        {
            preserves &= preserves_field(rotation, field, tolerance);
            preserves &= has_time_independent_center_sewing(
                atom_positions_direct, atom_map, lattice_vectors, field, tolerance);
        }
        if (preserves) { selected.push_back(operation); }
    }
    if (!valid_unitary_subgroup(direct_operations, selected, tolerance))
    {
        throw std::invalid_argument("Static field/center selection is not a unitary subgroup");
    }
    return selected;
}

bool valid_unitary_geometry(const std::vector<ModuleBase::Matrix3>& operations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const std::vector<int>& permitted, const ModuleBase::Matrix3& lattice,
    const std::vector<ModuleBase::Vector3<double>>& positions,
    const std::vector<int>& types, const std::vector<std::vector<int>>& maps,
    const double tolerance)
{
    if (positions.empty() || types.size() != positions.size()
        || translations.size() != operations.size() || maps.size() != operations.size()
        || !std::isfinite(lattice.Det()) || lattice.Det() == 0.0
        || !valid_unitary_subgroup(operations, permitted, tolerance)) { return false; }
    const auto finite = [](const ModuleBase::Vector3<double>& value) {
        return std::isfinite(value.x) && std::isfinite(value.y) && std::isfinite(value.z);
    };
    const auto integral = [tolerance](const double value) {
        return std::isfinite(value) && std::abs(value - std::round(value)) <= tolerance;
    };
    for (std::size_t atom = 0; atom < positions.size(); ++atom)
    {
        if (!finite(positions[atom]) || types[atom] < 0) { return false; }
    }
    for (const int operation : permitted)
    {
        if (!finite(translations[operation]) || maps[operation].size() != positions.size()) { return false; }
        const auto rotation = cartesian_rotation(operations[operation], lattice);
        const ModuleBase::Matrix3 metric_error = rotation * rotation.Transpose() - ModuleBase::Matrix3();
        if (!finite({metric_error.e11, metric_error.e12, metric_error.e13})
            || !finite({metric_error.e21, metric_error.e22, metric_error.e23})
            || !finite({metric_error.e31, metric_error.e32, metric_error.e33})
            || std::abs(metric_error.e11) > tolerance || std::abs(metric_error.e12) > tolerance
            || std::abs(metric_error.e13) > tolerance || std::abs(metric_error.e21) > tolerance
            || std::abs(metric_error.e22) > tolerance || std::abs(metric_error.e23) > tolerance
            || std::abs(metric_error.e31) > tolerance || std::abs(metric_error.e32) > tolerance
            || std::abs(metric_error.e33) > tolerance) { return false; }
        std::set<int> seen;
        for (std::size_t atom = 0; atom < positions.size(); ++atom)
        {
            const int target = maps[operation][atom];
            if (target < 0 || static_cast<std::size_t>(target) >= positions.size()
                || !seen.insert(target).second || types[atom] != types[target]) { return false; }
            // ABACUS uses row vectors: tau' = tau*g + translation, modulo lattice integers.
            const auto displacement = positions[atom] * operations[operation]
                + translations[operation] - positions[target];
            if (!integral(displacement.x) || !integral(displacement.y)
                || !integral(displacement.z)) { return false; }
            if (operation == 0 && (target != static_cast<int>(atom)
                || !integral(translations[operation].x) || !integral(translations[operation].y)
                || !integral(translations[operation].z))) { return false; }
        }
    }
    return true;
}

bool valid_static_unitary_fields(const std::vector<ModuleBase::Matrix3>& direct_operations,
    const std::vector<int>& permitted_operations, const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& positions,
    const std::vector<std::vector<int>>& atom_maps,
    const std::vector<ModuleBase::Vector3<double>>& fields, const double tolerance)
{
    const double determinant = lattice_vectors.Det();
    if (positions.empty() || fields.empty() || atom_maps.size() != direct_operations.size()
        || !std::isfinite(determinant) || determinant == 0.0
        || !std::isfinite(tolerance) || tolerance <= 0.0
        || !valid_unitary_subgroup(direct_operations, permitted_operations, tolerance)) { return false; }
    for (const auto& position : positions)
    {
        if (!std::isfinite(position.x) || !std::isfinite(position.y) || !std::isfinite(position.z)) { return false; }
    }
    std::vector<ModuleBase::Vector3<double>> directions;
    for (const auto& field : fields)
    {
        if (!std::isfinite(field.x) || !std::isfinite(field.y) || !std::isfinite(field.z)) { return false; }
        const double scale = std::max(std::abs(field.x), std::max(std::abs(field.y), std::abs(field.z)));
        if (scale == 0.0) { directions.push_back(field); }
        else { directions.push_back(field / scale); }
    }
    for (const int operation : permitted_operations)
    {
        const auto& map = atom_maps[operation];
        if (map.size() != positions.size()) { return false; }
        std::set<int> seen;
        for (const int atom : map)
        {
            if (atom < 0 || static_cast<std::size_t>(atom) >= map.size()
                || !seen.insert(atom).second) { return false; }
        }
        const auto rotation = cartesian_rotation(direct_operations[operation], lattice_vectors);
        for (const auto& field : directions)
        {
            if (!preserves_field(rotation, field, tolerance)
                || !has_time_independent_center_sewing(positions, map, lattice_vectors, field, tolerance))
            { return false; }
        }
    }
    return true;
}

std::vector<int> complete_unitary_operation_indices(
    const std::vector<ModuleBase::Matrix3>& operations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const ModuleBase::Matrix3& lattice,
    const std::vector<ModuleBase::Vector3<double>>& positions,
    const std::vector<int>& types,
    const std::vector<std::vector<int>>& maps,
    const std::vector<ModuleBase::Vector3<double>>& fields,
    const double tolerance)
{
    if (operations.empty() || fields.empty() || !std::isfinite(tolerance) || tolerance <= 0.0)
    {
        throw std::invalid_argument("Invalid complete field-subgroup metadata");
    }
    const auto integral = [tolerance](const double value) {
        return std::isfinite(value) && std::abs(value - std::round(value)) <= tolerance;
    };
    const auto same_rotation = [tolerance](const ModuleBase::Matrix3& left,
                                            const ModuleBase::Matrix3& right) {
        const ModuleBase::Matrix3 difference = left - right;
        const ModuleBase::Vector3<double> row1(difference.e11, difference.e12, difference.e13);
        const ModuleBase::Vector3<double> row2(difference.e21, difference.e22, difference.e23);
        const ModuleBase::Vector3<double> row3(difference.e31, difference.e32, difference.e33);
        const double distance = row1.norm2() + row2.norm2() + row3.norm2();
        return std::isfinite(distance) && distance < tolerance * tolerance;
    };
    const ModuleBase::Vector3<double> lattice_rows[] = {
        {lattice.e11, lattice.e12, lattice.e13},
        {lattice.e21, lattice.e22, lattice.e23},
        {lattice.e31, lattice.e32, lattice.e33}};
    for (const auto& row : lattice_rows)
    {
        if (!std::isfinite(row.x) || !std::isfinite(row.y) || !std::isfinite(row.z))
        {
            throw std::invalid_argument("Invalid complete field lattice");
        }
    }
    std::vector<int> all_operations;
    for (std::size_t operation = 0; operation < operations.size(); ++operation)
    {
        all_operations.push_back(static_cast<int>(operation));
    }
    if (!valid_unitary_geometry(operations, translations, all_operations, lattice, positions, types, maps, tolerance))
    {
        throw std::invalid_argument("Invalid complete affine crystal geometry");
    }
    std::vector<ModuleBase::Vector3<double>> directions;
    for (const auto& field : fields)
    {
        const double scale = std::max(std::abs(field.x), std::max(std::abs(field.y), std::abs(field.z)));
        if (!std::isfinite(field.x) || !std::isfinite(field.y) || !std::isfinite(field.z) || scale == 0.0)
        {
            throw std::invalid_argument("Invalid complete field direction");
        }
        directions.push_back(field / scale);
    }
    std::vector<int> selected;
    for (const int operation : all_operations)
    {
        const auto rotation = cartesian_rotation(operations[operation], lattice);
        bool preserves = true;
        for (const auto& field : directions)
        {
            preserves &= preserves_field(rotation, field, tolerance);
        }
        if (preserves) { selected.push_back(operation); }
    }
    if (!valid_unitary_subgroup(operations, selected, tolerance))
    {
        throw std::invalid_argument("Complete field selection is not a unitary subgroup");
    }
    // Compose row-vector affine maps in application order: left then right.
    // A rotation-only table cannot establish closure of fractional translations.
    for (const int left : selected)
    {
        for (const int right : selected)
        {
            const auto product = operations[left] * operations[right];
            const auto translation = translations[left] * operations[right] + translations[right];
            int matches = 0;
            for (const int candidate : selected)
            {
                const auto delta = translation - translations[candidate];
                if (!same_rotation(product, operations[candidate])
                    || !integral(delta.x) || !integral(delta.y) || !integral(delta.z)) { continue; }
                bool same_map = true;
                for (std::size_t atom = 0; atom < positions.size(); ++atom)
                {
                    same_map &= maps[right][maps[left][atom]] == maps[candidate][atom];
                }
                if (same_map) { ++matches; }
            }
            if (matches != 1)
            {
                throw std::invalid_argument("Complete affine subgroup has missing or ambiguous composition");
            }
        }
    }
    return selected;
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
