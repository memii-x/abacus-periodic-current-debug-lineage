#ifndef FIELD_SYMMETRY_H
#define FIELD_SYMMETRY_H

#include <complex>
#include <vector>

namespace ModuleBase
{
class Matrix3;
template <class T> class Vector3;
}

namespace ModuleSymmetry
{
namespace FieldSymmetry
{

bool valid_unitary_star_operations(int operation_count, int nspin,
    const std::vector<int>& permitted_operations,
    const std::vector<int>& star_operations);

bool valid_unitary_subgroup(const std::vector<ModuleBase::Matrix3>& operations,
    const std::vector<int>& permitted_operations, double tolerance);

ModuleBase::Matrix3 cartesian_rotation(const ModuleBase::Matrix3& direct_rotation,
                                       const ModuleBase::Matrix3& lattice_vectors);

bool preserves_field(const ModuleBase::Matrix3& cartesian_rotation,
                     const ModuleBase::Vector3<double>& field_direction,
                     double tolerance);

std::vector<int> preserving_operation_indices(const ModuleBase::Matrix3* direct_rotations,
                                              int operation_count,
                                              const ModuleBase::Matrix3& lattice_vectors,
                                              const ModuleBase::Vector3<double>& field_direction,
                                              double tolerance);

bool has_time_independent_center_sewing(
    const std::vector<ModuleBase::Vector3<double>>& atom_positions_direct,
    const std::vector<int>& rotated_atom_indices,
    const ModuleBase::Matrix3& lattice_vectors,
    const ModuleBase::Vector3<double>& field_direction,
    double tolerance);

// Multiply M0[row=rotated AO, column=original AO] by this sHG phase.
// A is Cartesian in inverse bohr; lattice rows are dimensionless, lat0 is bohr.
// Affine geometry and preservation of A must be established by the caller.
std::complex<double> shg_center_sewing_phase(
    const ModuleBase::Vector3<double>& original_center_direct,
    const ModuleBase::Vector3<double>& rotated_center_direct,
    const ModuleBase::Matrix3& lattice_vectors,
    double lat0_bohr,
    const ModuleBase::Vector3<double>& a_cartesian_ha);

std::vector<int> static_unitary_operation_indices(
    const std::vector<ModuleBase::Matrix3>& direct_operations,
    const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& atom_positions_direct,
    const std::vector<std::vector<int>>& rotated_atom_indices,
    const std::vector<ModuleBase::Vector3<double>>& field_directions,
    double tolerance);

// Actual runtime vectors may be zero, unlike initial direction selection.
// Validate the current affine crystal map before rounding return lattices.
bool valid_unitary_geometry(const std::vector<ModuleBase::Matrix3>& direct_operations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const std::vector<int>& permitted_operations, const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& positions,
    const std::vector<int>& atom_types, const std::vector<std::vector<int>>& atom_maps,
    double tolerance);

// Experimental planner: preserving the field alone does not certify finite-A
// propagation. ESolver only uses this selection with the explicit fixed-frame
// opt-in; conservative default selection remains separate.
std::vector<int> complete_unitary_operation_indices(
    const std::vector<ModuleBase::Matrix3>& direct_operations,
    const std::vector<ModuleBase::Vector3<double>>& translations,
    const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& positions,
    const std::vector<int>& atom_types,
    const std::vector<std::vector<int>>& atom_maps,
    const std::vector<ModuleBase::Vector3<double>>& field_directions,
    double tolerance);

bool valid_static_unitary_fields(const std::vector<ModuleBase::Matrix3>& direct_operations,
    const std::vector<int>& permitted_operations, const ModuleBase::Matrix3& lattice_vectors,
    const std::vector<ModuleBase::Vector3<double>>& atom_positions_direct,
    const std::vector<std::vector<int>>& rotated_atom_indices,
    const std::vector<ModuleBase::Vector3<double>>& fields, double tolerance);

// Rebuild after the final representatives are fixed. Operation ids refer to
// the original crystal table, not a compacted subgroup table. Outputs are
// replaced only on success; identity must be operation 0.
bool build_static_star_map(
    const std::vector<ModuleBase::Vector3<double>>& full_points,
    const std::vector<ModuleBase::Vector3<double>>& representatives,
    const std::vector<ModuleBase::Matrix3>& reciprocal_operations,
    const std::vector<int>& allowed_operations,
    const std::vector<int>& representative_indices,
    double tolerance,
    std::vector<int>& member_operations,
    std::vector<int>& star_sizes);

} // namespace FieldSymmetry
} // namespace ModuleSymmetry

#endif
