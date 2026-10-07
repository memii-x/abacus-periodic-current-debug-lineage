#ifndef FIELD_SYMMETRY_H
#define FIELD_SYMMETRY_H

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

} // namespace FieldSymmetry
} // namespace ModuleSymmetry

#endif
