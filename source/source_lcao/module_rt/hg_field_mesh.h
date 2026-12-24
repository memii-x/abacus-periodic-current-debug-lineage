#ifndef ABACUS_HG_FIELD_MESH_H
#define ABACUS_HG_FIELD_MESH_H
#include "hg_fft_it.h"
#include "source_base/vector3.h"
class UnitCell;
class K_Vectors;

namespace hg_fft
{
struct FieldMesh
{
    // A zero direction gives one independent point per line.
    FieldMesh(const UnitCell &, const K_Vectors &, const ModuleBase::Vector3<double> &direction);
    std::vector<int> axes;
    std::vector<Direction> families;
};
} // namespace hg_fft
#endif
