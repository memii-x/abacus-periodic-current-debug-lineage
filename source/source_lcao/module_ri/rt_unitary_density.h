#ifndef RI_RT_UNITARY_DENSITY_H
#define RI_RT_UNITARY_DENSITY_H

#include "exx_density_state.h"
#include "source_cell/klist.h"
#include <complex>

class Parallel_Orbitals;
class UnitCell;
namespace ModuleSymmetry { class Symmetry_rotation_k; }

namespace RI_2D_Comm
{
// All referenced objects belong to the fixed-ion RT solver and outlive RI.
ExxDensityRestorer<std::complex<double>> make_rt_unitary_density_restorer(
    ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const Parallel_Orbitals& layout,
    const UnitCell& cell, const int nspin, const bool identity);
}
#endif
