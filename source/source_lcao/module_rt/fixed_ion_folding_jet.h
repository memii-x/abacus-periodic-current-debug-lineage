#ifndef MODULE_RT_FIXED_ION_FOLDING_JET_H
#define MODULE_RT_FIXED_ION_FOLDING_JET_H

#include <array>
#include <complex>
#include <vector>

namespace ModuleBase
{
class Matrix3;
template <typename T> class Vector3;
}

namespace hamilt
{
template <typename T> class HContainer;
}

namespace module_rt
{
// Reference only: constant real-space blocks and fixed lattice, A_dot=-E.
// Output is value plus three TRUE time derivatives, with owned local buffers.
// hk_type=0 row-major, 1 column-major; no padding, gather or MPI collective.
template <typename T>
std::array<std::vector<std::complex<double>>, 4> fixed_ion_folding_jet(
    const hamilt::HContainer<T>& real_space,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type);
}

#endif
