#ifndef MODULE_RT_TIME_DEPENDENT_FOLDING_THIRD_H
#define MODULE_RT_TIME_DEPENDENT_FOLDING_THIRD_H

#include <complex>
#include <array>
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
struct ThirdTimeDependentFoldingJet
{
    std::vector<std::complex<double>> third_derivative;
};

// Third total time derivative of a folded HContainer. The first three block
// jets are validated by the existing time_dependent_folding_jet path; this
// helper adds the fourth block jet and E-dot-dot phase term without changing
// that established API.
template <typename T>
ThirdTimeDependentFoldingJet time_dependent_folding_third(
    const std::array<const hamilt::HContainer<T>*, 4>& block_derivatives,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows, int local_columns, int hk_type);
}

#endif
