#ifndef MODULE_RT_TIME_DEPENDENT_FOLDING_JET_H
#define MODULE_RT_TIME_DEPENDENT_FOLDING_JET_H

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
struct TimeDependentFoldingJet
{
    std::array<std::vector<std::complex<double>>, 3> total_derivatives;
    std::vector<std::complex<double>> fixed_phase_second_derivative;
    std::vector<std::complex<double>> phase_shift;
};

// Fixed lattice, independent saved-block TRUE TIME jets HR[0..2], one frame
// and time unit, identical topology/local layout owner. Adot=-E. Total jets
// include the full block/phase product rule; frozen-phase curvature and
// SUM_j Edot_j d/dalpha_j of value are separately returned for stage L2.
// Owned native-layout local buffers; no padding, gather, history or caller.
template <typename T>
TimeDependentFoldingJet time_dependent_folding_jet(
    const std::array<const hamilt::HContainer<T>*, 3>& block_derivatives,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    int local_rows, int local_columns, int hk_type);
}

#endif
