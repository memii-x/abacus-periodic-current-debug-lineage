#ifndef MODULE_RT_FORCE_RT_OVERLAP_KERNEL_H
#define MODULE_RT_FORCE_RT_OVERLAP_KERNEL_H

#include <complex>
#include <map>
#include <vector>
#include "overlap_force_view.h"

class UnitCell;
class K_Vectors;
class Parallel_Orbitals;
namespace ModuleBase { class matrix; template <typename T> class Vector3; }
namespace base_device { struct DEVICE_CPU; }
namespace hamilt { template <typename T, typename Device> class Hamilt; template <typename T> class HContainer; }
namespace module_dm { template <typename T> class Setup_DM; }

namespace module_rt
{
// sHG overlap-force contraction. All density weights and spin/k sums are
// already represented in the supplied full-grid DMK; no additional scaling.
// force starts at zero. Derivatives and phase belong to the physical endpoint.
void force_rt_overlap_kernel(ModuleBase::matrix& force,
    const module_dm::Setup_DM<std::complex<double>>& density,
    hamilt::Hamilt<std::complex<double>,base_device::DEVICE_CPU>& endpoint, const K_Vectors& points,
    Parallel_Orbitals& layout, const UnitCell& cell,
    const std::vector<hamilt::HContainer<double>*>& derivatives,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    const ModuleBase::Vector3<double>& a_ha,
    const ModuleBase::Vector3<double>& electric_field_ry,
    const OverlapForceObserver& observer);

struct OverlapForcePath
{
    std::function<void()> occupied;
    std::vector<double>* increments = nullptr;
};

void force_rt_overlap_kernel(ModuleBase::matrix& force,
    const module_dm::Setup_DM<std::complex<double>>& density,
    hamilt::Hamilt<std::complex<double>,base_device::DEVICE_CPU>& endpoint, const K_Vectors& points,
    Parallel_Orbitals& layout, const UnitCell& cell,
    const std::vector<hamilt::HContainer<double>*>& derivatives,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    const ModuleBase::Vector3<double>& a_ha,
    const ModuleBase::Vector3<double>& electric_field_ry,
    const OverlapForceObserver& observer, const OverlapForcePath& operation);
}
#endif
