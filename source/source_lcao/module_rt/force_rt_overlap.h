#ifndef FORCE_RT_OVERLAP_H
#define FORCE_RT_OVERLAP_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_lcao/allocate_dm.h"
#include "source_hamilt/hamilt.h"
#include "overlap_force_view.h"

namespace psi { template <typename T, typename Device> class Psi; }

template <typename T>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<T>& dmat,
                     hamilt::Hamilt<T>* p_hamilt,
                     const K_Vectors& kv,
                     Parallel_Orbitals& pv,
                     UnitCell& ucell,
                     const module_rt::OverlapForceObserver& observer);


// Only ordinary full-grid CPU spinor and scalar AO paths can opt in. Other instantiations
// and observer-equipped calls retain the distributed overlap implementation.
template <typename T>
bool try_occupied_overlap(ModuleBase::matrix&, const module_dm::Setup_DM<T>&, hamilt::Hamilt<T>*,
                          const K_Vectors&, Parallel_Orbitals&, UnitCell&, const psi::Psi<T, base_device::DEVICE_CPU>&,
                          const ModuleBase::matrix&, bool)
{
    return false;
}

#ifdef __MPI
template <>
bool try_occupied_overlap(ModuleBase::matrix&, const module_dm::Setup_DM<std::complex<double>>&,
                          hamilt::Hamilt<std::complex<double>>*, const K_Vectors&, Parallel_Orbitals&,
                          UnitCell&, const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>&,
                          const ModuleBase::matrix&, bool);
#endif

#endif
