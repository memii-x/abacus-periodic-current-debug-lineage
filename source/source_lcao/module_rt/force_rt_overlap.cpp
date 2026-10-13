#include "force_rt_overlap.h"
#include "force_rt_overlap_kernel.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "td_info.h"

template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<std::complex<double>>& dmat,
                     hamilt::Hamilt<std::complex<double>>* p_hamilt,
                     const K_Vectors& kv,
                     Parallel_Orbitals& pv,
                     UnitCell& ucell,
                     const module_rt::OverlapForceObserver& observer)
{
#ifdef __MPI
    TD_info* td_info = TD_info::td_vel_op;
    const auto derivatives = td_info->get_grad_overlap();
    const auto& phase = td_info->get_phase_hybrid();
    const auto& endpoint_a = TD_info::A_prop_ha;
    const ModuleBase::Vector3<double> electric_field_ry = elecstate::H_TDDFT_pw::efield_ha * 2.0;
    module_rt::force_rt_overlap_kernel(foverlap,dmat,*p_hamilt,kv,pv,ucell,
        derivatives,phase,endpoint_a,electric_field_ry,observer);
#endif
}
template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<double>& dmat,
                     hamilt::Hamilt<double>* p_hamilt,
                     const K_Vectors& kv,
                     Parallel_Orbitals& pv,
                     UnitCell& ucell,
                     const module_rt::OverlapForceObserver& observer)
{
    return;
}
