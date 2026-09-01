/**
 * @file evolve_psi.h
 * @brief evolve the wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef ELEC_PSI_H
#define ELEC_PSI_H

#include "source_base/module_container/ATen/core/tensor.h"     // ct::Tensor
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/hamilt.h"
#include "source_lcao/module_hcontainer/hcontainer.h"
#include "source_lcao/module_rt/kernels/cublasmp_context.h"
#include "source_lcao/module_rt/norm_psi.h"

#include <functional>
#include <map>
#include <vector>

namespace module_rt
{
/// Bare real-space matrices and the exact endpoint phase required to evaluate
/// post-propagation quantities at t + dt. The propagation matrices themselves
/// remain at t + dt/2.
struct EndFoldArgs
{
    const hamilt::HContainer<double>* hR = nullptr;
    const hamilt::HContainer<double>* sR = nullptr;
    ModuleBase::Vector3<double> kvec_d;
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>*
        phase_end = nullptr;
    ModuleBase::Vector3<double> cart_At_end;
    std::function<void(std::complex<double>*)> augment_endpoint_h;

    bool is_valid() const
    {
        return hR != nullptr && sR != nullptr && phase_end != nullptr
               && !phase_end->empty();
    }
};

void evolve_psi(const int nband,
                       const int nlocal,
                       const Parallel_Orbitals* pv,
                       hamilt::Hamilt<std::complex<double>>* p_hamilt,
                       std::complex<double>* psi_k,
                       std::complex<double>* psi_k_laststep,
                       std::complex<double>* H_laststep,
                       std::complex<double>* S_laststep,
                       std::complex<double>* P_k,
                       const bool use_td_moving_gauge,
                       double* ekb,
                       int propagator,
                       std::ofstream& ofs_running,
                       const int print_matrix,
                       const EndFoldArgs* end_fold = nullptr,
                       const std::vector<bool>* active_mask = nullptr);

template <typename Device>
void evolve_psi_tensor(const int nband,
                       const int nlocal,
                       const Parallel_Orbitals* pv,
                       hamilt::Hamilt<std::complex<double>>* p_hamilt,
                       ct::Tensor& psi_k,
                       ct::Tensor& psi_k_laststep,
                       ct::Tensor& H_laststep,
                       ct::Tensor& S_laststep,
                       ct::Tensor& ekb,
                       int propagator,
                       std::ofstream& ofs_running,
                       const int print_matrix,
                       const bool use_lapack,
                       CublasMpResources& cublas_res);
} // namespace module_rt

#endif
