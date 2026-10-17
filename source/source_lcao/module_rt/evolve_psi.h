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
#include "source_lcao/module_rt/kernels/cublasmp_context.h"
#include <iosfwd>
#include <vector>

namespace ModuleRT
{
class SewingTiming;
}

namespace module_rt
{
struct FixedSewingStep;
#ifdef __MPI
// All ranks on the basis BLACS grid reject unsupported empty full H/S blocks.
// Empty selected RHS blocks remain supported by the CPU packing path.
void validate_propagation_basis(const Parallel_Orbitals& layout);
#endif

// Borrowed, local block-cyclic endpoint matrices on the propagation basis grid.
// This pair is used only after propagation; it does not change its generator.
struct EndpointMatrices
{
    hamilt::MatrixBlock<std::complex<double>> h;
    hamilt::MatrixBlock<std::complex<double>> s;
};

struct OccupiedOrthSettings
{
    bool apply = true;
    bool diagnostics = false;
    int electronic_step = 0;
    int scf_iteration = 0;
    int k_index = 0;
    std::vector<double> weights;
    std::ostream* diagnostic_output = nullptr;
    ModuleRT::SewingTiming* timing = nullptr;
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
                const bool orthonormalize,
                const std::vector<int>& occupied_bands,
                const EndpointMatrices* endpoint);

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
                const bool orthonormalize,
                const std::vector<int>& occupied_bands,
                const EndpointMatrices* endpoint,
                const OccupiedOrthSettings& orth_settings);

// Explicit CPU CN fixed-frame extension. Legacy overloads use nullptr; no
// mutable runtime switch. Returned coefficients and energies are physical.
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
                const bool orthonormalize,
                const std::vector<int>& occupied_bands,
                const EndpointMatrices* endpoint,
                const OccupiedOrthSettings& orth_settings,
                const FixedSewingStep* fixed_frame);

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
                       CublasMpResources& cublas_res,
                       const bool orthonormalize,
                       const std::vector<int>& occupied_bands,
                       const EndpointMatrices* endpoint);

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
                       CublasMpResources& cublas_res,
                       const bool orthonormalize,
                       const std::vector<int>& occupied_bands,
                       const EndpointMatrices* endpoint,
                       const OccupiedOrthSettings& orth_settings);
} // namespace module_rt

#endif
