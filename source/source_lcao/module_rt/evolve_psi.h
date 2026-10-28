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

namespace module_rt
{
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

// Borrowed midpoint matrices for an opt-in corrected propagation step.  Unlike
// EndpointMatrices, these matrices replace the internally averaged H/S in the
// propagator itself; they are already evaluated at the intended midpoint and
// therefore bypass half_Hmatrix.  A null pointer keeps the historical path.
struct MidpointMatrices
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
};

struct ActualMapDefectParallelInput;
struct ActualMapDefectParallelReport;

// Borrowed context present on ALL grid ranks when enabled. Only root_input is
// restricted to BLACS (0,0). The left overlap must match psi_k_laststep's
// physical endpoint frame; S_laststep may instead be common-phase history.
struct ActualMapDefectCallerContext
{
    const ActualMapDefectParallelInput* root_input = nullptr;
    hamilt::MatrixBlock<std::complex<double>> left_overlap{};
    ActualMapDefectParallelReport* report = nullptr;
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
                const OccupiedOrthSettings& orth_settings,
                const MidpointMatrices* midpoint = nullptr);

// Explicit exploratory CPU opt-in only. The old overloads have no new branch
// or collective. In this overload a collectively null context delegates to the
// old implementation unchanged (including its own timestep source). Enabled
// calls use timestep_fs as their sole dt source; the caller passes its td_dt.
// Requires prop=3, fixed gauge, positive equal weights (empty means unit), a
// nonempty agreed selection, endpoint H/S, and orthonormalize && apply. Legacy
// raw/repaired orth diagnostics are rejected: the kernel already normalizes
// the candidate, whose post-compensation Gram is available via report.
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
                const MidpointMatrices* midpoint,
                double timestep_fs,
                const ActualMapDefectCallerContext* compensation);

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
                       const OccupiedOrthSettings& orth_settings,
                       const MidpointMatrices* midpoint = nullptr);
} // namespace module_rt

#endif
