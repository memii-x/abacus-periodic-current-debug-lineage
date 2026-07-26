/**
 * @file norm_psi.h
 * @brief normalize the wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef NORM_PSI_H
#define NORM_PSI_H

#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_lcao/module_rt/kernels/cublasmp_context.h"

#include <complex>
#include <vector>

namespace module_rt
{
#ifdef __MPI
struct PsiMetric
{
    double max_diag_deviation = 0.0;
    double max_offdiag = 0.0;
    double max_offdiag_initial_occ_oo = 0.0;
    double max_offdiag_initial_occ_ou = 0.0;
    double max_offdiag_zero_weight_uu = 0.0;
    double trace_real_deviation = 0.0;
    double trace_imag = 0.0;
};

/**
 * @brief Measure C^\dagger S C without modifying the wave function.
 *
 * The returned values are reduced over all MPI ranks for one k point.
 */
PsiMetric measure_psi_metric(const Parallel_Orbitals* pv,
                             const int nband,
                             const int nlocal,
                             const std::complex<double>* overlap,
                             const std::complex<double>* psi_k,
                             const std::vector<bool>& initial_occupied);

/**
 *  @brief normalize the wave function
 *
 * @param[in] pv information of parallel
 * @param[in] nband number of bands
 * @param[in] nlocal number of orbitals
 * @param[in] Stmp overlap matrix
 * @param[in] psi_k psi of this step
 * @param[in] print_matirx print internal matrix or not
 * @param[out] psi_k psi of this step after normalization
 */
void norm_psi(const Parallel_Orbitals* pv,
              const int nband,
              const int nlocal,
              const std::complex<double>* Stmp,
              std::complex<double>* psi_k,
              std::ofstream& ofs_running,
              const int print_matrix);

void norm_psi_tensor(const Parallel_Orbitals* pv,
                     const int nband,
                     const int nlocal,
                     const ct::Tensor& Stmp,
                     ct::Tensor& psi_k,
                     std::ofstream& ofs_running,
                     const int print_matrix,
                     CublasMpResources& cublas_res);

template <typename Device>
void norm_psi_tensor_lapack(const Parallel_Orbitals* pv,
                            const int nband,
                            const int nlocal,
                            const ct::Tensor& Stmp,
                            ct::Tensor& psi_k,
                            std::ofstream& ofs_running,
                            const int print_matrix);

#endif // __MPI
} // namespace module_rt

#endif
