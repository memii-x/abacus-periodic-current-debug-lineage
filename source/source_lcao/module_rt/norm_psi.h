/**
 * @file norm_psi.h
 * @brief normalize the wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef NORM_PSI_H
#define NORM_PSI_H

#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_base/matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_lcao/module_rt/kernels/cublasmp_context.h"

#include <complex>
#include <limits>
#include <vector>

namespace module_rt
{
/**
 * @brief Return the leading band count that contains every active occupation.
 *
 * An occupation is active only when its absolute value is strictly greater
 * than occupation_threshold. A non-contiguous active pattern is represented
 * by the prefix ending at the highest active band, so the distributed
 * wave-function columns do not need to be reordered.
 */
int active_band_count(const ModuleBase::matrix& occupations,
                      const int ik,
                      const int total_bands,
                      const double occupation_threshold);

/**
 * @brief Return the exact per-band active mask used by RT propagation.
 *
 * Unlike active_band_count(), this preserves non-contiguous occupation
 * layouts. A band is active iff abs(occupation) is strictly greater than the
 * threshold.
 */
std::vector<bool> active_band_mask(const ModuleBase::matrix& occupations,
                                   const int ik,
                                   const int total_bands,
                                   const double occupation_threshold);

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

struct LowdinStats
{
    bool valid = false;
    double pre_max_diag_deviation = 0.0;
    double pre_max_offdiag = 0.0;
    double lambda_min = std::numeric_limits<double>::max();
    double lambda_max = 0.0;
    double max_transform_deviation = 0.0;
    double elapsed_seconds = 0.0;
    int worst_k = -1;
    int active_bands_min = std::numeric_limits<int>::max();
    int active_bands_max = 0;
    int total_bands = 0;
};

/**
 * @brief Build the symmetric Loewdin transform M^{-1/2}.
 *
 * @param[in,out] metric Column-major Hermitian metric on input; the
 * symmetric inverse square root on output.
 * @throws std::runtime_error if the eigensolve fails or M is not positive
 * definite above eigenvalue_floor.
 */
LowdinStats build_lowdin_transform(std::vector<std::complex<double>>& metric,
                                   const int nband,
                                   const double eigenvalue_floor = 1.0e-12);

/**
 * @brief Build M^{-1/2} without gathering the active band-space matrix.
 *
 * The input metric and output transform use metric_descriptor when supplied,
 * otherwise pv->desc_Eij. This routine is collective over pv->comm().
 */
LowdinStats build_distributed_lowdin_transform(
    const Parallel_Orbitals* pv,
    std::vector<std::complex<double>>& metric,
    const int nband,
    const double eigenvalue_floor,
    const int* metric_descriptor = nullptr);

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
 * @param[in] nband number of active leading bands
 * @param[in] nlocal number of orbitals
 * @param[in] Stmp overlap matrix
 * @param[in] psi_k psi of this step
 * @param[in] print_matirx print internal matrix or not
 * @param[out] psi_k psi of this step after normalization
 */
LowdinStats norm_psi(const Parallel_Orbitals* pv,
                     const int nband,
                     const int nlocal,
                     const std::complex<double>* Stmp,
                     std::complex<double>* psi_k,
                     std::ofstream& ofs_running,
                     const int print_matrix,
                     const std::vector<bool>* active_mask = nullptr);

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
