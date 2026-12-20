#include "solve_propagation.h"

#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace module_rt
{
#ifdef __MPI
namespace
{
using Complex = std::complex<double>;

void check_propagation_solution(const Parallel_Orbitals& layout, const int info, const Complex* solution)
{
    // INFO can be zero even for a non-finite solution. Empty ranks own no
    // coefficients but must participate before any rank publishes its result.
    const bool nonfinite = info == 0 && !std::all_of(solution, solution + layout.nloc_wfc,
        [](const Complex& value) {
            return std::isfinite(value.real()) && std::isfinite(value.imag());
        });

    // Preserve both signs of INFO in a single reduction over the solve grid.
    int status[] = {std::max(info, 0), -std::min(info, 0), nonfinite};
    if (layout.get_dim0() > 1 || layout.get_dim1() > 1)
    {
        Parallel_Reduce::reduce_comm_in_place(status, 3, MPI_MAX, layout.comm());
    }
    if (status[0] != 0 || status[1] != 0)
    {
        const int failed_info = status[1] != 0 ? -status[1] : status[0];
        throw std::runtime_error("solve_propagation PZGESV info=" + std::to_string(failed_info));
    }
    if (status[2] != 0)
    {
        throw std::runtime_error("solve_propagation PZGESV info=0 non-finite solution");
    }
}
} // namespace

void solve_propagation(const Parallel_Orbitals* pv,
                        const int nband,
                        const int nlocal,
                        const double dt,
                        const std::complex<double>* Stmp,
                        const std::complex<double>* Htmp,
                        const std::complex<double>* psi_k_laststep,
                        std::complex<double>* psi_k)
{
    // (1) init A,B and copy Htmp to A & B
    const std::size_t matrix_buffer = std::max<std::size_t>(1,pv->nloc);
    const std::size_t coefficient_buffer = std::max<std::size_t>(1,pv->nloc_wfc);
    std::vector<Complex> operator_A(matrix_buffer);
    BlasConnector::copy(pv->nloc, Htmp, 1, operator_A.data(), 1);

    std::vector<Complex> operator_B(matrix_buffer);
    BlasConnector::copy(pv->nloc, Htmp, 1, operator_B.data(), 1);

    const double dt_au = dt / ModuleBase::AU_to_FS;
    
    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (2) compute operator_A & operator_B by GEADD
    // operator_A = Stmp + i*para * Htmp;   beta2 = para = 0.25 * dt
    // operator_B = Stmp - i*para * Htmp;     beta1 = - para = -0.25 * dt
    std::complex<double> alpha = {1.0, 0.0};
    std::complex<double> beta1 = {0.0, -0.25 * dt_au};
    std::complex<double> beta2 = {0.0, 0.25 * dt_au};

    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta2, operator_A.data(), 1, 1, pv->desc);
    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta1, operator_B.data(), 1, 1, pv->desc);
    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (3) b = operator_B @ psi_k_laststep
    std::vector<Complex> tmp_b(coefficient_buffer);
    ScalapackConnector::gemm('N',
                        'N',
                        nlocal,
                        nband,
                        nlocal,
                        1.0,
                        operator_B.data(),
                        1,
                        1,
                        pv->desc,
                        psi_k_laststep,
                        1,
                        1,
                        pv->desc_wfc,
                        0.0,
                        tmp_b.data(),
                        1,
                        1,
                        pv->desc_wfc);
    //get ipiv
    // PZGESV/PZGETRF require LOCr(M_A)+MB_A, not the local matrix area.
    const std::size_t pivot_count = static_cast<std::size_t>(pv->nrow)+pv->desc[4];
    std::vector<int> ipiv(pivot_count,0);
    int info = 0;
    // (4) solve Ac=b
    ScalapackConnector::gesv(nlocal, nband, operator_A.data(), 1, 1, pv->desc, ipiv.data(),
                              tmp_b.data(), 1, 1, pv->desc_wfc, &info);
    check_propagation_solution(*pv, info, tmp_b.data());

    // copy solution to psi_k
    BlasConnector::copy(pv->nloc_wfc, tmp_b.data(), 1, psi_k, 1);
}

void solve_propagation(const Parallel_Orbitals* pv,
                       const int nband,
                       const int nlocal,
                       const double dt,
                       const std::complex<double>* Stmp,
                       const std::complex<double>* Htmp,
                       const std::complex<double>* P_k, ///< receives P_k
                       const std::complex<double>* psi_k_laststep,
                       std::complex<double>* psi_k)
{
    // Print message for debugging, should be removed later
    std::cout << "Entering solve_propagation with moving gauge P_k..." << std::endl;
    // (1) init A, B and compute HPtmp = Htmp + P_k
    const std::size_t matrix_buffer = std::max<std::size_t>(1,pv->nloc);
    const std::size_t coefficient_buffer = std::max<std::size_t>(1,pv->nloc_wfc);
    std::vector<Complex> operator_A(matrix_buffer);
    std::vector<Complex> operator_B(matrix_buffer);

    // Add up Htmp and P_k to get the effective Hamiltonian matrix for moving spatial gauge
    for (int i = 0; i < pv->nloc; ++i)
    {
        operator_A[i] = Htmp[i] + P_k[i];
        operator_B[i] = Htmp[i] + P_k[i];
    }

    const double dt_au = dt / ModuleBase::AU_to_FS;

    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (2) compute operator_A & operator_B by GEADD
    // operator_A = Stmp + i*para * (Htmp + P_k);
    // operator_B = Stmp - i*para * (Htmp + P_k);
    std::complex<double> alpha = {1.0, 0.0};
    std::complex<double> beta1 = {0.0, -0.25 * dt_au};
    std::complex<double> beta2 = {0.0, 0.25 * dt_au};

    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta2, operator_A.data(), 1, 1, pv->desc);
    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta1, operator_B.data(), 1, 1, pv->desc);

    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (3) b = operator_B @ psi_k_laststep
    std::vector<Complex> tmp_b(coefficient_buffer);
    ScalapackConnector::gemm('N',
                             'N',
                             nlocal,
                            nband,
                             nlocal,
                             1.0,
                             operator_B.data(),
                            1,
                            1,
                            pv->desc,
                             psi_k_laststep,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                            tmp_b.data(),
                            1,
                            1,
                             pv->desc_wfc);

    // get ipiv
    const std::size_t pivot_count = static_cast<std::size_t>(pv->nrow)+pv->desc[4];
    std::vector<int> ipiv(pivot_count,0);
    int info = 0;

    // (4) solve Ac=b
    ScalapackConnector::gesv(nlocal, nband, operator_A.data(), 1, 1, pv->desc, ipiv.data(),
                              tmp_b.data(), 1, 1, pv->desc_wfc, &info);
    check_propagation_solution(*pv, info, tmp_b.data());

    //copy solution to psi_k
    BlasConnector::copy(pv->nloc_wfc, tmp_b.data(), 1, psi_k, 1);
}
#endif // __MPI
} // namespace module_rt
