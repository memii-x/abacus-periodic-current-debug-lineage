#include "solve_propagation.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#include <iostream>

namespace module_rt
{
#ifdef __MPI
namespace
{
void solve_active_rhs(const Parallel_Orbitals* pv,
                      const int nband,
                      const int nlocal,
                      std::complex<double>* operator_A,
                      const std::complex<double>* operator_B,
                      const std::complex<double>* psi_k_laststep,
                      std::complex<double>* psi_k,
                      const std::vector<bool>* active_mask)
{
    std::complex<double>* tmp_b = new std::complex<double>[pv->nloc_wfc];
    ModuleBase::GlobalFunc::ZEROS(tmp_b, pv->nloc_wfc);

    auto apply_range = [&](const int begin, const int end) {
        ScalapackConnector::gemm('N',
                                 'N',
                                 nlocal,
                                 end - begin,
                                 nlocal,
                                 1.0,
                                 operator_B,
                                 1,
                                 1,
                                 pv->desc,
                                 psi_k_laststep,
                                 1,
                                 begin + 1,
                                 pv->desc_wfc,
                                 0.0,
                                 tmp_b,
                                 1,
                                 begin + 1,
                                 pv->desc_wfc);
    };

    if (active_mask == nullptr)
    {
        apply_range(0, nband);
    }
    else
    {
        int begin = 0;
        while (begin < nband)
        {
            while (begin < nband && !(*active_mask)[begin])
            {
                ++begin;
            }
            int end = begin;
            while (end < nband && (*active_mask)[end])
            {
                ++end;
            }
            if (begin < end)
            {
                apply_range(begin, end);
            }
            begin = end;
        }
    }

    int* ipiv = new int[pv->nloc];
    int info = 0;
    ScalapackConnector::getrf(nlocal, nlocal, operator_A, 1, 1, pv->desc, ipiv, &info);
    if (info != 0)
    {
        ModuleBase::WARNING_QUIT("module_rt::solve_propagation",
                                 "factorization of the propagation operator failed");
    }

    auto solve_range = [&](const int begin, const int end) {
        ScalapackConnector::getrs('N',
                                  nlocal,
                                  end - begin,
                                  operator_A,
                                  1,
                                  1,
                                  pv->desc,
                                  ipiv,
                                  tmp_b,
                                  1,
                                  begin + 1,
                                  pv->desc_wfc,
                                  &info);
        if (info != 0)
        {
            ModuleBase::WARNING_QUIT("module_rt::solve_propagation",
                                     "solution of an active-band propagation block failed");
        }
        ScalapackConnector::geadd('N',
                                  nlocal,
                                  end - begin,
                                  std::complex<double>(1.0, 0.0),
                                  tmp_b,
                                  1,
                                  begin + 1,
                                  pv->desc_wfc,
                                  std::complex<double>(0.0, 0.0),
                                  psi_k,
                                  1,
                                  begin + 1,
                                  pv->desc_wfc);
    };

    if (active_mask == nullptr)
    {
        solve_range(0, nband);
    }
    else
    {
        int begin = 0;
        while (begin < nband)
        {
            while (begin < nband && !(*active_mask)[begin])
            {
                ++begin;
            }
            int end = begin;
            while (end < nband && (*active_mask)[end])
            {
                ++end;
            }
            if (begin < end)
            {
                solve_range(begin, end);
            }
            begin = end;
        }
    }

    delete[] tmp_b;
    delete[] ipiv;
}
} // namespace

void solve_propagation(const Parallel_Orbitals* pv,
                        const int nband,
                        const int nlocal,
                        const double dt,
                        const std::complex<double>* Stmp,
                        const std::complex<double>* Htmp,
                        const std::complex<double>* psi_k_laststep,
                        std::complex<double>* psi_k,
                        const std::vector<bool>* active_mask)
{
    // (1) init A,B and copy Htmp to A & B
    std::complex<double>* operator_A = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(operator_A, pv->nloc);
    BlasConnector::copy(pv->nloc, Htmp, 1, operator_A, 1);

    std::complex<double>* operator_B = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(operator_B, pv->nloc);
    BlasConnector::copy(pv->nloc, Htmp, 1, operator_B, 1);

    const double dt_au = dt / ModuleBase::AU_to_FS;
    
    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (2) compute operator_A & operator_B by GEADD
    // operator_A = Stmp + i*para * Htmp;   beta2 = para = 0.25 * dt
    // operator_B = Stmp - i*para * Htmp;     beta1 = - para = -0.25 * dt
    std::complex<double> alpha = {1.0, 0.0};
    std::complex<double> beta1 = {0.0, -0.25 * dt_au};
    std::complex<double> beta2 = {0.0, 0.25 * dt_au};

    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta2, operator_A, 1, 1, pv->desc);
    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta1, operator_B, 1, 1, pv->desc);
    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // Factor the left operator once, then solve only contiguous active-band
    // blocks. Inactive holes never enter GEMM or the linear solve.
    solve_active_rhs(pv,
                     nband,
                     nlocal,
                     operator_A,
                     operator_B,
                     psi_k_laststep,
                     psi_k,
                     active_mask);
    delete[] operator_A;
    delete[] operator_B;
}

void solve_propagation(const Parallel_Orbitals* pv,
                       const int nband,
                       const int nlocal,
                       const double dt,
                       const std::complex<double>* Stmp,
                       const std::complex<double>* Htmp,
                       const std::complex<double>* P_k, // <--- 接收 P_k
                       const std::complex<double>* psi_k_laststep,
                       std::complex<double>* psi_k,
                       const std::vector<bool>* active_mask)
{
    // Print message for debugging, should be removed later
    std::cout << "Entering solve_propagation with moving gauge P_k..." << std::endl;
    // (1) init A, B and compute HPtmp = Htmp + P_k
    std::complex<double>* operator_A = new std::complex<double>[pv->nloc];
    std::complex<double>* operator_B = new std::complex<double>[pv->nloc];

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

    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta2, operator_A, 1, 1, pv->desc);
    ScalapackConnector::geadd('N', nlocal, nlocal, alpha, Stmp, 1, 1, pv->desc, beta1, operator_B, 1, 1, pv->desc);

    solve_active_rhs(pv,
                     nband,
                     nlocal,
                     operator_A,
                     operator_B,
                     psi_k_laststep,
                     psi_k,
                     active_mask);
    delete []operator_A;
    delete []operator_B;
}
#endif // __MPI
} // namespace module_rt
