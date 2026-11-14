#include "solve_propagation.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#include "source_base/timer.h"

#include <iostream>
#include <algorithm>
#include <vector>

namespace module_rt
{
#ifdef __MPI
template <typename Device>
void solve_propagation_tensor(const int nband,
                              const int nlocal,
                              const double dt,
                              const ct::Tensor& Stmp,
                              const ct::Tensor& Htmp,
                              const ct::Tensor& psi_k_laststep,
                              ct::Tensor& psi_k)
{
    ModuleBase::timer::start("Evolve_elec", "solve_propagation_tensor");
    using Complex = std::complex<double>;
    using ContainerDevice = typename ct::PsiToContainer<Device>::type;
    const ct::DeviceType device = ct::DeviceTypeToEnum<Device>::value;
    const int matrix_size = nlocal * nlocal;
    const double dt_au = dt / ModuleBase::AU_to_FS;
    const Complex plus(0.0, 0.25 * dt_au);
    const Complex minus(0.0, -0.25 * dt_au);
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    const ct::TensorShape matrix_shape({matrix_size});
    const ct::TensorShape pivot_shape({nlocal});
    ct::Tensor denominator(ct::DataType::DT_COMPLEX_DOUBLE, device, matrix_shape);
    ct::Tensor numerator(ct::DataType::DT_COMPLEX_DOUBLE, device, matrix_shape);
    ct::Tensor pivots(ct::DataType::DT_INT, device, pivot_shape);

    ct::kernels::blas_copy<Complex, ContainerDevice>()(
        matrix_size, Stmp.data<Complex>(), 1, denominator.data<Complex>(), 1);
    ct::kernels::blas_axpy<Complex, ContainerDevice>()(
        matrix_size, &plus, Htmp.data<Complex>(), 1, denominator.data<Complex>(), 1);
    ct::kernels::blas_copy<Complex, ContainerDevice>()(
        matrix_size, Stmp.data<Complex>(), 1, numerator.data<Complex>(), 1);
    ct::kernels::blas_axpy<Complex, ContainerDevice>()(
        matrix_size, &minus, Htmp.data<Complex>(), 1, numerator.data<Complex>(), 1);

    ct::kernels::blas_gemm<Complex, ContainerDevice>()('N', 'N', nlocal, nband, nlocal,
        &one, numerator.data<Complex>(), nlocal, psi_k_laststep.data<Complex>(), nlocal,
        &zero, psi_k.data<Complex>(), nlocal);
    ct::kernels::lapack_getrf<Complex, ContainerDevice>()(
        nlocal, nlocal, denominator.data<Complex>(), nlocal, pivots.data<int>());
    ct::kernels::lapack_getrs<Complex, ContainerDevice>()('N', nlocal, nband,
        denominator.data<Complex>(), nlocal, pivots.data<int>(), psi_k.data<Complex>(), nlocal);
    ModuleBase::timer::end("Evolve_elec", "solve_propagation_tensor");
}

template void solve_propagation_tensor<base_device::DEVICE_CPU>(
    const int, const int, const double, const ct::Tensor&, const ct::Tensor&,
    const ct::Tensor&, ct::Tensor&);
#ifdef __CUDA
template void solve_propagation_tensor<base_device::DEVICE_GPU>(
    const int, const int, const double, const ct::Tensor&, const ct::Tensor&,
    const ct::Tensor&, ct::Tensor&);
#endif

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
    std::complex<double>* operator_A = new std::complex<double>[matrix_buffer];
    ModuleBase::GlobalFunc::ZEROS(operator_A, pv->nloc);
    BlasConnector::copy(pv->nloc, Htmp, 1, operator_A, 1);

    std::complex<double>* operator_B = new std::complex<double>[matrix_buffer];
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
    // (3) b = operator_B @ psi_k_laststep
    std::complex<double>* tmp_b = new std::complex<double>[coefficient_buffer];
    ScalapackConnector::gemm('N',
                        'N',
                        nlocal,
                        nband,
                        nlocal,
                        1.0,
                        operator_B,
                        1,
                        1,
                        pv->desc,
                        psi_k_laststep,
                        1,
                        1,
                        pv->desc_wfc,
                        0.0,
                        tmp_b,
                        1,
                        1,
                        pv->desc_wfc);
    //get ipiv
    // PZGESV/PZGETRF require LOCr(M_A)+MB_A, not the local matrix area.
    const std::size_t pivot_count = static_cast<std::size_t>(pv->nrow)+pv->desc[4];
    std::vector<int> ipiv(pivot_count,0);
    int info = 0;
    // (4) solve Ac=b
    ScalapackConnector::gesv(nlocal, nband, operator_A, 1, 1, pv->desc, ipiv.data(), tmp_b, 1, 1, pv->desc_wfc, &info);

    // copy solution to psi_k
    BlasConnector::copy(pv->nloc_wfc, tmp_b, 1, psi_k, 1);

    delete[] tmp_b;
    delete[] operator_A;
    delete[] operator_B;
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
    std::complex<double>* operator_A = new std::complex<double>[matrix_buffer];
    std::complex<double>* operator_B = new std::complex<double>[matrix_buffer];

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

    // ->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    // (3) b = operator_B @ psi_k_laststep
    std::complex<double>* tmp_b = new std::complex<double>[coefficient_buffer];
    ScalapackConnector::gemm('N',
                             'N',
                             nlocal,
                            nband,
                             nlocal,
                             1.0,
                             operator_B,
                            1,
                            1,
                            pv->desc,
                             psi_k_laststep,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                            tmp_b,
                            1,
                            1,
                             pv->desc_wfc);

    // get ipiv
    const std::size_t pivot_count = static_cast<std::size_t>(pv->nrow)+pv->desc[4];
    std::vector<int> ipiv(pivot_count,0);
    int info = 0;

    // (4) solve Ac=b
    ScalapackConnector::gesv(nlocal, nband, operator_A, 1, 1, pv->desc, ipiv.data(), tmp_b, 1, 1, pv->desc_wfc, &info);

    //copy solution to psi_k
    BlasConnector::copy(pv->nloc_wfc, tmp_b, 1, psi_k, 1);

    delete []tmp_b;
    delete []operator_A;
    delete []operator_B;
}
#endif // __MPI
} // namespace module_rt
