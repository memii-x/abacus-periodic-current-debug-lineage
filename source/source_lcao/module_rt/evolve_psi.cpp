#include "evolve_psi.h"

#include "band_energy.h"
#include "middle_hamilt.h"
#include "norm_psi.h"
#include "occupied_lowdin.h"
#include "occupied_lowdin_parallel.h"
#include "source_base/module_external/blacs_connector.h"
#include "propagator.h"
#include "solve_propagation.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/global_function.h"
#include "source_base/module_container/ATen/kernels/blas.h"   // cuBLAS handle
#include "source_base/module_container/ATen/kernels/lapack.h" // cuSOLVER handle
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"
#include "gather_mat.h"
#include "upsi.h"

#include <algorithm>
#include <complex>
#include <stdexcept>

namespace module_rt
{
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
                const std::vector<int>& occupied_bands)
{
    ModuleBase::TITLE("module_rt", "evolve_psi");
    time_t time_start = time(nullptr);

#ifdef __MPI

    hamilt::MatrixBlock<std::complex<double>> h_mat;
    hamilt::MatrixBlock<std::complex<double>> s_mat;
    p_hamilt->matrix(h_mat, s_mat);

    std::complex<double>* Stmp = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(Stmp, pv->nloc);
    BlasConnector::copy(pv->nloc, s_mat.p, 1, Stmp, 1);

    std::complex<double>* Htmp = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(Htmp, pv->nloc);
    BlasConnector::copy(pv->nloc, h_mat.p, 1, Htmp, 1);

    std::complex<double>* Hold = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(Hold, pv->nloc);
    BlasConnector::copy(pv->nloc, h_mat.p, 1, Hold, 1);

    std::complex<double>* U_operator = new std::complex<double>[pv->nloc];
    ModuleBase::GlobalFunc::ZEROS(U_operator, pv->nloc);

    // (1)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief compute H(t+dt/2)
    /// @input H_laststep, Htmp, print_matrix
    /// @output Htmp
    if (propagator != 2)
    {
        half_Hmatrix(pv, nband, nlocal, Htmp, Stmp, H_laststep, S_laststep, ofs_running, print_matrix);
    }

    // (2)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    if (propagator != 3)
    {
        /// @brief compute U_operator
        /// @input Stmp, Htmp, print_matrix
        /// @output U_operator
        Propagator prop(propagator, pv, PARAM.inp.td_dt);
        prop.compute_propagator(nlocal, Stmp, Htmp, H_laststep, U_operator, ofs_running, print_matrix);
    }

    // (3)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    if (propagator != 3)
    {
        /// @brief apply U_operator to the wave function of the previous step for new wave function
        /// @input U_operator, psi_k_laststep, print_matrix
        /// @output psi_k
        upsi(pv, nband, nlocal, U_operator, psi_k_laststep, psi_k, ofs_running, print_matrix);
    }
    else
    {
        /// @brief solve the propagation equation
        /// @input Stmp, Htmp, psi_k_laststep
        /// @output psi_k
        if (use_td_moving_gauge)
        {
            solve_propagation(pv, nband, nlocal, PARAM.inp.td_dt, Stmp, Htmp, P_k, psi_k_laststep, psi_k);
        }
        else
        {
        solve_propagation(pv, nband, nlocal, PARAM.inp.td_dt, Stmp, Htmp, psi_k_laststep, psi_k);
        }
    }

    // (4)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief normalize psi_k
    /// @input Stmp, psi_not_norm, psi_k, print_matrix
    /// @output psi_k
    if (orthonormalize)
    {
        occupied_lowdin_parallel(*pv, nlocal, nband, s_mat.p, occupied_bands, 1e-12, psi_k);
    }
    else
    {
        norm_psi(pv, nband, nlocal, Stmp, psi_k, ofs_running, print_matrix);
    }

    // (5)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief compute ekb
    /// @input Htmp, psi_k
    /// @output ekb
    compute_ekb(pv, nband, nlocal, Hold, psi_k, ekb, ofs_running);

    delete[] Stmp;
    delete[] Htmp;
    delete[] Hold;
    delete[] U_operator;

#endif // __MPI

    time_t time_end = time(nullptr);
    ModuleBase::GlobalFunc::OUT_TIME("evolve_psi", time_start, time_end);

    return;
}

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
                       const std::vector<int>& occupied_bands)
{
    ModuleBase::TITLE("module_rt", "evolve_psi_tensor");
    time_t time_start = time(nullptr);

    // ct_device_type = ct::DeviceType::CpuDevice or ct::DeviceType::GpuDevice
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    // ct_Device = ct::DEVICE_CPU or ct::DEVICE_GPU
    using ct_Device = typename ct::PsiToContainer<Device>::type;
    // Memory operations
    using syncmem_complex_h2d_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>;

#if ((defined __CUDA) /* || (defined __ROCM) */)
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        // Initialize cuBLAS & cuSOLVER handle
        ct::kernels::createGpuSolverHandle();
        ct::kernels::createGpuBlasHandle();
    }
#endif // __CUDA

#ifdef __MPI
    hamilt::MatrixBlock<std::complex<double>> h_mat, s_mat;
    p_hamilt->matrix(h_mat, s_mat);

    int myid = 0;
    int num_procs = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &num_procs);
    const int root_proc = 0;
    int grid_rows = 0;
    int grid_cols = 0;
    int grid_row = 0;
    int grid_col = 0;
    bool grid_root = false;
    char broadcast_scope[] = "All";
    char broadcast_topology[] = " ";
    if (orthonormalize && use_lapack)
    {
        Cblacs_gridinfo(pv->desc[1], &grid_rows, &grid_cols, &grid_row, &grid_col);
        grid_root = grid_row == 0 && grid_col == 0;
        int invalid_root = grid_root && myid != root_proc ? 1 : 0;
        if (grid_root)
        {
            Cxgebs2d(pv->desc[1], broadcast_scope, broadcast_topology, 1, 1, &invalid_root, 1);
        }
        else
        {
            Cxgebr2d(pv->desc[1], broadcast_scope, broadcast_topology, 1, 1, &invalid_root, 1, 0, 0);
        }
        if (invalid_root || grid_rows * grid_cols != num_procs)
        {
            throw std::invalid_argument("Occupied Lowdin LAPACK requires one world-root BLACS grid");
        }
    }

    std::complex<double>* h_src = nullptr;
    std::complex<double>* s_src = nullptr;

    module_rt::Matrix_g<std::complex<double>> h_mat_g, s_mat_g;

    if (use_lapack)
    {
        if (num_procs == 1)
        {
            h_src = h_mat.p;
            s_src = s_mat.p;
        }
        else
        {
            module_rt::gatherMatrix(myid, 0, h_mat, h_mat_g);
            module_rt::gatherMatrix(myid, 0, s_mat, s_mat_g);
            if (myid == root_proc)
            {
                h_src = h_mat_g.p.get();
                s_src = s_mat_g.p.get();
            }
        }
    }
    else
    {
        h_src = h_mat.p;
        s_src = s_mat.p;
    }

    const int len_HS = use_lapack ? nlocal * nlocal : pv->nloc;

    ct::Tensor Stmp(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    if (s_src != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Stmp.data<std::complex<double>>(), s_src, len_HS);
            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");
        }
    }

    ct::Tensor Htmp(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    if (h_src != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Htmp.data<std::complex<double>>(), h_src, len_HS);
            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");
        }
    }

    // (1) Compute H(t+dt/2)
    if (propagator != 2)
    {
        if (!use_lapack)
        {
            half_Hmatrix_tensor(pv,
                                nband,
                                nlocal,
                                Htmp,
                                Stmp,
                                H_laststep,
                                S_laststep,
                                ofs_running,
                                print_matrix,
                                cublas_res);
        }
        else if (myid == root_proc)
        {
            half_Hmatrix_tensor_lapack<Device>(pv,
                                               nband,
                                               nlocal,
                                               Htmp,
                                               Stmp,
                                               H_laststep,
                                               S_laststep,
                                               ofs_running,
                                               print_matrix);
        }
    }

    ct::Tensor U_operator(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));
    U_operator.zero();

    // (2) Compute U_operator
    Propagator prop(propagator, pv, PARAM.inp.td_dt);
    prop.compute_propagator_tensor<Device>(nlocal,
                                           Stmp,
                                           Htmp,
                                           H_laststep,
                                           U_operator,
                                           ofs_running,
                                           print_matrix,
                                           use_lapack,
                                           cublas_res);

    // (3) Apply U_operator (psi_k = U * psi_last)
    if (!use_lapack)
    {
        upsi_tensor(pv, nband, nlocal, U_operator, psi_k_laststep, psi_k, ofs_running, print_matrix, cublas_res);
    }
    else if (myid == root_proc)
    {
        upsi_tensor_lapack<Device>(pv, nband, nlocal, U_operator, psi_k_laststep, psi_k, ofs_running, print_matrix);
    }

    // (4) Normalize psi_k
    if (orthonormalize)
    {
        const std::size_t coefficient_size = use_lapack
            ? static_cast<std::size_t>(nlocal) * nband : static_cast<std::size_t>(pv->nloc_wfc);
        // Opt-in host adapter also handles device tensors explicitly. It is
        // not a diagonal-normalization fallback or a device-native kernel.
        const std::size_t storage_size = std::max<std::size_t>(1, coefficient_size);
        std::vector<std::complex<double>> coefficients(storage_size);
        if (!use_lapack || grid_root)
        {
            auto host_coefficients = psi_k.to_device<ct::DEVICE_CPU>();
            const auto* source = host_coefficients.data<std::complex<double>>();
            std::copy(source, source + coefficient_size, coefficients.begin());
        }
        if (!use_lapack)
        {
            occupied_lowdin_parallel(*pv, nlocal, nband, s_src, occupied_bands, 1e-12, coefficients.data());
        }
        else
        {
            int failure = 0;
            if (grid_root)
            {
                try
                {
                    const std::vector<std::complex<double>> overlap(s_src, s_src + len_HS);
                    occupied_lowdin(nlocal, nband, overlap, occupied_bands, 1e-12, coefficients);
                }
                catch (const std::exception&)
                {
                    failure = 1;
                }
                Cxgebs2d(pv->desc[1], broadcast_scope, broadcast_topology, 1, 1, &failure, 1);
            }
            else
            {
                Cxgebr2d(pv->desc[1], broadcast_scope, broadcast_topology, 1, 1, &failure, 1, 0, 0);
            }
            if (failure)
            {
                throw std::runtime_error("Occupied Lowdin LAPACK metric diagonalization failed");
            }
        }
        if (!use_lapack || grid_root)
        {
            syncmem_complex_h2d_op()(psi_k.data<std::complex<double>>(), coefficients.data(), coefficient_size);
        }
    }
    else if (!use_lapack)
    {
        norm_psi_tensor(pv, nband, nlocal, Stmp, psi_k, ofs_running, print_matrix, cublas_res);
    }
    else if (myid == root_proc)
    {
        norm_psi_tensor_lapack<Device>(pv, nband, nlocal, Stmp, psi_k, ofs_running, print_matrix);
    }

    // (5) Compute ekb
    ct::Tensor Hold(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    // Resync H matrix
    if (h_src != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Hold.data<std::complex<double>>(), h_src, len_HS);
            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");
        }
    }

    if (!use_lapack)
    {
        compute_ekb_tensor(pv, nband, nlocal, Hold, psi_k, ekb, ofs_running, cublas_res);
    }
    else if (myid == root_proc)
    {
        compute_ekb_tensor_lapack<Device>(pv, nband, nlocal, Hold, psi_k, ekb, ofs_running);
    }
#endif // __MPI

#if ((defined __CUDA) /* || (defined __ROCM) */)
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        // Destroy cuBLAS & cuSOLVER handle
        ct::kernels::destroyGpuSolverHandle();
        ct::kernels::destroyGpuBlasHandle();
    }
#endif // __CUDA

    time_t time_end = time(nullptr);
    ModuleBase::GlobalFunc::OUT_TIME("evolve_psi", time_start, time_end);

    return;
}

// Explicit instantiation of template functions
template void evolve_psi_tensor<base_device::DEVICE_CPU>(const int nband,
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
                                                         const std::vector<int>& occupied_bands);

#if ((defined __CUDA) /* || (defined __ROCM) */)
template void evolve_psi_tensor<base_device::DEVICE_GPU>(const int nband,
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
                                                         const std::vector<int>& occupied_bands);
#endif // __CUDA

} // namespace module_rt
