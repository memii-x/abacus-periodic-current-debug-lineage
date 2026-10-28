#include "evolve_psi.h"

#include "actual_map_defect_parallel.h"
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
#include <cmath>
#include <complex>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
#ifdef __MPI
void validate_propagation_basis(const Parallel_Orbitals& layout)
{
    int failed = layout.nloc <= 0 || layout.nrow <= 0 || layout.ncol <= 0;
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cigamx2d(layout.desc[1], scope, topology, 1, 1, &failed, 1, &row, &col, -1, -1, -1);
    if (failed != 0)
    {
        throw std::invalid_argument("RT propagation requires nonempty full H/S basis blocks on every BLACS rank; reduce the grid or block size");
    }
}

namespace
{
void validate_endpoint(const Parallel_Orbitals& layout, const EndpointMatrices* endpoint)
{
    // Check optional endpoint presence collectively as well: a rank-local
    // early return here would leave other ranks waiting in the reduction.
    int flags[] = {layout.nloc <= 0 || layout.nrow <= 0 || layout.ncol <= 0,
                   endpoint != nullptr, endpoint == nullptr, 0};
    if (endpoint != nullptr)
    {
        for (const auto* block : {&endpoint->h, &endpoint->s})
        {
            if (block->p == nullptr || block->desc == nullptr
                || block->row != static_cast<std::size_t>(layout.nrow)
                || block->col != static_cast<std::size_t>(layout.ncol)
                || !std::equal(block->desc, block->desc + 9, layout.desc))
            {
                flags[3] = 1;
            }
        }
    }
    char scope[] = "All";
    char topology[] = " ";
    int rows[4] = {};
    int cols[4] = {};
    Cigamx2d(layout.desc[1], scope, topology, 1, 4, flags, 1, rows, cols, -1, -1, -1);
    if (flags[0] != 0)
    {
        throw std::invalid_argument("RT propagation requires nonempty full H/S basis blocks on every BLACS rank; reduce the grid or block size");
    }
    if (flags[1] != 0 && flags[2] != 0)
    {
        throw std::invalid_argument("Endpoint H/S presence must agree on every BLACS rank");
    }
    if (flags[3] != 0)
    {
        throw std::invalid_argument("Endpoint H/S must match the local propagation basis layout on every BLACS rank");
    }
}

void validate_midpoint(const Parallel_Orbitals& layout, const MidpointMatrices* midpoint)
{
    // Keep the historical path free of an extra collective.  An enabled
    // midpoint provider is required to pass the same non-null pointer state
    // on every rank; its blocks are then validated collectively below.
    if (midpoint == nullptr)
    {
        return;
    }
    int invalid = layout.nloc <= 0 || layout.nrow <= 0 || layout.ncol <= 0;
    for (const auto* block : {&midpoint->h, &midpoint->s})
    {
        if (block->p == nullptr || block->desc == nullptr
            || block->row != static_cast<std::size_t>(layout.nrow)
            || block->col != static_cast<std::size_t>(layout.ncol)
            || !std::equal(block->desc, block->desc + 9, layout.desc))
        {
            invalid = 1;
        }
    }
    char scope[] = "All";
    char topology[] = " ";
    int rows = 0;
    int cols = 0;
    Cigamx2d(layout.desc[1], scope, topology, 1, 1, &invalid, 1, &rows, &cols, -1, -1, -1);
    if (invalid != 0)
    {
        throw std::invalid_argument("Corrected midpoint H/S must match the local propagation basis layout on every BLACS rank");
    }
}

void validate_selected_bands(const int nband, const std::vector<int>& bands)
{
    if (nband < 0)
    {
        throw std::invalid_argument("Negative propagation band count");
    }
    std::vector<bool> seen(nband, false);
    for (const int band : bands)
    {
        if (band < 0 || band >= nband || seen[band])
        {
            throw std::invalid_argument("Invalid selected propagation band");
        }
        seen[band] = true;
    }
}

void selected_layout(const Parallel_Orbitals& full,
                     const int nlocal,
                     const int count,
                     Parallel_Orbitals& packed)
{
    packed.set(nlocal, nlocal, full.nb, full.desc[1]);
    const int zero = 0;
    const int col = packed.get_coord_col();
    packed.nbands = count;
    packed.ncol_bands = numroc_(&count, &packed.nb, &col, &zero, &packed.dim1);
    packed.nrow_bands = packed.nrow;
    packed.nloc_wfc = static_cast<long>(packed.nrow) * packed.ncol_bands;
    packed.nloc_Eij = packed.nloc;
    const int leading_dimension = std::max(1, packed.nrow);
    packed.set_desc_wfc_Eij(nlocal, count, leading_dimension);
}

void transfer_selected(const Parallel_Orbitals& full,
                       const Parallel_Orbitals& packed,
                       const std::vector<int>& bands,
                       std::complex<double>* full_coefficients,
                       std::complex<double>* packed_coefficients,
                       const bool pack,
                       const bool dense)
{
    const int nlocal = full.desc_wfc[2];
    for (std::size_t i = 0; i < bands.size(); ++i)
    {
        auto* source = pack ? full_coefficients : packed_coefficients;
        auto* target = pack ? packed_coefficients : full_coefficients;
        const int source_col = pack ? bands[i] : static_cast<int>(i);
        const int target_col = pack ? static_cast<int>(i) : bands[i];
        if (dense)
        {
            std::copy(source + source_col * nlocal, source + (source_col + 1) * nlocal,
                       target + target_col * nlocal);
        }
        else
        {
            const int* source_desc = pack ? full.desc_wfc : packed.desc_wfc;
            const int* target_desc = pack ? packed.desc_wfc : full.desc_wfc;
            const int source_start = source_col + 1;
            const int target_start = target_col + 1;
            Cpxgemr2d(nlocal, 1, source, 1, source_start, const_cast<int*>(source_desc),
                       target, 1, target_start, const_cast<int*>(target_desc), full.desc[1]);
        }
    }
}

void report_orth_gram(const OccupiedOrthSettings& settings,
                      const int selected,
                      const bool repaired,
                      const OccupiedGramDiagnostics& metrics)
{
    if (!settings.diagnostics || !metrics.available || settings.diagnostic_output == nullptr)
    {
        return;
    }
    std::ostringstream line;
    line << settings.electronic_step
         << '\t' << settings.scf_iteration << '\t' << settings.k_index
         << '\t' << (repaired ? "repaired" : "raw")
         << '\t' << settings.apply << '\t' << selected
         << std::scientific << std::setprecision(16)
         << '\t' << metrics.max_diagonal_error
         << '\t' << metrics.max_offdiagonal_error
         << '\t' << metrics.frobenius_error
         << '\t' << metrics.weighted_frobenius_error
         << '\t' << metrics.electron_count_error;
    *settings.diagnostic_output << line.str() << '\n';
}
}
#endif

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
                const EndpointMatrices* endpoint)
{
    evolve_psi(nband, nlocal, pv, p_hamilt, psi_k, psi_k_laststep, H_laststep, S_laststep,
               P_k, use_td_moving_gauge, ekb, propagator, ofs_running, print_matrix,
               orthonormalize, occupied_bands, endpoint, OccupiedOrthSettings{}, nullptr);
}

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
                const MidpointMatrices* midpoint)
{
#ifdef __MPI
    validate_endpoint(*pv, endpoint);
    validate_midpoint(*pv, midpoint);
    if (orthonormalize)
    {
        validate_selected_bands(nband, occupied_bands);
        const int count = static_cast<int>(occupied_bands.size());
        if (count != nband)
        {
            ofs_running << "RT_OCCUPIED_PROPAGATION rhs=" << count << " total=" << nband
                        << " backend=CPU" << std::endl;
            if (count == 0)
            {
                return;
            }
            Parallel_Orbitals packed;
            selected_layout(*pv, nlocal, count, packed);
            const std::size_t storage_size = std::max<std::size_t>(1, packed.nloc_wfc);
            std::vector<std::complex<double>> current(storage_size);
            std::vector<std::complex<double>> previous(storage_size);
            transfer_selected(*pv, packed, occupied_bands, psi_k, current.data(), true, false);
            transfer_selected(*pv, packed, occupied_bands, psi_k_laststep, previous.data(), true, false);
            std::vector<double> energies(count);
            std::vector<int> all_columns(count);
            for (int i = 0; i < count; ++i)
            {
                all_columns[i] = i;
            }
            // Packing changes only the RHS descriptor. The full basis H/S
            // grid is unchanged, so the caller's supplied stage remains valid.
            evolve_psi(count, nlocal, &packed, p_hamilt, current.data(), previous.data(),
                        H_laststep, S_laststep, P_k, use_td_moving_gauge, energies.data(),
                        propagator, ofs_running, print_matrix, true, all_columns, endpoint, orth_settings, midpoint);
            transfer_selected(*pv, packed, occupied_bands, psi_k, current.data(), false, false);
            for (int i = 0; i < count; ++i)
            {
                ekb[occupied_bands[i]] = energies[i];
            }
            return;
        }
    }
#endif
    ModuleBase::TITLE("module_rt", "evolve_psi");
    time_t time_start = time(nullptr);

#ifdef __MPI

    hamilt::MatrixBlock<std::complex<double>> h_mat;
    hamilt::MatrixBlock<std::complex<double>> s_mat;
    p_hamilt->matrix(h_mat, s_mat);

    std::vector<std::complex<double>> overlap_storage(pv->nloc);
    std::complex<double>* Stmp = overlap_storage.data();
    ModuleBase::GlobalFunc::ZEROS(Stmp, pv->nloc);
    BlasConnector::copy(pv->nloc, s_mat.p, 1, Stmp, 1);

    std::vector<std::complex<double>> hamiltonian_storage(pv->nloc);
    std::complex<double>* Htmp = hamiltonian_storage.data();
    ModuleBase::GlobalFunc::ZEROS(Htmp, pv->nloc);
    BlasConnector::copy(pv->nloc, h_mat.p, 1, Htmp, 1);

    std::vector<std::complex<double>> energy_hamiltonian_storage(pv->nloc);
    std::complex<double>* Hold = energy_hamiltonian_storage.data();
    ModuleBase::GlobalFunc::ZEROS(Hold, pv->nloc);
    BlasConnector::copy(pv->nloc, h_mat.p, 1, Hold, 1);

    std::vector<std::complex<double>> propagator_storage(pv->nloc);
    std::complex<double>* U_operator = propagator_storage.data();
    ModuleBase::GlobalFunc::ZEROS(U_operator, pv->nloc);

    // (1)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief compute H(t+dt/2)
    /// @input H_laststep, Htmp, print_matrix
    /// @output Htmp
    if (midpoint == nullptr && propagator != 2)
    {
        half_Hmatrix(pv, nband, nlocal, Htmp, Stmp, H_laststep, S_laststep, ofs_running, print_matrix);
    }
    else if (midpoint != nullptr)
    {
        BlasConnector::copy(pv->nloc, midpoint->h.p, 1, Htmp, 1);
        BlasConnector::copy(pv->nloc, midpoint->s.p, 1, Stmp, 1);
    }

    // (2)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    const double timestep = PARAM.inp.td_dt;
    if (propagator != 3)
    {
        /// @brief compute U_operator
        /// @input Stmp, Htmp, print_matrix
        /// @output U_operator
        Propagator prop(propagator, pv, timestep);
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
            solve_propagation(pv, nband, nlocal, timestep, Stmp, Htmp, P_k, psi_k_laststep, psi_k);
        }
        else
        {
        solve_propagation(pv, nband, nlocal, timestep, Stmp, Htmp, psi_k_laststep, psi_k);
        }
    }

    // (4)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief normalize psi_k
    /// @input Stmp, psi_not_norm, psi_k, print_matrix
    /// @output psi_k
    if (orthonormalize)
    {
        if (orth_settings.apply || orth_settings.diagnostics)
        {
            OccupiedGramDiagnostics raw;
            occupied_orthonormalize_parallel(*pv, nlocal, nband, endpoint ? endpoint->s.p : s_mat.p,
                                             occupied_bands, orth_settings.weights, 1e-12,
                                             orth_settings.apply, orth_settings.diagnostics ? &raw : nullptr, psi_k);
            report_orth_gram(orth_settings, nband, false, raw);
            if (orth_settings.apply && orth_settings.diagnostics)
            {
                OccupiedGramDiagnostics repaired;
                occupied_orthonormalize_parallel(*pv, nlocal, nband, endpoint ? endpoint->s.p : s_mat.p,
                                                 occupied_bands, orth_settings.weights, 1e-12,
                                                 false, &repaired, psi_k);
                report_orth_gram(orth_settings, nband, true, repaired);
            }
        }
    }
    else
    {
        norm_psi(pv, nband, nlocal, endpoint ? endpoint->s.p : Stmp, psi_k, ofs_running, print_matrix);
    }

    // (5)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief compute ekb
    /// @input Htmp, psi_k
    /// @output ekb
    compute_ekb(pv, nband, nlocal, endpoint ? endpoint->h.p : Hold, psi_k, ekb, ofs_running);

#endif // __MPI

    time_t time_end = time(nullptr);
    ModuleBase::GlobalFunc::OUT_TIME("evolve_psi", time_start, time_end);

    return;
}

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
                const double timestep_fs,
                const ActualMapDefectCallerContext* compensation)
{
    bool enabled = compensation != nullptr;
#ifdef __MPI
    enabled = actual_map_defect_collective_enabled(*pv, enabled);
#endif
    if (!enabled)
    {
        evolve_psi(nband, nlocal, pv, p_hamilt, psi_k, psi_k_laststep,
            H_laststep, S_laststep, P_k, use_td_moving_gauge, ekb, propagator,
            ofs_running, print_matrix, orthonormalize, occupied_bands, endpoint,
            orth_settings, midpoint);
        return;
    }
#ifdef __MPI
    const bool supported = propagator == 3 && !use_td_moving_gauge
                           && orthonormalize && orth_settings.apply && !orth_settings.diagnostics
                           && endpoint != nullptr && p_hamilt != nullptr
                           && psi_k != nullptr && psi_k_laststep != nullptr && ekb != nullptr
                           && psi_k != psi_k_laststep
                           && H_laststep != nullptr && S_laststep != nullptr;
    const bool has_midpoint = midpoint != nullptr;
    validate_actual_map_defect_call(*pv, nband, nlocal, supported, has_midpoint, print_matrix,
                                     occupied_bands, orth_settings.weights, timestep_fs);
    validate_endpoint(*pv, endpoint);
    validate_midpoint(*pv, midpoint);
    EndpointMatrices current{};
    bool matrix_available = true;
    try
    {
        p_hamilt->matrix(current.h, current.s);
    }
    catch (...)
    {
        matrix_available = false;
    }
    actual_map_defect_require_all(*pv, matrix_available, "Actual-map Hamiltonian matrix access failed");
    validate_endpoint(*pv, &current);

    const int count = static_cast<int>(occupied_bands.size());
    Parallel_Orbitals packed;
    selected_layout(*pv, nlocal, count, packed);
    std::vector<std::complex<double>> stage_h;
    std::vector<std::complex<double>> stage_s;
    std::vector<std::complex<double>> previous;
    std::vector<double> energies;
    bool allocated = true;
    try
    {
        stage_h.assign(current.h.p, current.h.p + pv->nloc);
        stage_s.assign(current.s.p, current.s.p + pv->nloc);
        const std::size_t storage = std::max<std::size_t>(1, packed.nloc_wfc);
        previous.resize(storage);
        energies.resize(count);
    }
    catch (...)
    {
        allocated = false;
    }
    actual_map_defect_require_all(*pv, allocated, "Actual-map caller allocation failed");
    if (midpoint == nullptr)
    {
        half_Hmatrix(pv, nband, nlocal, stage_h.data(), stage_s.data(),
                       H_laststep, S_laststep, ofs_running, print_matrix);
    }
    else
    {
        std::copy(midpoint->h.p, midpoint->h.p + pv->nloc, stage_h.data());
        std::copy(midpoint->s.p, midpoint->s.p + pv->nloc, stage_s.data());
    }
    ActualMapDefectStageMatrices matrices;
    matrices.left_overlap = compensation->left_overlap;
    matrices.stage_hamiltonian = current.h;
    matrices.stage_hamiltonian.p = stage_h.data();
    matrices.stage_overlap = current.s;
    matrices.stage_overlap.p = stage_s.data();
    matrices.endpoint_overlap = endpoint->s;
    validate_actual_map_defect_stage(*pv, nlocal, matrices, timestep_fs, compensation->root_input);

    // Always repack the accepted left state, never the previous SCF candidate.
    transfer_selected(*pv, packed, occupied_bands, psi_k_laststep, previous.data(), true, false);
    ActualMapDefectParallelResult candidate = actual_map_defect_packed_parallel(
        packed, nlocal, count, previous, compensation->root_input);
    // The kernel already performed endpoint Lowdin and checked its Gram. Do
    // not run the legacy raw/repaired diagnostic or normalize a second time.
    compute_ekb(&packed, count, nlocal, endpoint->h.p, candidate.coefficients.data(), energies.data(), ofs_running);
    bool finite_energies = true;
    for (const double energy : energies)
    {
        finite_energies = finite_energies && std::isfinite(energy);
    }
    actual_map_defect_require_all(*pv, finite_energies, "Actual-map candidate energies are nonfinite");
    // Publish only after all validation and calculations have succeeded. The
    // existing transfer helper preserves every nonselected column and order.
    transfer_selected(*pv, packed, occupied_bands, psi_k, candidate.coefficients.data(), false, false);
    for (int i = 0; i < count; ++i)
    {
        ekb[occupied_bands[i]] = energies[i];
    }
    if (compensation->report != nullptr)
    {
        *compensation->report = candidate.report;
    }
#else
    throw std::invalid_argument("Actual-map caller requires the CPU BLACS backend");
#endif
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
                       const std::vector<int>& occupied_bands,
                       const EndpointMatrices* endpoint)
{
    evolve_psi_tensor<Device>(nband, nlocal, pv, p_hamilt, psi_k, psi_k_laststep,
                              H_laststep, S_laststep, ekb, propagator, ofs_running,
                              print_matrix, use_lapack, cublas_res, orthonormalize,
                              occupied_bands, endpoint, OccupiedOrthSettings{}, nullptr);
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
                       const std::vector<int>& occupied_bands,
                       const EndpointMatrices* endpoint,
                       const OccupiedOrthSettings& orth_settings,
                       const MidpointMatrices* midpoint)
{
#ifdef __MPI
    validate_endpoint(*pv, endpoint);
    validate_midpoint(*pv, midpoint);
    if (orthonormalize)
    {
        validate_selected_bands(nband, occupied_bands);
        const int count = static_cast<int>(occupied_bands.size());
        if (!use_lapack && count > 0)
        {
#ifndef __CUBLASMP
            throw std::invalid_argument("Occupied tensor propagation requires LAPACK or cuBLASMp");
#else
            if (ct::DeviceTypeToEnum<Device>::value != ct::DeviceType::GpuDevice
                || !cublas_res.is_initialized)
            {
                throw std::invalid_argument("Occupied distributed tensor propagation requires initialized GPU resources");
            }
            // Existing distributed device kernels require nonempty local
            // blocks. Reject this shape on every grid rank, not just empty
            // ranks, until zero-local device support is validated.
            const int zero = 0;
            for (int col = 0; col < pv->dim1; ++col)
            {
                if (numroc_(&count, &pv->nb, &col, &zero, &pv->dim1) == 0)
                {
                    throw std::invalid_argument("Occupied GPU propagation does not support empty local RHS blocks");
                }
            }
#endif
        }
        if (count != nband)
        {
            if (midpoint != nullptr)
            {
                throw std::invalid_argument("Corrected midpoint propagation does not support packed occupied RHS yet");
            }
            ofs_running << "RT_OCCUPIED_PROPAGATION rhs=" << count << " total=" << nband
                        << " backend=tensor" << std::endl;
            if (count == 0)
            {
                return;
            }
            Parallel_Orbitals packed;
            selected_layout(*pv, nlocal, count, packed);
            const int tensor_bands = use_lapack ? count : packed.ncol_bands;
            const int tensor_rows = use_lapack ? nlocal : packed.nrow;
            const std::size_t storage_size = std::max<std::size_t>(1,
                static_cast<std::size_t>(tensor_bands) * tensor_rows);
            std::vector<std::complex<double>> current(storage_size);
            std::vector<std::complex<double>> previous(storage_size);
            int world_rank = 0;
            int world_size = 0;
            Cblacs_pinfo(&world_rank, &world_size);
            const bool owns_data = !use_lapack || world_rank == 0;
            ct::Tensor full_current;
            ct::Tensor full_previous;
            ct::Tensor full_energies;
            if (owns_data)
            {
                full_current = psi_k.to_device<ct::DEVICE_CPU>();
                full_previous = psi_k_laststep.to_device<ct::DEVICE_CPU>();
                full_energies = ekb.to_device<ct::DEVICE_CPU>();
            }
            if (!use_lapack || owns_data)
            {
                transfer_selected(*pv, packed, occupied_bands, full_current.data<std::complex<double>>(),
                                   current.data(), true, use_lapack);
                transfer_selected(*pv, packed, occupied_bands, full_previous.data<std::complex<double>>(),
                                   previous.data(), true, use_lapack);
            }
            const auto device = ct::DeviceTypeToEnum<Device>::value;
            const ct::TensorShape shape({tensor_bands, tensor_rows});
            ct::Tensor selected_current(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
            ct::Tensor selected_previous(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
            ct::Tensor selected_energies(ct::DataType::DT_DOUBLE, device, ct::TensorShape({count}));
            using CopyComplex = base_device::memory::synchronize_memory_op<std::complex<double>, Device,
                                                                           base_device::DEVICE_CPU>;
            using CopyDouble = base_device::memory::synchronize_memory_op<double, Device,
                                                                         base_device::DEVICE_CPU>;
            const std::size_t coefficient_size = static_cast<std::size_t>(tensor_bands) * tensor_rows;
            if (owns_data && coefficient_size > 0)
            {
                CopyComplex()(selected_current.data<std::complex<double>>(), current.data(), coefficient_size);
                CopyComplex()(selected_previous.data<std::complex<double>>(), previous.data(), coefficient_size);
            }
            std::vector<int> all_columns(count);
            for (int i = 0; i < count; ++i)
            {
                all_columns[i] = i;
            }
            evolve_psi_tensor<Device>(count, nlocal, &packed, p_hamilt, selected_current,
                                      selected_previous, H_laststep, S_laststep, selected_energies,
                                      propagator, ofs_running, print_matrix, use_lapack, cublas_res,
                                      true, all_columns, endpoint, orth_settings);
            if (owns_data)
            {
                auto corrected = selected_current.to_device<ct::DEVICE_CPU>();
                transfer_selected(*pv, packed, occupied_bands, full_current.data<std::complex<double>>(),
                                   corrected.data<std::complex<double>>(), false, use_lapack);
                auto selected_energy_host = selected_energies.to_device<ct::DEVICE_CPU>();
                for (int i = 0; i < count; ++i)
                {
                    full_energies.data<double>()[occupied_bands[i]] = selected_energy_host.data<double>()[i];
                }
                const std::size_t full_size = use_lapack ? static_cast<std::size_t>(nband) * nlocal : pv->nloc_wfc;
                if (full_size > 0)
                {
                    CopyComplex()(psi_k.data<std::complex<double>>(), full_current.data<std::complex<double>>(), full_size);
                }
                CopyDouble()(ekb.data<double>(), full_energies.data<double>(), nband);
            }
            return;
        }
    }
#endif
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
    if ((orthonormalize || endpoint != nullptr) && use_lapack)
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
    std::complex<double>* midpoint_h_src = nullptr;
    std::complex<double>* midpoint_s_src = nullptr;

    module_rt::Matrix_g<std::complex<double>> h_mat_g, s_mat_g;
    module_rt::Matrix_g<std::complex<double>> midpoint_h_mat_g, midpoint_s_mat_g;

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

    if (midpoint != nullptr)
    {
        if (use_lapack && num_procs > 1)
        {
            gatherMatrix(myid, root_proc, midpoint->h, midpoint_h_mat_g);
            gatherMatrix(myid, root_proc, midpoint->s, midpoint_s_mat_g);
            midpoint_h_src = myid == root_proc ? midpoint_h_mat_g.p.get() : nullptr;
            midpoint_s_src = myid == root_proc ? midpoint_s_mat_g.p.get() : nullptr;
        }
        else
        {
            midpoint_h_src = midpoint->h.p;
            midpoint_s_src = midpoint->s.p;
        }
    }

    std::complex<double>* post_h = h_src;
    std::complex<double>* post_s = s_src;
    module_rt::Matrix_g<std::complex<double>> endpoint_h_global, endpoint_s_global;
    if (endpoint != nullptr)
    {
        if (use_lapack && num_procs > 1)
        {
            gatherMatrix(myid, root_proc, endpoint->h, endpoint_h_global);
            gatherMatrix(myid, root_proc, endpoint->s, endpoint_s_global);
            post_h = myid == root_proc ? endpoint_h_global.p.get() : nullptr;
            post_s = myid == root_proc ? endpoint_s_global.p.get() : nullptr;
        }
        else
        {
            post_h = endpoint->h.p;
            post_s = endpoint->s.p;
        }
    }

    const int len_HS = use_lapack ? nlocal * nlocal : pv->nloc;

    ct::Tensor Stmp(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    const auto* propagation_s_src = midpoint != nullptr ? midpoint_s_src : s_src;
    const auto* propagation_h_src = midpoint != nullptr ? midpoint_h_src : h_src;

    if (propagation_s_src != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Stmp.data<std::complex<double>>(), propagation_s_src, len_HS);
            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");
        }
    }

    ct::Tensor Htmp(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    if (propagation_h_src != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Htmp.data<std::complex<double>>(), propagation_h_src, len_HS);
            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");
        }
    }

    // (1) Compute H(t+dt/2)
    if (midpoint == nullptr && propagator != 2)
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
    // The propagation above already consumed its private averaged Stmp.
    // Replace only this post-propagation temporary, never the input H/S.
    if (endpoint != nullptr && (!use_lapack || myid == root_proc))
    {
        syncmem_complex_h2d_op()(Stmp.data<std::complex<double>>(), post_s, len_HS);
    }
    if (orthonormalize && (orth_settings.apply || orth_settings.diagnostics))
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
            OccupiedGramDiagnostics raw;
            occupied_orthonormalize_parallel(*pv, nlocal, nband, post_s, occupied_bands,
                                             orth_settings.weights, 1e-12,
                                             orth_settings.apply, orth_settings.diagnostics ? &raw : nullptr,
                                             coefficients.data());
            report_orth_gram(orth_settings, nband, false, raw);
            if (orth_settings.apply && orth_settings.diagnostics)
            {
                OccupiedGramDiagnostics repaired;
                occupied_orthonormalize_parallel(*pv, nlocal, nband, post_s, occupied_bands,
                                                 orth_settings.weights, 1e-12,
                                                 false, &repaired, coefficients.data());
                report_orth_gram(orth_settings, nband, true, repaired);
            }
        }
        else
        {
            int failure = 0;
            if (grid_root)
            {
                try
                {
                    const std::vector<std::complex<double>> overlap(post_s, post_s + len_HS);
                    OccupiedGramDiagnostics raw;
                    occupied_orthonormalize(nlocal, nband, overlap, occupied_bands,
                                            orth_settings.weights, 1e-12,
                                            orth_settings.apply, orth_settings.diagnostics ? &raw : nullptr,
                                            coefficients);
                    report_orth_gram(orth_settings, nband, false, raw);
                    if (orth_settings.apply && orth_settings.diagnostics)
                    {
                        OccupiedGramDiagnostics repaired;
                        occupied_orthonormalize(nlocal, nband, overlap, occupied_bands,
                                                orth_settings.weights, 1e-12,
                                                false, &repaired, coefficients);
                        report_orth_gram(orth_settings, nband, true, repaired);
                    }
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
        if (orth_settings.apply && (!use_lapack || grid_root))
        {
            syncmem_complex_h2d_op()(psi_k.data<std::complex<double>>(), coefficients.data(), coefficient_size);
        }
    }
    else if (!orthonormalize && !use_lapack)
    {
        norm_psi_tensor(pv, nband, nlocal, Stmp, psi_k, ofs_running, print_matrix, cublas_res);
    }
    else if (!orthonormalize && myid == root_proc)
    {
        norm_psi_tensor_lapack<Device>(pv, nband, nlocal, Stmp, psi_k, ofs_running, print_matrix);
    }

    // (5) Compute ekb
    ct::Tensor Hold(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS}));

    // Resync H matrix
    if (post_h != nullptr)
    {
        if (!use_lapack || myid == root_proc)
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            syncmem_complex_h2d_op()(Hold.data<std::complex<double>>(), post_h, len_HS);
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
                                                         const std::vector<int>& occupied_bands,
                                                         const EndpointMatrices* endpoint);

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
                                                         const std::vector<int>& occupied_bands,
                                                         const EndpointMatrices* endpoint,
                                                         const OccupiedOrthSettings& orth_settings,
                                                         const MidpointMatrices* midpoint);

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
                                                         const std::vector<int>& occupied_bands,
                                                         const EndpointMatrices* endpoint);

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
                                                         const std::vector<int>& occupied_bands,
                                                         const EndpointMatrices* endpoint,
                                                         const OccupiedOrthSettings& orth_settings,
                                                         const MidpointMatrices* midpoint);
#endif // __CUDA

} // namespace module_rt
