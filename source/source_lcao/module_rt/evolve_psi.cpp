#include "evolve_psi.h"

#include "band_energy.h"
#include "middle_hamilt.h"
#include "norm_psi.h"
#include "occupied_lowdin.h"
#include "occupied_lowdin_parallel.h"
#include "selected_band_transfer.h"
#include "sewing_timing.h"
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
#include "fixed_sewing_frame.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <complex>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
using ProfileScope = ModuleRT::SewingTiming::PropagationScope;
using ProfilePhase = ModuleRT::SewingTiming::PropagationPhase;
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
void validate_endpoint(const Parallel_Orbitals& layout, const EndpointMatrices* endpoint,
                       const FixedSewingStep* fixed_frame)
{
    // Check optional endpoint presence collectively as well: a rank-local
    // early return here would leave other ranks waiting in the reduction.
    int flags[] = {layout.nloc <= 0 || layout.nrow <= 0 || layout.ncol <= 0,
                   endpoint != nullptr, endpoint == nullptr, 0,
                   fixed_frame != nullptr, fixed_frame == nullptr};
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
    int rows[6] = {};
    int cols[6] = {};
    Cigamx2d(layout.desc[1], scope, topology, 1, 6, flags, 1, rows, cols, -1, -1, -1);
    if (flags[4] && flags[5])
    { throw std::invalid_argument("Fixed frame presence must agree on every AO rank"); }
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
    if (!dense)
    {
        transfer_selected_band_columns(nlocal, bands, full_coefficients, full.desc_wfc,
                                         packed_coefficients, packed.desc_wfc, pack);
        return;
    }
    for (std::size_t i = 0; i < bands.size(); ++i)
    {
        auto* source = pack ? full_coefficients : packed_coefficients;
        auto* target = pack ? packed_coefficients : full_coefficients;
        const int source_col = pack ? bands[i] : static_cast<int>(i);
        const int target_col = pack ? static_cast<int>(i) : bands[i];
        std::copy(source + source_col * nlocal, source + (source_col + 1) * nlocal,
                   target + target_col * nlocal);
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

void validate_fixed_frame(const Parallel_Orbitals& layout, const int basis,
                          const FixedSewingStep* frame, const int propagator,
                          const bool orthonormalize, const bool moving,
                          const EndpointMatrices* endpoint)
{
    int flags[3] = {frame != nullptr,frame == nullptr,0};
    if (frame != nullptr)
    {
        flags[2] = propagator != 3 || !orthonormalize || moving || endpoint == nullptr
                   || frame->connection_ry.size() != static_cast<std::size_t>(basis)
                   || frame->history_connection_ry.size() != static_cast<std::size_t>(basis);
        for (const auto* phases : {&frame->initial_phases,&frame->propagation_phases,&frame->endpoint_phases})
        {
            flags[2] |= phases->size() != static_cast<std::size_t>(basis);
            for (const auto phase : *phases)
            { flags[2] |= !std::isfinite(phase.real()) || !std::isfinite(phase.imag())
                          || std::abs(std::norm(phase)-1.0) > 1e-12; }
        }
        for (const double value : frame->connection_ry) { flags[2] |= !std::isfinite(value); }
        for (const double value : frame->history_connection_ry) { flags[2] |= !std::isfinite(value); }
    }
    int combined[3] = {};
    Parallel_Reduce::reduce_comm(flags,combined,3,MPI_MAX,layout.comm());
    if ((combined[0] && combined[1]) || combined[2])
    { throw std::invalid_argument("Fixed frame requires consistent finite AO phases, CPU CN, occupied orthogonalization and endpoint matrices"); }
    if (frame == nullptr) { return; }
    std::vector<double> values;
    for (const auto* phases : {&frame->initial_phases,&frame->propagation_phases,&frame->endpoint_phases})
    { for (const auto phase : *phases) { values.push_back(phase.real()); values.push_back(phase.imag()); } }
    values.insert(values.end(),frame->connection_ry.begin(),frame->connection_ry.end());
    values.insert(values.end(),frame->history_connection_ry.begin(),frame->history_connection_ry.end());
    std::vector<double> maximum(values.size());
    std::vector<double> minimum(values.size());
    const int count = static_cast<int>(values.size());
    Parallel_Reduce::reduce_comm(values.data(),maximum.data(),count,MPI_MAX,layout.comm());
    Parallel_Reduce::reduce_comm(values.data(),minimum.data(),count,MPI_MIN,layout.comm());
    if (maximum != minimum) { throw std::invalid_argument("Fixed frame differs across AO ranks"); }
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
               orthonormalize, occupied_bands, endpoint, OccupiedOrthSettings{});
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
                const OccupiedOrthSettings& orth_settings)
{
    evolve_psi(nband,nlocal,pv,p_hamilt,psi_k,psi_k_laststep,H_laststep,S_laststep,
               P_k,use_td_moving_gauge,ekb,propagator,ofs_running,print_matrix,
               orthonormalize,occupied_bands,endpoint,orth_settings,nullptr);
}

void evolve_psi(const int nband, const int nlocal, const Parallel_Orbitals* pv,
                hamilt::Hamilt<std::complex<double>>* p_hamilt,
                std::complex<double>* psi_k, std::complex<double>* psi_k_laststep,
                std::complex<double>* H_laststep, std::complex<double>* S_laststep,
                std::complex<double>* P_k, const bool use_td_moving_gauge,
                double* ekb, int propagator, std::ofstream& ofs_running,
                const int print_matrix, const bool orthonormalize,
                const std::vector<int>& occupied_bands, const EndpointMatrices* endpoint,
                const OccupiedOrthSettings& orth_settings, const FixedSewingStep* fixed_frame)
{
#ifdef __MPI
    ProfileScope validation_scope(orth_settings.timing, ProfilePhase::Validation);
    validate_endpoint(*pv, endpoint, fixed_frame);
    if (fixed_frame != nullptr)
    {
        ProfileScope frame_validation_scope(orth_settings.timing, ProfilePhase::FixedFrameValidation);
        validate_fixed_frame(*pv,nlocal,fixed_frame,propagator,orthonormalize,use_td_moving_gauge,endpoint);
    }
    validation_scope.stop();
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
            // A leading occupied block has the same local address as the
            // parent wavefunction. Borrow it only if strides and owners agree.
            bool prefix = true;
            for (int i = 0; i < count; ++i)
            {
                prefix = prefix && occupied_bands[i] == i;
            }
            for (const int field : {0, 1, 2, 4, 5, 6, 7, 8})
            {
                prefix = prefix && packed.desc_wfc[field] == pv->desc_wfc[field];
            }
            if (prefix)
            {
                std::complex<double> empty_input{};
                std::complex<double> empty_output{};
                std::complex<double>* next = packed.nloc_wfc ? psi_k : &empty_output;
                std::complex<double>* left = packed.nloc_wfc ? psi_k_laststep : &empty_input;
                evolve_psi(count, nlocal, &packed, p_hamilt, next, left,
                           H_laststep, S_laststep, P_k, use_td_moving_gauge, ekb,
                           propagator, ofs_running, print_matrix, true, occupied_bands,
                           endpoint, orth_settings, fixed_frame);
                return;
            }
            const std::size_t storage_size = std::max<std::size_t>(1, packed.nloc_wfc);
            std::vector<std::complex<double>> current(storage_size);
            std::vector<std::complex<double>> previous(storage_size);
            {
                ProfileScope transfer_scope(orth_settings.timing, ProfilePhase::SelectedTransfer);
                // Both the CN solve and U times C overwrite the trial buffer.
                transfer_selected(*pv, packed, occupied_bands, psi_k_laststep, previous.data(), true, false);
            }
            std::vector<double> energies(count);
            std::vector<int> all_columns(count);
            for (int i = 0; i < count; ++i)
            {
                all_columns[i] = i;
            }
            evolve_psi(count, nlocal, &packed, p_hamilt, current.data(), previous.data(),
                        H_laststep, S_laststep, P_k, use_td_moving_gauge, energies.data(),
                        propagator, ofs_running, print_matrix, true, all_columns, endpoint, orth_settings,fixed_frame);
            {
                ProfileScope transfer_scope(orth_settings.timing, ProfilePhase::SelectedTransfer);
                transfer_selected(*pv, packed, occupied_bands, psi_k, current.data(), false, false);
            }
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

    ProfileScope buffer_scope(orth_settings.timing, ProfilePhase::PropagationBuffers);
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
    buffer_scope.stop();

    std::vector<std::complex<double>> old_h;
    std::vector<std::complex<double>> old_s;
    std::vector<std::complex<double>> fixed_endpoint_h;
    std::vector<std::complex<double>> fixed_endpoint_s;
    std::vector<std::complex<double>> previous_coefficients;
    std::vector<std::complex<double>> endpoint_row_phases;
    const std::complex<double>* previous_pointer = psi_k_laststep;
    const std::complex<double>* old_h_pointer = H_laststep;
    const std::complex<double>* old_s_pointer = S_laststep;
    const std::complex<double>* orthogonalization_overlap = endpoint ? endpoint->s.p : s_mat.p;
    if (fixed_frame != nullptr)
    {
        ProfileScope frame_scope(orth_settings.timing, ProfilePhase::FrameTransform);
        ProfileScope frame_setup_scope(orth_settings.timing, ProfilePhase::FrameSetup);
        std::vector<std::complex<double>> row_phases(pv->nrow);
        std::vector<std::complex<double>> column_phases(pv->ncol);
        std::vector<double> connection(pv->ncol);
        std::vector<double> history_connection(pv->ncol);
        std::vector<std::complex<double>> initial_row_phases(pv->nrow);
        endpoint_row_phases.resize(pv->nrow);
        for (int row = 0; row < pv->nrow; ++row)
        {
            const int global = pv->local2global_row(row);
            row_phases[row] = fixed_frame->propagation_phases[global];
            initial_row_phases[row] = fixed_frame->initial_phases[global];
            endpoint_row_phases[row] = fixed_frame->endpoint_phases[global];
        }
        for (int col = 0; col < pv->ncol; ++col)
        {
            const int global = pv->local2global_col(col);
            column_phases[col] = fixed_frame->propagation_phases[global];
            connection[col] = fixed_frame->connection_ry[global];
            history_connection[col] = fixed_frame->history_connection_ry[global];
        }
        old_h.assign(H_laststep,H_laststep+pv->nloc);
        old_s.assign(S_laststep,S_laststep+pv->nloc);
        frame_setup_scope.stop();
        {
            ProfileScope operator_scope(orth_settings.timing, ProfilePhase::FrameCurrentOperators);
            fixed_sewing_frame_operators(row_phases,column_phases,connection,hamiltonian_storage,overlap_storage);
        }
        {
            ProfileScope operator_scope(orth_settings.timing, ProfilePhase::FrameHistoryOperators);
            fixed_sewing_frame_operators(row_phases,column_phases,history_connection,old_h,old_s);
        }
        old_h_pointer = old_h.data();
        old_s_pointer = old_s.data();
        ProfileScope endpoint_frame_scope(orth_settings.timing, ProfilePhase::FrameEndpointOperators);
        fixed_endpoint_h.assign(endpoint->h.p,endpoint->h.p+pv->nloc);
        fixed_endpoint_s.assign(endpoint->s.p,endpoint->s.p+pv->nloc);
        for (int col = 0; col < pv->ncol; ++col)
        { column_phases[col] = fixed_frame->endpoint_phases[pv->local2global_col(col)]; }
        fixed_sewing_frame_operators(endpoint_row_phases,column_phases,connection,fixed_endpoint_h,fixed_endpoint_s);
        orthogonalization_overlap = fixed_endpoint_s.data();
        endpoint_frame_scope.stop();
        ProfileScope coefficient_scope(orth_settings.timing, ProfilePhase::FrameToFixed);
        const std::size_t coefficient_size = std::max<std::size_t>(1,pv->nloc_wfc);
        previous_coefficients.resize(coefficient_size);
        std::copy(psi_k_laststep,psi_k_laststep+pv->nloc_wfc,previous_coefficients.begin());
        fixed_sewing_frame_coefficients(initial_row_phases,pv->ncol_bands,SewingFrameDirection::ToFixed,previous_coefficients);
        previous_pointer = previous_coefficients.data();
    }

    ProfileScope propagator_buffer_scope(orth_settings.timing, ProfilePhase::PropagationBuffers);
    std::vector<std::complex<double>> propagator_storage(pv->nloc);
    std::complex<double>* U_operator = propagator_storage.data();
    ModuleBase::GlobalFunc::ZEROS(U_operator, pv->nloc);
    propagator_buffer_scope.stop();

    // (1)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief compute H(t+dt/2)
    /// @input H_laststep, Htmp, print_matrix
    /// @output Htmp
    ProfileScope solve_scope(orth_settings.timing, ProfilePhase::Solve);
    if (propagator != 2)
    {
        half_Hmatrix(pv, nband, nlocal, Htmp, Stmp, old_h_pointer, old_s_pointer, ofs_running, print_matrix);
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
        solve_propagation(pv, nband, nlocal, PARAM.inp.td_dt, Stmp, Htmp, previous_pointer, psi_k);
        }
    }
    solve_scope.stop();

    // (4)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    /// @brief normalize psi_k
    /// @input Stmp, psi_not_norm, psi_k, print_matrix
    /// @output psi_k
    if (orthonormalize)
    {
        if (orth_settings.apply || orth_settings.diagnostics)
        {
            OccupiedGramDiagnostics raw;
            occupied_orthonormalize_parallel(*pv, nlocal, nband, orthogonalization_overlap,
                                             occupied_bands, orth_settings.weights, 1e-12,
                                             orth_settings.apply, orth_settings.diagnostics ? &raw : nullptr,
                                             psi_k, orth_settings.timing, orth_settings.workspace);
            report_orth_gram(orth_settings, nband, false, raw);
            if (orth_settings.apply && orth_settings.diagnostics)
            {
                OccupiedGramDiagnostics repaired;
                occupied_orthonormalize_parallel(*pv, nlocal, nband, orthogonalization_overlap,
                                                 occupied_bands, orth_settings.weights, 1e-12,
                                                 false, &repaired, psi_k, orth_settings.timing, orth_settings.workspace);
                report_orth_gram(orth_settings, nband, true, repaired);
            }
        }
    }
    else
    {
        norm_psi(pv, nband, nlocal, orthogonalization_overlap, psi_k, ofs_running, print_matrix);
    }

    // (5)->>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    if (fixed_frame != nullptr)
    {
        ProfileScope frame_scope(orth_settings.timing, ProfilePhase::FrameTransform);
        ProfileScope coefficient_scope(orth_settings.timing, ProfilePhase::FrameToPhysical);
        const std::size_t coefficient_size = std::max<std::size_t>(1,pv->nloc_wfc);
        std::vector<std::complex<double>> physical_coefficients(coefficient_size);
        std::copy(psi_k,psi_k+pv->nloc_wfc,physical_coefficients.begin());
        fixed_sewing_frame_coefficients(endpoint_row_phases,pv->ncol_bands,SewingFrameDirection::ToPhysical,physical_coefficients);
        std::copy(physical_coefficients.begin(),physical_coefficients.begin()+pv->nloc_wfc,psi_k);
    }

    /// @brief compute ekb
    /// @input Htmp, psi_k
    /// @output ekb
    {
        ProfileScope energy_scope(orth_settings.timing, ProfilePhase::BandEnergy);
        compute_ekb(pv, nband, nlocal, endpoint ? endpoint->h.p : Hold, psi_k, ekb, ofs_running);
    }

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
                       const std::vector<int>& occupied_bands,
                       const EndpointMatrices* endpoint)
{
    evolve_psi_tensor<Device>(nband, nlocal, pv, p_hamilt, psi_k, psi_k_laststep,
                              H_laststep, S_laststep, ekb, propagator, ofs_running,
                              print_matrix, use_lapack, cublas_res, orthonormalize,
                              occupied_bands, endpoint, OccupiedOrthSettings{});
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
                       const OccupiedOrthSettings& orth_settings)
{
#ifdef __MPI
    validate_endpoint(*pv, endpoint, nullptr);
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
    // The propagation above already consumed its private averaged Stmp.
    // Replace only this post-propagation temporary, never the input H/S.
    if (post_s != nullptr && (!use_lapack || myid == root_proc))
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
                                                         const OccupiedOrthSettings& orth_settings);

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
                                                         const OccupiedOrthSettings& orth_settings);
#endif // __CUDA

} // namespace module_rt
