#include "evolve_elec.h"

#include "actual_map_defect_parallel.h"
#include "evolve_psi.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
#ifdef __MPI
namespace
{
bool matches_basis_block(const hamilt::MatrixBlock<std::complex<double>>& block,
                         const Parallel_Orbitals& layout)
{
    return block.p != nullptr && block.desc != nullptr
           && block.row == static_cast<std::size_t>(layout.nrow)
           && block.col == static_cast<std::size_t>(layout.ncol)
           && std::equal(block.desc, block.desc + 9, layout.desc);
}

bool matches_history_tensor(const ct::Tensor& tensor, const int nks,
                            const long local_size, const std::size_t required)
{
    // Live, owning tensors are a caller precondition. Tensor has no public
    // query for the null buffer left behind by its move constructor.
    if (tensor.data_type() != ct::DataType::DT_COMPLEX_DOUBLE
        || tensor.device_type() != ct::DeviceType::CpuDevice)
    {
        return false;
    }
    const auto& shape = tensor.shape();
    const auto& strides = shape.strides();
    if (shape.ndim() != 2 || shape.dim_size(0) != nks || shape.dim_size(1) != local_size
        || strides.size() != 2 || strides[0] != local_size || strides[1] != 1
        || tensor.NumElements() != static_cast<int64_t>(required))
    {
        return false;
    }
    const auto& buffer = tensor.buffer();
    const std::size_t required_bytes = required * sizeof(std::complex<double>);
    return buffer.OwnsMemory() && buffer.GetDeviceType() == ct::DeviceType::CpuDevice
           && buffer.GetAllocatedBytes() >= required_bytes && buffer.data() != nullptr;
}

bool matches_full_psi(const psi::Psi<std::complex<double>>& coefficients,
                      const Parallel_Orbitals& layout, const int nks,
                      const std::size_t required)
{
    return coefficients.get_k_first() && coefficients.get_nk() == nks
           && coefficients.get_nbasis() == layout.nrow
           && coefficients.get_nbands() == layout.ncol_bands
           && coefficients.size() == required && coefficients.get_pointer() != nullptr;
}
}
#endif

template <typename Device>
Evolve_elec<Device>::Evolve_elec(){};
template <typename Device>
Evolve_elec<Device>::~Evolve_elec(){};

template <typename Device>
ct::DeviceType Evolve_elec<Device>::ct_device_type = ct::DeviceTypeToEnum<Device>::value;

// this routine only serves for TDDFT using LCAO basis set
template <typename Device>
void Evolve_elec<Device>::solve_psi(const int& istep,
                                    const int nband,
                                    const int nlocal,
                                    const int& nks,
                                    hamilt::Hamilt<std::complex<double>>* phm,
                                    Parallel_Orbitals& para_orb,
                                    psi::Psi<std::complex<double>>* psi,
                                    psi::Psi<std::complex<double>>* psi_laststep,
                                    ct::Tensor& Hk_laststep,
                                    ct::Tensor& Sk_laststep,
                                    ModuleBase::matrix& ekb,
                                    std::ofstream& ofs_running,
                                    const int propagator,
                                    const bool use_tensor,
                                    const bool use_lapack,
                                    module_rt::TD_MovingGauge* td_mg,
                                    const UnitCell* ucell,
                                    const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                    const bool use_td_moving_gauge,
                                    const bool orthonormalize,
                                    const std::vector<std::vector<int>>& occupied_bands,
                                    const std::vector<std::vector<double>>& occupied_weights,
                                    const bool apply_orthonormalization,
                                    const bool orthonormalization_diagnostics,
                                    const int scf_iteration,
                                    std::ostream* diagnostic_output,
                                    const std::vector<EndpointMatrices>* endpoints,
                                    const std::vector<MidpointMatrices>* midpoints)
{
    ModuleBase::TITLE("Evolve_elec", "solve_psi");
    ModuleBase::timer::start("Evolve_elec", "solve_psi");
    const std::vector<ActualMapDefectCallerContext>* contexts = nullptr;
    const double unused_timestep_fs = 0.0;
    solve_psi_impl(istep, nband, nlocal, nks, phm, para_orb, psi, psi_laststep,
                   Hk_laststep, Sk_laststep, ekb, ofs_running, propagator, use_tensor,
                   use_lapack, td_mg, ucell, kvec_d, use_td_moving_gauge,
                   orthonormalize, occupied_bands, occupied_weights, apply_orthonormalization,
                   orthonormalization_diagnostics, scf_iteration, diagnostic_output,
                   endpoints, midpoints, unused_timestep_fs, contexts);
    ModuleBase::timer::end("Evolve_elec", "solve_psi");
}

template <typename Device>
void Evolve_elec<Device>::solve_psi(const int& istep,
                                    const int nband,
                                    const int nlocal,
                                    const int& nks,
                                    hamilt::Hamilt<std::complex<double>>* phm,
                                    Parallel_Orbitals& para_orb,
                                    psi::Psi<std::complex<double>>* psi,
                                    psi::Psi<std::complex<double>>* psi_laststep,
                                    ct::Tensor& Hk_laststep,
                                    ct::Tensor& Sk_laststep,
                                    ModuleBase::matrix& ekb,
                                    std::ofstream& ofs_running,
                                    const int propagator,
                                    const bool use_tensor,
                                    const bool use_lapack,
                                    module_rt::TD_MovingGauge* td_mg,
                                    const UnitCell* ucell,
                                    const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                    const bool use_td_moving_gauge,
                                    const bool orthonormalize,
                                    const std::vector<std::vector<int>>& occupied_bands,
                                    const std::vector<std::vector<double>>& occupied_weights,
                                    const bool apply_orthonormalization,
                                    const bool orthonormalization_diagnostics,
                                    const int scf_iteration,
                                    std::ostream* diagnostic_output,
                                    const std::vector<EndpointMatrices>* endpoints,
                                    const std::vector<MidpointMatrices>* midpoints,
                                    const double timestep_fs,
                                    const std::vector<ActualMapDefectCallerContext>& contexts)
{
#ifdef __MPI
    const bool supported = ct_device_type == ct::DeviceType::CpuDevice && !use_tensor && !use_lapack
                           && propagator == 3 && !use_td_moving_gauge && orthonormalize
                           && apply_orthonormalization && !orthonormalization_diagnostics
                           && phm != nullptr && psi != nullptr && psi_laststep != nullptr
                           && psi != psi_laststep && nband > 0 && nlocal > 0 && nks > 0
                           && std::isfinite(timestep_fs) && timestep_fs > 0.0;
    const bool complete = supported && contexts.size() == static_cast<std::size_t>(nks)
                          && endpoints != nullptr && midpoints != nullptr
                          && endpoints->size() == static_cast<std::size_t>(nks)
                          && midpoints->size() == static_cast<std::size_t>(nks)
                          && occupied_bands.size() == static_cast<std::size_t>(nks)
                          && occupied_weights.size() == static_cast<std::size_t>(nks);
    actual_map_defect_require_all(para_orb, complete,
        "Unsupported or incomplete per-k actual-map propagation inputs");

    // All local vectors can match their local nks while ranks still disagree
    // about the loop length. Reject that before any per-k collective begins.
    int agreed_nks = nks;
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int column = 0;
    Cigamx2d(para_orb.blacs_ctxt, scope, topology, 1, 1, &agreed_nks, 1,
              &row, &column, -1, -1, -1);
    const bool same_k_count = agreed_nks == nks;
    actual_map_defect_require_all(para_orb, same_k_count,
        "Actual-map k-point counts differ across the BLACS grid");
    bool complete_occupations = true;
    for (int ik = 0; ik < nks; ++ik)
    {
        if (occupied_bands[ik].empty() || occupied_weights[ik].size() != occupied_bands[ik].size())
        {
            complete_occupations = false;
        }
    }
    actual_map_defect_require_all(para_orb, complete_occupations,
        "Missing per-k occupied columns or weights for actual-map propagation");
    // This existing validator synchronizes dimensions, descriptors, full
    // local metadata, selections, equal positive weights and dt before it
    // performs any allocations. Run it before local Psi or tensor access.
    const bool has_midpoint = true;
    const int print_matrix = 0;
    for (int ik = 0; ik < nks; ++ik)
    {
        validate_actual_map_defect_call(para_orb, nband, nlocal, supported, has_midpoint,
                                         print_matrix, occupied_bands[ik], occupied_weights[ik], timestep_fs);
    }
    const long max_index = std::numeric_limits<int>::max();
    const bool representable = para_orb.nloc_wfc > 0 && nks <= max_index / para_orb.nloc
                               && nks <= max_index / para_orb.nloc_wfc;
    actual_map_defect_require_all(para_orb, representable,
        "Actual-map multi-k propagation requires nonempty full Psi blocks and representable local offsets");
    const std::size_t hs_required = static_cast<std::size_t>(nks) * para_orb.nloc;
    const std::size_t psi_required = static_cast<std::size_t>(nks) * para_orb.nloc_wfc;
    const bool bytes_representable = hs_required <= std::numeric_limits<std::size_t>::max()
                                                   / sizeof(std::complex<double>);
    actual_map_defect_require_all(para_orb, bytes_representable,
        "Actual-map history tensor byte count is not representable");
    bool storage_ready = true;
    try
    {
        storage_ready = matches_history_tensor(Hk_laststep, nks, para_orb.nloc, hs_required)
                        && matches_history_tensor(Sk_laststep, nks, para_orb.nloc, hs_required)
                        && matches_full_psi(*psi, para_orb, nks, psi_required)
                        && matches_full_psi(*psi_laststep, para_orb, nks, psi_required)
                        && ekb.nr >= nks && ekb.nc >= nband && ekb.c != nullptr
                        && static_cast<std::size_t>(nks) <= std::numeric_limits<std::size_t>::max() / ekb.nc;
        if (storage_ready)
        {
            EndpointMatrices current{};
            // A local observer only: construction/phase assembly has already
            // happened in the caller. The values need not represent this ik.
            phm->matrix(current.h, current.s);
            storage_ready = matches_basis_block(current.h, para_orb) && matches_basis_block(current.s, para_orb);
        }
        for (int ik = 0; ik < nks; ++ik)
        {
            storage_ready = storage_ready && matches_basis_block((*endpoints)[ik].h, para_orb)
                            && matches_basis_block((*endpoints)[ik].s, para_orb)
                            && matches_basis_block((*midpoints)[ik].h, para_orb)
                            && matches_basis_block((*midpoints)[ik].s, para_orb)
                            && matches_basis_block(contexts[ik].left_overlap, para_orb);
        }
    }
    catch (...)
    {
        storage_ready = false;
    }
    actual_map_defect_require_all(para_orb, storage_ready,
        "Invalid actual-map tensor, Psi, energy or prepared matrix storage");
#else
    throw std::invalid_argument("Actual-map multi-k propagation requires the CPU BLACS backend");
#endif
#ifdef __MPI
    bool started = true;
    try
    {
        ModuleBase::TITLE("Evolve_elec", "solve_psi");
        ModuleBase::timer::start("Evolve_elec", "solve_psi");
    }
    catch (...)
    {
        started = false;
    }
    actual_map_defect_require_all(para_orb, started, "Cannot prepare actual-map propagation logging");
#endif
    solve_psi_impl(istep, nband, nlocal, nks, phm, para_orb, psi, psi_laststep,
                   Hk_laststep, Sk_laststep, ekb, ofs_running, propagator, use_tensor,
                   use_lapack, td_mg, ucell, kvec_d, use_td_moving_gauge,
                   orthonormalize, occupied_bands, occupied_weights, apply_orthonormalization,
                   orthonormalization_diagnostics, scf_iteration, diagnostic_output,
                   endpoints, midpoints, timestep_fs, &contexts);
    ModuleBase::timer::end("Evolve_elec", "solve_psi");
}

template <typename Device>
void Evolve_elec<Device>::solve_psi_impl(const int& istep,
                                         const int nband,
                                         const int nlocal,
                                         const int& nks,
                                         hamilt::Hamilt<std::complex<double>>* phm,
                                         Parallel_Orbitals& para_orb,
                                         psi::Psi<std::complex<double>>* psi,
                                         psi::Psi<std::complex<double>>* psi_laststep,
                                         ct::Tensor& Hk_laststep,
                                         ct::Tensor& Sk_laststep,
                                         ModuleBase::matrix& ekb,
                                         std::ofstream& ofs_running,
                                         const int propagator,
                                         const bool use_tensor,
                                         const bool use_lapack,
                                         module_rt::TD_MovingGauge* td_mg,
                                         const UnitCell* ucell,
                                         const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                         const bool use_td_moving_gauge,
                                         const bool orthonormalize,
                                         const std::vector<std::vector<int>>& occupied_bands,
                                         const std::vector<std::vector<double>>& occupied_weights,
                                         const bool apply_orthonormalization,
                                         const bool orthonormalization_diagnostics,
                                         const int scf_iteration,
                                         std::ostream* diagnostic_output,
                                         const std::vector<EndpointMatrices>* endpoints,
                                         const std::vector<MidpointMatrices>* midpoints,
                                         const double timestep_fs,
                                         const std::vector<ActualMapDefectCallerContext>* contexts)
{
    // Control the print of matrix to running_md.log
    const int print_matrix = 0;
    if (orthonormalize && (occupied_bands.size() != static_cast<std::size_t>(nks)
                          || occupied_weights.size() != static_cast<std::size_t>(nks)))
    {
        throw std::invalid_argument("Missing fixed per-k RT occupied sets");
    }
    const std::vector<int> disabled_selection;
    if (endpoints != nullptr && endpoints->size() != static_cast<std::size_t>(nks))
    {
        throw std::invalid_argument("Missing per-k endpoint RT matrix pairs");
    }
    if (midpoints != nullptr && midpoints->size() != static_cast<std::size_t>(nks))
    {
        throw std::invalid_argument("Missing per-k corrected midpoint RT matrix pairs");
    }

    // Multi-GPU support
    CublasMpResources cublas_res;
#ifdef __CUBLASMP
    if (contexts == nullptr)
    {
        init_cublasmp_resources(cublas_res, MPI_COMM_WORLD, para_orb.desc);
    }
#endif

    for (int ik = 0; ik < nks; ik++)
    {
        if (contexts != nullptr)
        {
#ifdef __MPI
            // Prepared stages already own the actual k-dependent matrices.
            // Do not re-enter updateHk/Gint collectives inside a local catch.
            const auto& selected = occupied_bands[ik];
            const auto* endpoint = &(*endpoints)[ik];
            const auto* midpoint = &(*midpoints)[ik];
            const auto* compensation = &(*contexts)[ik];
            OccupiedOrthSettings orth_settings;
            std::complex<double>* current = nullptr;
            std::complex<double>* left = nullptr;
            std::complex<double>* previous_h = nullptr;
            std::complex<double>* previous_s = nullptr;
            std::complex<double>* fixed_gauge_p = nullptr;
            double* energies = nullptr;
            bool prepared = true;
            try
            {
                psi->fix_k(ik);
                psi_laststep->fix_k(ik);
                orth_settings.apply = apply_orthonormalization;
                orth_settings.diagnostics = orthonormalization_diagnostics;
                orth_settings.electronic_step = istep;
                orth_settings.scf_iteration = scf_iteration;
                orth_settings.k_index = ik;
                orth_settings.diagnostic_output = diagnostic_output;
                orth_settings.weights = occupied_weights[ik];
                current = psi->get_pointer();
                left = psi_laststep->get_pointer();
                const std::size_t hs_offset = static_cast<std::size_t>(ik) * para_orb.nloc;
                previous_h = Hk_laststep.data<std::complex<double>>() + hs_offset;
                previous_s = Sk_laststep.data<std::complex<double>>() + hs_offset;
                const std::size_t energy_offset = static_cast<std::size_t>(ik) * ekb.nc;
                energies = ekb.c + energy_offset;
                const std::size_t expected_bias = static_cast<std::size_t>(ik) * para_orb.nloc_wfc;
                prepared = current != nullptr && left != nullptr && current != left
                           && psi->get_psi_bias() == expected_bias
                           && psi_laststep->get_psi_bias() == expected_bias;
                ModuleBase::timer::start("TD_Efficiency", "evolve_k");
                ofs_running << "RT_OCCUPIED_LOWDIN step=" << istep << " k=" << ik
                            << " selected=" << selected.size() << " bands=" << nband
                            << " apply=" << apply_orthonormalization
                            << " metric=endpoint" << std::endl;
            }
            catch (...)
            {
                prepared = false;
            }
            actual_map_defect_require_all(para_orb, prepared,
                "Cannot prepare local actual-map wavefunctions, weights or data pointers");
            evolve_psi(nband, nlocal, &para_orb, phm, current, left, previous_h, previous_s,
                       fixed_gauge_p, use_td_moving_gauge, energies, propagator, ofs_running,
                       print_matrix, orthonormalize, selected, endpoint, orth_settings,
                       midpoint, timestep_fs, compensation);
            bool finished = true;
            try
            {
                ModuleBase::timer::end("TD_Efficiency", "evolve_k");
            }
            catch (...)
            {
                finished = false;
            }
            actual_map_defect_require_all(para_orb, finished, "Cannot finish actual-map propagation timing");
            continue;
#else
            throw std::invalid_argument("Actual-map multi-k propagation requires the CPU BLACS backend");
#endif
        }

        phm->updateHk(ik);

        ModuleBase::timer::start("TD_Efficiency", "evolve_k");
        psi->fix_k(ik);
        psi_laststep->fix_k(ik);
        const std::vector<int>& selected = orthonormalize ? occupied_bands[ik] : disabled_selection;
        OccupiedOrthSettings orth_settings;
        orth_settings.apply = apply_orthonormalization;
        orth_settings.diagnostics = orthonormalization_diagnostics;
        orth_settings.electronic_step = istep;
        orth_settings.scf_iteration = scf_iteration;
        orth_settings.k_index = ik;
        orth_settings.diagnostic_output = diagnostic_output;
        if (orthonormalize)
        {
            orth_settings.weights = occupied_weights[ik];
            if (orth_settings.weights.size() != selected.size())
            {
                throw std::invalid_argument("Missing frozen per-band RT occupation weights");
            }
        }
        const EndpointMatrices* endpoint = endpoints == nullptr ? nullptr : &(*endpoints)[ik];
        const MidpointMatrices* midpoint = midpoints == nullptr ? nullptr : &(*midpoints)[ik];
        if (orthonormalize)
        {
            ofs_running << "RT_OCCUPIED_LOWDIN step=" << istep << " k=" << ik
                        << " selected=" << selected.size() << " bands=" << nband
                        << " apply=" << apply_orthonormalization
                        << " metric=" << (endpoint ? "endpoint" : "current_HS_frame") << std::endl;
        }

        if (!use_tensor)
        {
            // Construct the local P_k matrix for moving spatial gauge, CPU only for now
            std::vector<std::complex<double>> P_k_local(para_orb.nloc, {0.0, 0.0});
            if (use_td_moving_gauge && td_mg != nullptr)
            {
                td_mg->get_P_k(ucell, kvec_d[ik], P_k_local.data(), para_orb.nloc, para_orb.ncol);
            }

            const int len_HS_laststep = use_lapack ? nlocal * nlocal : para_orb.nloc;
            evolve_psi(nband,
                       nlocal,
                       &(para_orb),
                       phm,
                       psi[0].get_pointer(),
                       psi_laststep[0].get_pointer(),
                       Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                       Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                       P_k_local.data(),
                       use_td_moving_gauge,
                       &(ekb(ik, 0)),
                       propagator,
                       ofs_running,
                       print_matrix,
                       orthonormalize,
                       selected,
                       endpoint,
                       orth_settings,
                       midpoint);
            // GlobalV::ofs_running << "Print ekb: " << std::endl;
            // ekb.print(GlobalV::ofs_running);
        }
        else
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");

            const int len_psi_k_1 = use_lapack ? nband : psi->get_nbands();
            const int len_psi_k_2 = use_lapack ? nlocal : psi->get_nbasis();
            const int len_HS_laststep = use_lapack ? nlocal * nlocal : para_orb.nloc;

            // Create Tensor for psi_k, psi_k_laststep, H_laststep, S_laststep, ekb
            ct::Tensor psi_k_tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                    ct_device_type,
                                    ct::TensorShape({len_psi_k_1, len_psi_k_2}));
            ct::Tensor psi_k_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                             ct_device_type,
                                             ct::TensorShape({len_psi_k_1, len_psi_k_2}));
            ct::Tensor H_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                         ct_device_type,
                                         ct::TensorShape({len_HS_laststep}));
            ct::Tensor S_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                         ct_device_type,
                                         ct::TensorShape({len_HS_laststep}));
            ct::Tensor ekb_tensor(ct::DataType::DT_DOUBLE, ct_device_type, ct::TensorShape({nband}));

            // Global psi
            module_rt::Matrix_g<std::complex<double>> psi_g;
            module_rt::Matrix_g<std::complex<double>> psi_laststep_g;

            // Prepare host pointers for psi and psi_laststep
            std::complex<double>* p_psi_host = nullptr;
            std::complex<double>* p_psi_last_host = nullptr;

            if (use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                const int root_proc = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                if (num_procs == 1)
                {
                    // Single process: directly point to local data without gather
                    p_psi_host = psi[0].get_pointer();
                    p_psi_last_host = psi_laststep[0].get_pointer();
                }
                else
                {
                    // Multiple processes: gather data to the root process (myid == 0) and point to the gathered data
                    gatherPsi(myid, root_proc, psi[0].get_pointer(), para_orb, psi_g);
                    gatherPsi(myid, root_proc, psi_laststep[0].get_pointer(), para_orb, psi_laststep_g);

                    if (myid == root_proc)
                    {
                        p_psi_host = psi_g.p.get();
                        p_psi_last_host = psi_laststep_g.p.get();
                    }
                }

                // Only the root process (myid == 0) performs the copy
                if (myid == root_proc)
                {
                    syncmem_complex_h2d_op()(psi_k_tensor.data<std::complex<double>>(),
                                             p_psi_host,
                                             len_psi_k_1 * len_psi_k_2);
                    syncmem_complex_h2d_op()(psi_k_laststep_tensor.data<std::complex<double>>(),
                                             p_psi_last_host,
                                             len_psi_k_1 * len_psi_k_2);
                }
#endif
            }
            else
            {
                // Syncronize data from CPU to Device
                syncmem_complex_h2d_op()(psi_k_tensor.data<std::complex<double>>(),
                                         psi[0].get_pointer(),
                                         len_psi_k_1 * len_psi_k_2);
                syncmem_complex_h2d_op()(psi_k_laststep_tensor.data<std::complex<double>>(),
                                         psi_laststep[0].get_pointer(),
                                         len_psi_k_1 * len_psi_k_2);
            }

            syncmem_complex_h2d_op()(H_laststep_tensor.data<std::complex<double>>(),
                                     Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     len_HS_laststep);
            syncmem_complex_h2d_op()(S_laststep_tensor.data<std::complex<double>>(),
                                     Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     len_HS_laststep);
            syncmem_double_h2d_op()(ekb_tensor.data<double>(), &(ekb(ik, 0)), nband);

            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");

            evolve_psi_tensor<Device>(nband,
                                      nlocal,
                                      &(para_orb),
                                      phm,
                                      psi_k_tensor,
                                      psi_k_laststep_tensor,
                                      H_laststep_tensor,
                                      S_laststep_tensor,
                                      ekb_tensor,
                                      propagator,
                                      ofs_running,
                                      print_matrix,
                                      use_lapack,
                                      cublas_res,
                                      orthonormalize,
                                      selected,
                                      endpoint,
                                      orth_settings,
                                      midpoint);

            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            // Need to distribute global psi back to all processes
            if (use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                if (myid == 0)
                {
                    syncmem_complex_d2h_op()(p_psi_host,
                                             psi_k_tensor.data<std::complex<double>>(),
                                             len_psi_k_1 * len_psi_k_2);
                    syncmem_complex_d2h_op()(p_psi_last_host,
                                             psi_k_laststep_tensor.data<std::complex<double>>(),
                                             len_psi_k_1 * len_psi_k_2);
                }

                // If it's multi-process, distribute back; if it's single-process, the data is already in psi[0]
                if (num_procs > 1)
                {
                    distributePsi(para_orb, psi[0].get_pointer(), psi_g);
                    distributePsi(para_orb, psi_laststep[0].get_pointer(), psi_laststep_g);
                }
#endif
            }
            else
            {
                // Syncronize data from Device to CPU
                syncmem_complex_d2h_op()(psi[0].get_pointer(),
                                         psi_k_tensor.data<std::complex<double>>(),
                                         len_psi_k_1 * len_psi_k_2);
                syncmem_complex_d2h_op()(psi_laststep[0].get_pointer(),
                                         psi_k_laststep_tensor.data<std::complex<double>>(),
                                         len_psi_k_1 * len_psi_k_2);
            }
            syncmem_complex_d2h_op()(Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     H_laststep_tensor.data<std::complex<double>>(),
                                     len_HS_laststep);
            syncmem_complex_d2h_op()(Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     S_laststep_tensor.data<std::complex<double>>(),
                                     len_HS_laststep);
            syncmem_double_d2h_op()(&(ekb(ik, 0)), ekb_tensor.data<double>(), nband);

#ifdef __MPI
            const int root_proc = 0;
            if (use_lapack)
            {
                // Synchronize ekb to all MPI processes
                MPI_Bcast(&(ekb(ik, 0)), nband, MPI_DOUBLE, root_proc, MPI_COMM_WORLD);
            }
#endif

            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");

            // GlobalV::ofs_running << "Print ekb: " << std::endl;
            // ekb.print(GlobalV::ofs_running);
        }

        ModuleBase::timer::end("TD_Efficiency", "evolve_k");
    } // end k

    if (orthonormalization_diagnostics)
    {
        int write_failure = 0;
        if (diagnostic_output != nullptr)
        {
            diagnostic_output->flush();
            write_failure = !*diagnostic_output;
        }
        Parallel_Reduce::reduce_all(write_failure);
        if (write_failure)
        {
            throw std::runtime_error("Cannot write RT occupied-orthonormalization diagnostics file");
        }
    }

#ifdef __CUBLASMP
    if (contexts == nullptr)
    {
        finalize_cublasmp_resources(cublas_res);
    }
#endif

    return;
}

template class Evolve_elec<base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class Evolve_elec<base_device::DEVICE_GPU>;
#endif
} // namespace module_rt
