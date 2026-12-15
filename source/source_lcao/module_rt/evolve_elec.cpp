#include "evolve_elec.h"

#include "evolve_psi.h"
#include "k_owner.h"
#include "paired_sweep.h"
#include "fixed_sewing_frame.h"
#include "occupied_lowdin_parallel.h"
#include "sewing_timing.h"
#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

namespace module_rt
{
template <typename Device>
Evolve_elec<Device>::Evolve_elec(){};
template <typename Device>
Evolve_elec<Device>::~Evolve_elec(){};

template <typename Device>
ct::DeviceType Evolve_elec<Device>::ct_device_type = ct::DeviceTypeToEnum<Device>::value;

// this routine only serves for TDDFT using LCAO basis set
template <typename Device>
void Evolve_elec<Device>::solve_psi(const int& istep,
                                    const double dt_fs,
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
                                    const ModuleBase::Vector3<double>& stage_a_ha,
                                    const bool use_td_moving_gauge,
                                    const bool orthonormalize,
                                    const std::vector<std::vector<int>>& occupied_bands,
                                    const std::vector<std::vector<double>>& occupied_weights,
                                    const bool apply_orthonormalization,
                                    const bool orthonormalization_diagnostics,
                                    const int scf_iteration,
                                    std::ostream* diagnostic_output,
                                    EndpointMatrixProvider* endpoint_provider,
                                    const FixedSewingStep* fixed_frame,
                                    ModuleRT::SewingTiming* timing)
{
    ModuleBase::TITLE("Evolve_elec", "solve_psi");
    ModuleBase::timer::start("Evolve_elec", "solve_psi");

    // Control the print of matrix to running_md.log
    const int print_matrix = 0;
    int invalid_frame_backend = fixed_frame != nullptr
        && (use_tensor || use_lapack || ct_device_type != ct::DeviceType::CpuDevice
            || propagator != 3 || use_td_moving_gauge || !orthonormalize || endpoint_provider == nullptr);
#ifdef __MPI
    const char* request = std::getenv("ABACUS_RT_K_OWNER");
    const KOwnerMode mode = k_owner_mode(request);
    PairedSweep paired(endpoint_provider, mode == KOwnerMode::Dense, mode == KOwnerMode::DenseCheck,
                        std::getenv("ABACUS_RT_FOLD"));
    int flags[] = {invalid_frame_backend, mode == KOwnerMode::Off, mode == KOwnerMode::Whole,
                   mode == KOwnerMode::Check, mode == KOwnerMode::Dense, mode == KOwnerMode::DenseCheck,
                   mode == KOwnerMode::Invalid, !paired.valid(), paired.enabled(), !paired.enabled(),
                   paired.resident() != nullptr, paired.resident() == nullptr};
    Parallel_Reduce::reduce_all(flags, 12);
    invalid_frame_backend = flags[0];
    int modes = 0;
    for (int i = 1; i < 6; ++i)
    {
        modes += flags[i] > 0;
    }
    if (flags[7] || (flags[8] && flags[9]) || (flags[10] && flags[11]))
    {
        throw std::invalid_argument("Inconsistent RT fold or owner request for this full-zone layout");
    }
    if (flags[6] || modes != 1)
    {
        throw std::invalid_argument("ABACUS_RT_K_OWNER must agree: off, whole, check, dense or dense_check");
    }
#else
    Parallel_Reduce::reduce_all(invalid_frame_backend);
#endif
    if (invalid_frame_backend)
    { throw std::invalid_argument("Fixed sewing frame requires CPU distributed CN and occupied endpoint matrices"); }
    if (orthonormalize && (occupied_bands.size() != static_cast<std::size_t>(nks)
                          || occupied_weights.size() != static_cast<std::size_t>(nks)))
    {
        throw std::invalid_argument("Missing fixed per-k RT occupied sets");
    }
    const std::vector<int> disabled_selection;

    // Multi-GPU support
    CublasMpResources cublas_res;
#ifdef __MPI
    // Scratch/query reuse stops at this invocation, before the next SCF trial.
    OccupiedLowdinWorkspace occupied_workspace;
    std::unique_ptr<KOwnerBatch> owner;
    if (mode != KOwnerMode::Off)
    {
        const bool eligible = ct_device_type == ct::DeviceType::CpuDevice && !use_tensor && !use_lapack
            && propagator == 3 && !use_td_moving_gauge && fixed_frame == nullptr && endpoint_provider
            && orthonormalize && apply_orthonormalization && !orthonormalization_diagnostics
            && psi->get_nk() == nks && psi_laststep->get_nk() == nks;
        const KOwnerGrid grid{nlocal, nband, nks, occupied_bands, occupied_weights};
        owner.reset(new KOwnerBatch(para_orb, grid, mode, dt_fs, eligible, ofs_running));
        if (paired.resident())
        {
            owner->use_resident(*paired.resident());
        }
    }
#endif
#ifdef __CUBLASMP
    init_cublasmp_resources(cublas_res, MPI_COMM_WORLD, para_orb.desc);
#endif

    double moving_gauge_scale = 0.0;
    if (use_td_moving_gauge)
    {
        const char* probe = std::getenv("ABACUS_RT_MOVING_GAUGE_PROBE");
        if (probe == nullptr)
        {
            throw std::logic_error("Missing moving gauge probe scale");
        }
        moving_gauge_scale = probe[0] == '1' ? 1.0 : 0.0;
    }
    const bool report_moving_gauge = use_td_moving_gauge && scf_iteration == 1;
    double moving_gauge_max_ry = 0.0;
    ModuleBase::Vector3<double> moving_gauge_k_shift;
    if (use_td_moving_gauge)
    {
        // In sHG the bare orbital derivative folds with exp[i(k+A).R].
        const double a_to_fraction = ucell->lat0 / ModuleBase::TWO_PI;
        moving_gauge_k_shift.set((stage_a_ha * ucell->a1) * a_to_fraction,
                                (stage_a_ha * ucell->a2) * a_to_fraction,
                                (stage_a_ha * ucell->a3) * a_to_fraction);
    }
    for (int ik = 0; ik < nks; ik++)
    {
        EndpointMatrices endpoint_matrices{};
#ifdef __MPI
        const bool batch_fold = paired.enabled();
        if (!batch_fold || paired.checking())
#endif
        {
            endpoint_matrices = prepare_propagation_endpoint(*phm, ik, endpoint_provider, timing);
        }
#ifdef __MPI
        if (batch_fold)
        {
            paired.prepare(ik, nks, *phm);
        }
#endif
        const EndpointMatrices* endpoint = nullptr;
        if (endpoint_provider != nullptr)
        {
            endpoint = &endpoint_matrices;
        }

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
        orth_settings.timing = timing;
#ifdef __MPI
        orth_settings.workspace = &occupied_workspace;
#endif
        if (orthonormalize)
        {
            orth_settings.weights = occupied_weights[ik];
            if (orth_settings.weights.size() != selected.size())
            {
                throw std::invalid_argument("Missing frozen per-band RT occupation weights");
            }
        }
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
                const int leading_dimension = para_orb.desc[8];
                const auto connection_k = kvec_d[ik] + moving_gauge_k_shift;
                td_mg->get_P_k(ucell, connection_k, P_k_local.data(), para_orb.nloc, leading_dimension);
                for (auto& value : P_k_local)
                {
                    if (report_moving_gauge)
                    {
                        moving_gauge_max_ry = std::max(moving_gauge_max_ry, std::abs(value));
                    }
                    value *= moving_gauge_scale;
                }
            }

            const int len_HS_laststep = use_lapack ? nlocal * nlocal : para_orb.nloc;
#ifdef __MPI
            if (mode == KOwnerMode::Whole || mode == KOwnerMode::Dense)
            {
                if (selected.size() != static_cast<std::size_t>(nband))
                {
                    ofs_running << "RT_OCCUPIED_PROPAGATION rhs=" << selected.size() << " total=" << nband
                                << " backend=CPU" << std::endl;
                }
            }
            else
#endif
            {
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
                           fixed_frame);
            }
#ifdef __MPI
            if (owner)
            {
                EndpointMatrices stage{};
                if (!batch_fold || paired.checking())
                {
                    phm->matrix(stage.h, stage.s);
                }
                if (batch_fold)
                {
                    paired.select(stage, endpoint_matrices);
                }
                const auto offset = static_cast<std::size_t>(ik) * len_HS_laststep;
                const auto* old_h = Hk_laststep.data<std::complex<double>>() + offset;
                const auto* old_s = Sk_laststep.data<std::complex<double>>() + offset;
                owner->push(ik, stage, *endpoint, old_h, old_s, psi_laststep->get_pointer(),
                            psi->get_pointer(), &ekb(ik, 0));
            }
#endif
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
                                      orth_settings);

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
#ifdef __MPI
    if (owner)
    {
        paired.report(istep, scf_iteration, ofs_running);
        owner->report(istep, scf_iteration);
    }
#endif

    if (report_moving_gauge)
    {
        Parallel_Reduce::reduce_max(moving_gauge_max_ry);
        if (!std::isfinite(moving_gauge_max_ry) || moving_gauge_max_ry <= 0.0)
        {
            throw std::runtime_error("Moving gauge probe expected a finite nonzero candidate");
        }
        ofs_running << "RT_MOVING_GAUGE_PROBE step=" << istep << " scale=" << moving_gauge_scale
                    << " p_max_ry=" << moving_gauge_max_ry
                    << " applied_max_ry=" << moving_gauge_scale * moving_gauge_max_ry
                    << " local_rows=" << para_orb.nrow << " local_cols=" << para_orb.ncol
                    << " stage_a_y_ha=" << stage_a_ha.y << '\n';
        for (int iat = 0; iat < ucell->nat; ++iat)
        {
            const int it = ucell->iat2it[iat];
            const int ia = ucell->iat2ia[iat];
            const auto& velocity = ucell->atoms[it].vel[ia];
            ofs_running << "RT_MOVING_GAUGE_VELOCITY step=" << istep << " atom=" << iat
                        << " vx_au=" << velocity.x << " vy_au=" << velocity.y << " vz_au=" << velocity.z << '\n';
        }
    }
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
    finalize_cublasmp_resources(cublas_res);
#endif

    ModuleBase::timer::end("Evolve_elec", "solve_psi");
    return;
}

template class Evolve_elec<base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class Evolve_elec<base_device::DEVICE_GPU>;
#endif
} // namespace module_rt
