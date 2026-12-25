#include <chrono>
#include <cstdio>
#include "source_hamilt/module_gint/panel_response.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_lcao/module_rt/zone_sampling.h"
#include "source_lcao/module_rt/accepted.h"
#include "source_lcao/module_rt/spinor_policy.h"
#include "source_lcao/module_rt/trial_plan.h"
#include "source_lcao/module_rt/dual.h"
#include "source_lcao/module_rt/secant.h"
#include "fstream"
#include "esolver_ks_lcao_tddft.h"
#include "source_lcao/module_dftu/dftu_spinor_state.h"
#include "source_lcao/force_stress_lcao.h"
#include "source_lcao/rt_force_policy.h"
#include <sys/stat.h>

#include <cmath>
#include <algorithm>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <map>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>

#include "source_base/constants.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_base/parallel_common.h"
#include "source_lcao/module_rt/boundary_fix.h"

//----------------IO-----------------
#include "source_base/global_variable.h"
#include "source_io/module_ctrl/ctrl_output_td.h"
#include "source_io/module_current/td_current_io.h"
#include "source_io/module_current/accepted_current_density.h"
#include "source_io/module_efield/td_efield_io.h"
#include "source_io/module_efield/td_vector_pot_io.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_wf/write_wfc_nao.h"
#include "source_io/module_unk/berryphase.h"
//------LCAO HSolver ElecState-------
#include "source_estate/elecstate_tools.h"
#include "source_io/module_wf/wfc_nao_tar.h"
#include "source_io/module_restart/td_generation.h"
#include "source_estate/module_charge/charge_write_scope.h"
#include "source_estate/module_charge/chg_atomic.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_dm/edm_tddft.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hsolver/hsolver_lcao.h"
#include "source_lcao/module_rt/evolve_elec.h"
#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/propagation_endpoint.h"
#include "source_lcao/module_rt/paired_fold.h"
#include "source_lcao/module_rt/resident_k.h"
#include "source_lcao/module_rt/zone_step.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "source_lcao/module_rt/time_density.h"
#include "source_hamilt/module_gint/local_field_window.h"
#include "source_lcao/module_rt/density_predictor.h"
#include "source_lcao/module_rt/ionic_substeps.h"
#include "source_lcao/module_rt/density_secants.h"
#include "source_lcao/module_rt/scalar_trial.h"
#include "source_lcao/module_rt/position_scope.h"
#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_lcao/module_rt/scc_snapshot.h"
#include "source_lcao/module_rt/overlap_force_snapshot.h"
#include "source_lcao/module_rt/sewing_timing.h"
#include "source_lcao/module_rt/image_transport.h"
#include "source_lcao/module_rt/response_solver_state.h"
#include "source_lcao/module_rt/response_memory_image.h"
#include "source_lcao/module_rt/native_restart_contract.h"
#include "source_lcao/module_rt/imag_time_native_seed.h"
#include "source_lcao/module_rt/native_endpoint_hs.h"
#include "source_lcao/module_rt/scalar_restart.h"
#include "source_lcao/module_rt/native_endpoint_dftu.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#include "source_cell/module_symmetry/rt_field_operations.h"
#include "source_cell/module_symmetry/grid_compatibility.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_lcao/module_rt/endpoint_overlap.h"
#include "source_lcao/module_rt/store_hs_matrix.h"
#include "source_lcao/rho_tau_lcao.h"
#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#include "source_lcao/module_ri/rt_unitary_density.h"
#endif

#if defined(__MKL) && defined(_OPENMP)
#include <mkl_service.h>
#endif

namespace ModuleESolver
{
using ModuleSymmetry::select_rt_field_operations;
namespace
{
// The outer OpenMP team distributes independent contractions and solves.
// A forced inner team can invalidate a batched solve even in the initial readout.
class ZoneBlasScope
{
  public:
    ZoneBlasScope(const ZoneBlasScope&) = delete;
    ZoneBlasScope& operator=(const ZoneBlasScope&) = delete;

    explicit ZoneBlasScope(bool automatic)
    {
#if defined(__MKL) && defined(_OPENMP)
        if (automatic && mkl_get_max_threads() > 1)
        {
            previous_ = mkl_get_max_threads();
            mkl_set_num_threads(1);
        }
#endif
    }

    ~ZoneBlasScope()
    {
#if defined(__MKL) && defined(_OPENMP)
        if (previous_ > 0)
        {
            mkl_set_num_threads(previous_);
        }
#endif
    }

  private:
    int previous_ = 0;
};

std::array<int, 3> rt_candidate_grid_blocks(const std::array<int, 3>& dimensions,
    const std::array<int, 3>& configured_blocks, const int pool_processes)
{
    // Reuse precisely the explicit-grid backend's automatic block selection.
    // No initgrids call: that would allocate/collectively change the live mesh.
    ModulePW::PW_Basis_Big policy;
    std::array<int, 3> blocks = configured_blocks;
    if (blocks[2] == 0) { policy.autoset_big_cell_size(blocks[2], dimensions[2], pool_processes); }
    for (int axis = 0; axis < 2; ++axis)
    {
        if (blocks[axis] == 0)
        {
            if (dimensions[axis] == dimensions[2]) { blocks[axis] = blocks[2]; }
            else { policy.autoset_big_cell_size(blocks[axis], dimensions[axis]); }
        }
    }
    return blocks;
}


template <typename TR>
void append_state_phase(const hamilt::HContainer<TR>& matrix, const UnitCell& cell,
                        const ModuleBase::Vector3<double>& a,
                        std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    for (int i = 0; i < matrix.size_atom_pairs(); ++i)
    {
        const auto& pair = matrix.get_atom_pair(i);
        for (int j = 0; j < pair.get_R_size(); ++j)
        {
            const auto r = pair.get_R_index(j);
            const auto cart = double(r.x) * cell.a1 + double(r.y) * cell.a2 + double(r.z) * cell.a3;
            const double argument = a * cart * cell.lat0;
            if (!std::isfinite(argument))
            {
                throw std::invalid_argument("Nonfinite coefficient-state phase");
            }
            phase[r] = std::polar(1.0, argument);
        }
    }
}
}

template <typename TR, typename Device>
ESolver_KS_LCAO_TDDFT<TR, Device>::ESolver_KS_LCAO_TDDFT()
{
    handoff_.reset(new ac::Result);
    this->classname = "ESolver_rtTDDFT";
    this->basisname = "LCAO";
}

template <typename TR, typename Device>
ESolver_KS_LCAO_TDDFT<TR, Device>::~ESolver_KS_LCAO_TDDFT()
{
    //*************************************************
    // Do not add any code in this destructor function
    //*************************************************
    if (psi_laststep != nullptr)
    {
        delete psi_laststep;
        psi_laststep = nullptr;
    }

    if (td_p != nullptr)
    {
        delete td_p;
    }
    TD_info::td_vel_op = nullptr;

    if (td_mg_ != nullptr)
    {
        delete td_mg_;
        td_mg_ = nullptr;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::before_all_runners(BaseCell& basecell, const Input_para& inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    // A new solver initialization cannot reuse an accepted source from an old
    // basis/grid. Ordinary MD blocks enter runner(), not this reset boundary.
    this->response_phase_ = ResponseWorkerPhase::Unprepared;
    this->accepted_response_.reset();
    this->response_sequence_step_ = 0;
    this->fixed_occupied_set_.reset();
    this->totstep = -1;
    *handoff_ = ac::Result{};
#ifdef __MPI
    local_field_.reset();
#endif
    execution_.reset(new module_rt::ExecutionOptions(inp));
#ifdef __MPI
    last_zone_route_.clear();
#endif
    this->restart_done = false;
    this->current_density_frame_ = ExxDensityFrame();
    this->occupied_orth_diagnostics_.close();
    this->occupied_orth_diagnostics_.clear();
    this->accepted_snapshot_diagnostics_.close();
    this->accepted_snapshot_diagnostics_.clear();
    this->accepted_force_diagnostics_.close();
    this->accepted_force_diagnostics_.clear();
    this->scc_vnew_diagnostics_.close();
    this->scc_vnew_diagnostics_.clear();
    this->sewing_timing_diagnostics_.close();
    this->sewing_timing_diagnostics_.clear();
    this->overlap_force_diagnostics_.close();
    this->overlap_force_diagnostics_.clear();
    delete this->psi_laststep;
    this->psi_laststep = nullptr;
    if (TD_info::td_vel_op == this->td_p) { TD_info::td_vel_op = nullptr; }
    delete this->td_p;
    this->td_p = nullptr;
    delete this->td_mg_;
    this->td_mg_ = nullptr;
    delete this->velocity_mat;
    this->velocity_mat = nullptr;
    this->Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    this->Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    this->common_phase_h_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    this->common_phase_s_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    this->use_tensor = false;
    this->use_lapack = false;
    this->real_space_hs_history_ = module_rt::RealSpaceHSHistory<TR>();
    this->rt_trial_density_.reset();
    this->rt_density_source_validator_.reset();
    this->rt_sewing_.reset();
    this->rt_full_grid_.reset();
    this->rt_accepted_state_.reset();
    this->rt_full_psi_.reset();
    this->rt_berry_.reset();
    this->rt_berry_output_.close();
    this->rt_berry_output_.clear();
    this->rt_accepted_density_.reset();
    this->rt_accepted_current_density_.reset();
    this->rt_endpoint_hamilt_.reset();
    // Keep the instance's source clock monotonic across reinitialization;
    // clearing values must not make old and new snapshots share a version.

    // If the device is GPU, we must open use_tensor and use_lapack
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        use_tensor = true;
        if (inp.ks_solver != "cusolvermp")
        {
            use_lapack = true;
        }
    }

    const char* moving_gauge_probe = execution_->basis_motion.get();
    const int moving_option = !moving_gauge_probe ? 0 : (std::string(moving_gauge_probe) == "0" ? 1
        : (std::string(moving_gauge_probe) == "1" ? 2 : 3));
    int lowest = moving_option;
    int highest = moving_option;
    Parallel_Reduce::reduce_min(lowest);
    Parallel_Reduce::reduce_max(highest);
    if (lowest != highest) { throw std::invalid_argument("Inconsistent moving basis modes across processes"); }
    this->use_td_moving_gauge = moving_gauge_probe != nullptr;
    if (this->use_td_moving_gauge)
    {
        const std::string scale(moving_gauge_probe);
        const bool spatial_restart = module_rt::zone_policy::lower_ascii(inp.dft_functional) == "pbe"
            && !inp.mixing_tau && (inp.nspin == 1
            || (inp.nspin == 2 && !inp.noncolin && !inp.lspinorb && !inp.dft_plus_u));
        if ((scale != "0" && scale != "1") || use_tensor || use_lapack || inp.td_stype != 2
            || inp.propagator != 3 || inp.td_fixed_sewing_frame || inp.td_kpoint_symmetry
            || inp.estep_per_md < 1 || inp.calculation != "md" || inp.fixed_atoms
            || inp.mdp.md_type != "nve"
            || (inp.mdp.md_restart && (inp.init_wfc != "file"
                || inp.init_wfc_file_format != "binary" || inp.init_vecpot_file
                || (!spatial_restart && !ModuleIO::TDGeneration::ordinary_spinor(inp)
                    && !ModuleRT::native_mobile_restart(inp)))))
        {
            throw std::invalid_argument("Moving gauge probe requires scale 0/1 and CPU full-k sHG NVE CN with a positive electronic stride and compatible restart");
        }
    }

    // Build the shared field state before the base ESolver registers potential
    // components. Both propagation gauges and the length-gauge potential must
    // observe the same electronic-step counter.
    td_field_manager_ = elecstate::create_td_field_manager(inp);
    if (inp.init_vecpot_file)
    {
        const std::vector<ModuleBase::Vector3<double>> samples = ModuleIO::read_td_vector_pot("");
        td_field_manager_->set_A_samples(samples);
    }
    const std::string& read_dir = PARAM.globalv.global_readin_dir;
    if (ModuleRT::native_mobile_restart(inp))
    {
        std::ifstream marker(read_dir + "Restart_md.txt");
        int md_step = 0;
        double temperature = 0.0;
        std::string tag;
        int stride = 0;
        int release = 0;
        if (!(marker >> md_step >> temperature >> tag >> stride >> release)
            || tag != "RT_NVE_1" || md_step < 0 || md_step >= inp.mdp.md_nstep
            || stride != inp.estep_per_md || release != inp.td_ion_release_step)
        {
            throw std::invalid_argument("Missing or incompatible mobile RT MD checkpoint, stride or release step");
        }
        td_field_manager_->read_restart(marker);
        if (td_field_manager_->current_step() != md_step * stride)
        {
            throw std::invalid_argument("Mobile RT electronic and ionic checkpoint clocks disagree");
        }
    }
    else if (ModuleIO::TDGeneration::ordinary(inp) || (inp.mdp.md_restart && this->use_td_moving_gauge))
    {
        std::ifstream marker(read_dir + "Restart_md.txt");
        ModuleIO::TDGeneration generation;
        if (generation.read(marker))
        {
            const char* raw = execution_->raw_force.get();
            const int force_mode = LCAO_domain::checkpoint_force_mode(inp, raw);
            int mismatch = !this->use_td_moving_gauge || generation.connection != moving_option - 1
                || generation.stride != inp.estep_per_md || generation.spins != inp.nspin
                || generation.force != force_mode || !module_rt::zone_policy::density_checkpoint(inp);
#ifndef __MPI
            mismatch = 1;
#endif
            Parallel_Reduce::reduce_max(mismatch);
            if (mismatch)
            {
                throw std::invalid_argument("Incompatible moving PBE restart mode, stride, spin or force convention");
            }
            td_field_manager_->read_restart(marker);
        }
        else
        {
            td_field_manager_->read_restart(read_dir);
        }
        if (this->use_td_moving_gauge)
        {
            int mismatch = td_field_manager_->current_step() != 1LL * generation.step * inp.estep_per_md;
            Parallel_Reduce::reduce_max(mismatch);
            if (mismatch)
            {
                throw std::invalid_argument("Moving-basis restart needs electronic and ionic files from the same step");
            }
        }
    }
    else if (inp.mdp.md_restart)
    {
        td_field_manager_->read_restart(read_dir);
    }
    const bool is_world_root = GlobalV::MY_RANK == 0;
    const std::string& output_dir = PARAM.globalv.global_out_dir;
    int collision = 0;
    if (is_world_root)
    {
        std::ifstream prior(output_dir + "Restart_md.txt");
        std::string step;
        std::string temperature;
        std::string tag;
        const bool committed = (prior >> step >> temperature >> tag) && tag == "RT_PBE_1";
        const bool migrating = this->use_td_moving_gauge && ModuleIO::TDGeneration::ordinary(inp)
            && module_rt::zone_policy::density_checkpoint(inp);
        if (committed || migrating)
        {
            struct stat from = {};
            struct stat to = {};
            const bool same = stat(read_dir.c_str(), &from) == 0 && stat(output_dir.c_str(), &to) == 0
                && from.st_dev == to.st_dev && from.st_ino == to.st_ino;
            // Before the first new generation, a legacy parent still owns
            // the rolling field and charge files. Never overwrite that parent.
            if (!committed && same) { collision = 2; }
            if (committed && (!migrating || !same || inp.out_wfc_lcao != 2
                              || inp.out_app_flag || inp.out_freq_td <= 0))
            {
                collision = 1;
            }
        }
    }
    Parallel_Reduce::reduce_max(collision);
    if (collision == 2)
    {
        throw std::runtime_error("Legacy moving PBE restart requires a separate output directory. "
                                 "Use td10-restart to stage the parent checkpoint.");
    }
    if (collision) { throw std::runtime_error("Output contains a committed PBE generation. Use a fresh output directory."); }
    if (inp.out_efield && is_world_root)
    {
        ModuleIO::prepare_td_field_output(output_dir, td_field_manager_->fields().size(), inp.mdp.md_restart);
    }
    if (inp.out_vecpot && is_world_root)
    {
        ModuleIO::prepare_td_vector_pot_output(output_dir, inp.mdp.md_restart);
    }
    elecstate::H_TDDFT_pw::set_field_state(*td_field_manager_);

    // Run before_all_runners in ESolver_KS_LCAO
    ESolver_KS_LCAO<std::complex<double>, TR>::before_all_runners(ucell, inp);
    if (inp.td_kpoint_symmetry || inp.td_fixed_sewing_frame)
    {
        const char* rejection = ModuleRT::unitary_consumer_rejection(inp, this->exx_info_.info_global.cal_exx);
        int rejected = rejection != nullptr;
        Parallel_Reduce::reduce_max(rejected);
        if (rejected)
        {
            const char* reason = rejection ? rejection : "Restricted consumer support differs across ranks";
            throw std::invalid_argument(reason);
        }
    }
    if (inp.td_fixed_sewing_frame)
    {
        int invalid = !module_rt::fixed_sewing_atoms_are_frozen(ucell);
        Parallel_Reduce::reduce_max(invalid);
        if (invalid) { throw std::invalid_argument("Fixed sewing frame requires all STRU atom mobility flags zero"); }
        if (inp.mdp.md_restart || inp.init_wfc == "file" || inp.out_freq_td > 0 || inp.out_wfc_lcao)
        {
            ModuleRT::require_native_fixed_frame_io_input(inp, ucell,
                this->exx_info_.info_global.cal_exx, this->rt_identity_full_bz_, this->use_tensor);
        }
    }
    if (inp.td_kpoint_symmetry || inp.td_fixed_sewing_frame)
    {
        this->rt_sewing_.reset(new ModuleSymmetry::Symmetry_rotation_k());
        this->rt_trial_density_.reset(new ModuleRT::UnitaryDmrWorkspace<double>(ModuleRT::UnitaryStateLayer::Trial, inp.nspin));
        this->rt_accepted_density_.reset(new ModuleRT::UnitaryDmrWorkspace<double>(ModuleRT::UnitaryStateLayer::Accepted, inp.nspin));
#ifdef __EXX
        if (this->exx_info_.info_global.cal_exx)
        {
            if (this->exx_info_.info_ri.real_number || !this->exx_nao.exc || !this->rt_full_grid_)
            {
                throw std::invalid_argument("Fixed-frame HSE requires complex RI and a full density grid");
            }
            const auto restore = RI_2D_Comm::make_rt_unitary_density_restorer(*this->rt_sewing_,
                this->kv, this->rt_unitary_map_, this->pv, ucell, inp.nspin, this->rt_identity_full_bz_);
            this->exx_nao.exc->connect_rt_full_density(*this->rt_full_grid_, restore,
                this->rt_unitary_map_.permitted_operations);
        }
#endif
    }
    this->pelec->pot->set_td_field_manager(td_field_manager_);

    if (inp.td_orthonormalize_diagnostics && !inp.td_orthonormalize)
    {
        throw std::invalid_argument("td_orthonormalize_diagnostics requires td_orthonormalize");
    }
    if (inp.td_sewing_diagnostics)
    {
        if (!inp.td_fixed_sewing_frame)
        { throw std::invalid_argument("td_sewing_diagnostics requires td_fixed_sewing_frame"); }
        int failure = 0;
        const std::string snapshot_path = output_dir + "td_full_state_r"
            + std::to_string(this->pv.get_coord_row()) + "_c"
            + std::to_string(this->pv.get_coord_col()) + ".bin";
        accepted_snapshot_diagnostics_.open(snapshot_path, std::ios::out | std::ios::binary);
        failure = !accepted_snapshot_diagnostics_;
        const std::string force_path = output_dir + "td_raw_force_r"
            + std::to_string(this->pv.get_coord_row()) + "_c"
            + std::to_string(this->pv.get_coord_col()) + ".tsv";
        accepted_force_diagnostics_.open(force_path,std::ios::out);
        accepted_force_diagnostics_ << "# pre-symmetry pre-net-removal pre-test-clipping; values in Ry/bohr\n"
            << "step\titer\tsource_version\tsewing_generation\ttime_fs\tAx\tAy\tAz\tterm\tatom\tFx\tFy\tFz\n";
        failure = failure || !accepted_force_diagnostics_;
        const std::string scc_path = output_dir + "td_scc_vnew_r"
            + std::to_string(this->pv.get_coord_row()) + "_c"
            + std::to_string(this->pv.get_coord_col()) + ".bin";
        scc_vnew_diagnostics_.open(scc_path, std::ios::out | std::ios::binary);
        failure = failure || !scc_vnew_diagnostics_;
        const std::string overlap_path = output_dir + "td_overlap_kernel_r"
            + std::to_string(this->pv.get_coord_row()) + "_c"
            + std::to_string(this->pv.get_coord_col()) + ".bin";
        overlap_force_diagnostics_.open(overlap_path, std::ios::out | std::ios::binary);
        failure = failure || !overlap_force_diagnostics_;
        try { this->write_scc_grid_metadata(ucell); }
        catch (const std::exception&) { failure = 1; }
        if (is_world_root)
        {
            sewing_operator_diagnostics_.open(output_dir+"td_sewing_operator_diagnostics.tsv",std::ios::out);
            sewing_operator_diagnostics_ << "# accepted H/S from one captured real-space source; no projection or acceptance threshold\n"
                << "step\titer\tsource_version\tspin\tsource_k\ttarget_k\top\tGx\tGy\tGz\tnontrivial\tAx\tAy\tAz\tEx\tEy\tEz\tS_max\tS_fro\tS_rel\tH_max\tH_fro\tH_rel\tM_unitary_max\n";
            // Gint uses this global zero-origin mesh; slab offsets describe
            // ownership, not a different physical mesh origin. Advisory only:
            // do not change the grid or remove operations after k reduction.
            const std::array<int, 3> grid = {{this->pw_rho->nx, this->pw_rho->ny, this->pw_rho->nz}};
            const ModuleBase::Vector3<double> origin;
            const double grid_tolerance = 1e-10;
            sewing_operator_diagnostics_ << "# grid_geometry_only\t" << grid[0] << '\t' << grid[1] << '\t' << grid[2]
                << "\torigin=0,0,0\ttolerance=" << grid_tolerance << "\tno_filter_no_grid_change\n"
                << "# grid_operation\top\tinput_valid\trotation_compatible\ttranslation_compatible\trotation_residual\ttranslation_residual\tnode_bound_x\tnode_bound_y\tnode_bound_z\tnode_bound_max\n";
            try
            {
                // The full-BZ reference has an identity restoration map, but
                // must audit the same candidate field operations as reduced.
                const auto grid_operations = select_rt_field_operations(ucell, inp);
                std::vector<ModuleBase::Matrix3> grid_rotations;
                std::vector<ModuleBase::Vector3<double>> grid_translations;
                for (const int operation : grid_operations)
                {
                    grid_rotations.push_back(ucell.symm.gmatrix[operation]);
                    grid_translations.push_back(ucell.symm.gtrans[operation]);
                    const auto result = ModuleSymmetry::check_uniform_grid_operation(grid, origin,
                        ucell.symm.gmatrix[operation], ucell.symm.gtrans[operation], grid_tolerance);
                    sewing_operator_diagnostics_ << "# grid_operation\t" << operation << '\t'
                        << result.input_valid << '\t' << result.rotation_compatible << '\t'
                        << result.translation_compatible << '\t' << result.rotation_residual << '\t'
                        << result.translation_residual << '\t' << result.node_residual_bounds[0] << '\t'
                        << result.node_residual_bounds[1] << '\t' << result.node_residual_bounds[2] << '\t'
                        << result.max_node_residual_bound() << '\n';
                }
                if (this->pw_big == nullptr)
                {
                    sewing_operator_diagnostics_ << "# grid_recommendation_unavailable\tmissing Gint blocks\n";
                }
                else
                {
                    const std::array<int, 3> configured_blocks = {{inp.bx, inp.by, inp.bz}};
                    const int pool_processes = this->pw_rho->poolnproc;
                    const auto block_policy = [configured_blocks, pool_processes](const std::array<int,3>& dimensions)
                    {
                        return rt_candidate_grid_blocks(dimensions, configured_blocks, pool_processes);
                    };
                    const auto recommendations = ModuleSymmetry::recommend_uniform_grids(
                        grid, block_policy, origin, grid_rotations, grid_translations, 8, 1.25, grid_tolerance);
                    sewing_operator_diagnostics_ << "# grid_search\tmax_increment=8\tmax_volume_ratio=1.25\t"
                        << "actual_backend_blocks\t"
                        << "\tinput_valid=" << recommendations.input_valid
                        << "\tcandidates=" << recommendations.candidates.size()
                        << "\tgeometry_only_no_grid_change\n";
                    const std::size_t report_count = std::min<std::size_t>(3, recommendations.candidates.size());
                    for (std::size_t candidate = 0; candidate < report_count; ++candidate)
                    {
                        const auto& recommendation = recommendations.candidates[candidate];
                        const auto& n = recommendation.dimensions;
                        const auto& blocks = recommendation.block_dimensions;
                        sewing_operator_diagnostics_ << "# grid_candidate\t" << n[0] << '\t' << n[1] << '\t' << n[2]
                            << '\t' << recommendation.volume_ratio << '\t' << recommendation.node_residual_bound
                            << '\t' << blocks[0] << '\t' << blocks[1] << '\t' << blocks[2]
                            << "\texplicit_grid_candidate_unvalidated\n";
                    }
                    if (!recommendations.input_valid || recommendations.candidates.empty())
                    {
                        sewing_operator_diagnostics_ << "# grid_recommendation_unavailable\tinvalid_metadata_or_no_candidate_within_budget\n";
                    }
                }
            }
            catch (const std::exception& error)
            {
                // A diagnostic selection failure is recorded, never treated as
                // compatibility or silently used to alter the production map.
                sewing_operator_diagnostics_ << "# grid_audit_unavailable\t" << error.what() << '\n';
            }
            sewing_operator_diagnostics_.flush();
            failure = failure || !sewing_operator_diagnostics_;
        }
        Parallel_Reduce::reduce_max(failure);
        if (failure) { throw std::runtime_error("Cannot open sewing operator diagnostics file"); }
    }
    if (inp.td_sewing_timing)
    {
        if (!inp.td_kpoint_symmetry && !inp.td_fixed_sewing_frame)
        { throw std::invalid_argument("td_sewing_timing requires a restricted RT path"); }
        int failure = 0;
        if (is_world_root)
        {
            sewing_timing_diagnostics_.open(output_dir + "td_sewing_timing.tsv", std::ios::out);
            if (!sewing_timing_diagnostics_)
            {
                failure = 1;
            }
            else
            {
                ModuleRT::SewingTiming::write_header(sewing_timing_diagnostics_);
                failure = !sewing_timing_diagnostics_;
            }
        }
        Parallel_Reduce::reduce_max(failure);
        if (failure) { throw std::runtime_error("Cannot open RT sewing timing diagnostics file"); }
    }
    if (inp.td_orthonormalize_diagnostics)
    {
        int open_failure = 0;
        if (is_world_root)
        {
            const std::string path = output_dir + "td_orthonormalization_diagnostics.tsv";
            bool write_header = !inp.mdp.md_restart;
            if (inp.mdp.md_restart)
            {
                std::ifstream previous(path, std::ios::binary | std::ios::ate);
                write_header = !previous || previous.tellg() == 0;
            }
            const auto mode = std::ios::out | (inp.mdp.md_restart ? std::ios::app : std::ios::trunc);
            occupied_orth_diagnostics_.open(path, mode);
            open_failure = !occupied_orth_diagnostics_;
            if (!open_failure && write_header)
            {
                occupied_orth_diagnostics_
                    << "# G=C^dagger S C; f=frozen k-weighted occupation; k is zero-based\n"
                    << "step\titer\tk\tphase\tapply\tselected\tmax_diag\tmax_offdiag\tfro\tweighted_fro\tdelta_electrons\n";
                occupied_orth_diagnostics_.flush();
                open_failure = !occupied_orth_diagnostics_;
            }
        }
        Parallel_Reduce::reduce_all(open_failure);
        if (open_failure)
        {
            throw std::runtime_error("Cannot open RT occupied-orthonormalization diagnostics file");
        }
    }

    const int restart_step = inp.mdp.md_restart ? td_field_manager_->current_step() : 0;
    td_p = new TD_info(&ucell, this->pv, this->orb_, restart_step);
    TD_info::td_vel_op = td_p;
    totstep += TD_info::estep_shift;
    if (ModuleRT::native_fixed_frame_restart(inp) || ModuleRT::native_mobile_restart(inp)
        || (use_td_moving_gauge && inp.mdp.md_restart))
    {
        td_p->set_A_prop(restart_step, td_field_manager_->A_state_ha());
    }

    const bool imaginary_seed = ModuleRT::native_imaginary_seed(inp);
    if (imaginary_seed)
    {
        td_field_manager_->prepare_arrival(0);
        if (td_field_manager_->A_prop_ha().norm2() != 0.0)
        {
            throw std::invalid_argument("sHG imaginary-time seed requires zero initial propagation vector potential");
        }
        std::string seed_error;
        int world_rank = 0;
#ifdef __MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
#endif
        if (world_rank == 0)
        {
            try
            {
                for (int type = 0; type < ucell.ntype; ++type)
                {
                    const auto& pseudo = ucell.atoms[type].ncpp;
                    if (pseudo.tvanp || pseudo.pp_type == "PAW")
                    {
                        throw std::invalid_argument("sHG seed requires norm-conserving pseudopotentials");
                    }
                }
                const int orbitals = this->pv.get_global_row_size();
                module_rt::validate_imag_time_seed(inp.read_file_dir, ucell, this->kv, inp, orbitals,
                                                   td_field_manager_->efield_ha());
            }
            catch (const std::exception& error)
            {
                seed_error = error.what();
            }
        }
#ifdef __MPI
        // The STRU pseudopotential filenames are only retained on world rank zero.
        Parallel_Common::bcast_string(seed_error);
#endif
        if (!seed_error.empty())
        {
            throw std::invalid_argument(seed_error);
        }
        td_p->set_A_prop(0, td_field_manager_->A_prop_ha());
        elecstate::H_TDDFT_pw::set_field_state(*this->td_field_manager_);
        if (world_rank == 0)
        {
            std::cout << "SHG_IMAG_RT_SEED full_k=" << this->kv.get_nkstot()
                      << " propagated_k=" << this->kv.get_nks()
                      << " fixed_frame=" << inp.td_fixed_sewing_frame << std::endl;
        }
    }

    if (this->inp_->init_wfc == "file" && this->inp_->scf_algorithm != "hg_rt")
    {
        const bool check_k = inp.mdp.md_restart && inp.td_stype == 2 && inp.kpar == 1
            && inp.init_wfc_file_format == "binary" && !inp.td_fixed_sewing_frame && !inp.td_kpoint_symmetry;
        if (!ModuleIO::read_wfc_nao(read_dir,
                                    this->pv,
                                    *(this->psi),
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    this->inp_->nspin,
                                    this->inp_->init_wfc_file_format == "binary",
                                    0,
                                    TD_info::estep_shift,
                                    check_k ? &this->kv.kvec_c : nullptr))
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT", "Read electronic wavefunction from file failed!");
        }
        if (imaginary_seed)
        {
            const int occupied = static_cast<int>(std::round(inp.nelec));
            const int nk = this->kv.get_nks();
            if (occupied != inp.nelec || occupied < 1 || occupied >= inp.nbands)
            {
                throw std::invalid_argument("sHG imaginary-time WFC requires fixed integer spinor occupations");
            }
            for (int ik = 0; ik < nk; ++ik)
            {
                for (int band = 0; band < inp.nbands; ++band)
                {
                    const double expected = band < occupied ? 1.0 / nk : 0.0;
                    if (std::abs(this->pelec->wg(ik, band) - expected) > 1e-9)
                    {
                        throw std::invalid_argument("Native WFC occupations do not match the sHG full-k seed");
                    }
                }
            }
        }
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::transport_image_state(const UnitCell& ucell)
{
    if (!this->real_space_hs_history_.ready())
    {
        return; // Initial ground state has no preceding coefficient frame.
    }
    std::vector<ModuleBase::Vector3<int>> shifts(ucell.nat);
    bool crossing = false;
    for (int i = 0; i < ucell.nat; ++i)
    {
        shifts[i] = ucell.atoms[ucell.iat2it[i]].boundary_shift[ucell.iat2ia[i]];
        crossing = crossing || shifts[i] != ModuleBase::Vector3<int>(0, 0, 0);
    }
    if (!crossing)
    {
        return;
    }
    // The host is about to sew its coefficients into a different cell.
    // The local owner must re-import that newly phased left endpoint.
    handoff_->clear_columns();
    module_rt::RealSpaceHSHistory<TR> prepared_history;
    std::vector<std::vector<std::complex<double>>> prepared_c;
    std::vector<std::vector<std::complex<double>>> prepared_last_c;
    std::vector<std::vector<std::complex<double>>> prepared_dm;
    ExxDensitySnapshot<std::complex<double>> prepared_exx;
    int failed = 0;
    std::string error;
    const int current_k = this->psi ? this->psi->get_current_k() : 0;
    const int last_k = this->psi_laststep ? this->psi_laststep->get_current_k() : 0;
    try
    {
        if (this->inp_->device != "cpu" || ucell.cell_parameter_updated)
        {
            throw std::runtime_error("sHG image sewing currently requires CPU and an unchanged lattice");
        }
        // A file of stage samples does not resolve the saved endpoint phase.
        this->td_field_manager_->A_right_ha();
        const int nks = this->kv.get_nks();
        if (!this->psi || !this->psi_laststep || this->psi->get_nk() != nks
            || this->psi_laststep->get_nk() != nks || !ucell.iwt2iat
            || this->real_space_hs_history_.electronic_step() != this->totstep
            || current_density_frame_.electronic_step != this->totstep
            || this->psi->get_nbasis() != this->pv.nrow
            || this->psi_laststep->get_nbasis() != this->pv.nrow)
        {
            throw std::runtime_error("Missing compatible accepted sHG image state");
        }
        std::vector<int> row_atoms(this->pv.nrow);
        std::vector<int> col_atoms(this->pv.ncol);
        for (int i = 0; i < this->pv.nrow; ++i)
        {
            row_atoms[i] = ucell.iwt2iat[this->pv.local2global_row(i)];
        }
        for (int j = 0; j < this->pv.ncol; ++j)
        {
            col_atoms[j] = ucell.iwt2iat[this->pv.local2global_col(j)];
        }
        const auto phases_for = [&](const int ik, const ModuleBase::Vector3<double>& source_a)
        {
            const auto& k = this->kv.kvec_d[ik];
            const ModuleBase::Vector3<double> q(
                ModuleBase::TWO_PI * k.x + (source_a * ucell.a1) * ucell.lat0,
                ModuleBase::TWO_PI * k.y + (source_a * ucell.a2) * ucell.lat0,
                ModuleBase::TWO_PI * k.z + (source_a * ucell.a3) * ucell.lat0);
            return module_rt::atom_image_phases(q, shifts);
        };
        prepared_dm = this->dmat.dm->get_dmk_vec();
        if (prepared_dm.size() != static_cast<std::size_t>(nks))
        {
            throw std::runtime_error("Missing sHG live DMK blocks for image sewing");
        }
        prepared_c.resize(nks);
        prepared_last_c.resize(nks);
        for (int ik = 0; ik < nks; ++ik)
        {
            const auto atoms = phases_for(ik, current_density_frame_.source_A_ha);
            const auto rows = module_rt::local_image_phases(atoms, row_atoms);
            const auto cols = module_rt::local_image_phases(atoms, col_atoms);
            this->psi->fix_k(ik);
            this->psi_laststep->fix_k(ik);
            const auto copy_coefficients = [&](const psi::Psi<std::complex<double>>& source)
            {
                std::vector<std::complex<double>> copy;
                const std::size_t size = static_cast<std::size_t>(source.get_nbasis()) * source.get_nbands();
                if (size != 0)
                {
                    copy.assign(source.get_pointer(), source.get_pointer() + size);
                }
                return module_rt::transport_coefficient_block(copy, rows, source.get_nbands());
            };
            prepared_c[ik] = copy_coefficients(*this->psi);
            prepared_last_c[ik] = copy_coefficients(*this->psi_laststep);
            prepared_dm[ik] = module_rt::transport_conjugate_density_block(
                prepared_dm[ik], rows, cols, module_rt::ImageBlockLayout::column_major);
        }
#ifdef __EXX
        if (this->exx_info_.info_global.cal_exx)
        {
            if (this->exx_info_.info_ri.real_number || this->inp_->symmetry == "1" || !this->exx_nao.exc)
            {
                throw std::runtime_error("sHG image sewing requires complex EXX without symmetry reduction");
            }
            const auto& accepted = this->exx_nao.exc->accepted_rt_density();
            if (!accepted.ready() || accepted.frame().electronic_step != this->totstep
                || accepted.dmk().size() != static_cast<std::size_t>(nks))
            {
                throw std::runtime_error("Missing chronological accepted EXX image state");
            }
            auto transformed = accepted.dmk();
            for (int ik = 0; ik < nks; ++ik)
            {
                const auto atoms = phases_for(ik, accepted.frame().source_A_ha);
                transformed[ik] = module_rt::transport_conjugate_density_block(
                    transformed[ik], module_rt::local_image_phases(atoms, row_atoms),
                    module_rt::local_image_phases(atoms, col_atoms), module_rt::ImageBlockLayout::column_major);
            }
            prepared_exx.capture(transformed, accepted.frame());
        }
#endif
        prepared_history = this->real_space_hs_history_.transported_images(shifts);
    }
    catch (const std::exception& exception)
    {
        failed = 1;
        error = exception.what();
    }
    if (this->psi) { this->psi->fix_k(current_k); }
    if (this->psi_laststep) { this->psi_laststep->fix_k(last_k); }
    Parallel_Reduce::reduce_all(failed);
    if (failed != 0)
    {
        throw std::runtime_error(error.empty() ? "sHG image sewing validation failed on another rank" : error);
    }
    // No allocation after collective validation: commit the coupled accepted state.
    this->real_space_hs_history_ = std::move(prepared_history);
    this->dmat.dm->get_dmk_vec().swap(prepared_dm);
#ifdef __EXX
    if (this->exx_info_.info_global.cal_exx)
    {
        this->exx_nao.exc->commit_rt_density(std::move(prepared_exx));
    }
#endif
    for (int ik = 0; ik < this->kv.get_nks(); ++ik)
    {
        this->psi->fix_k(ik);
        this->psi_laststep->fix_k(ik);
        std::copy(prepared_c[ik].begin(), prepared_c[ik].end(), this->psi->get_pointer());
        std::copy(prepared_last_c[ik].begin(), prepared_last_c[ik].end(), this->psi_laststep->get_pointer());
    }
    this->psi->fix_k(current_k);
    this->psi_laststep->fix_k(last_k);
    std::cout << "RT_IMAGE_SEWING accepted_step=" << this->totstep << " nks=" << this->kv.get_nks() << std::endl;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_rt_runner(UnitCell& ucell, const int istep, bool force_frame)
{
    //----------------------------------------------------------------
    // 1) before_scf (electronic iteration loops)
    //----------------------------------------------------------------
    const int first_electronic_step = this->totstep + 1;
    if (this->inp_->td_stype == 0)
    {
        td_field_manager_->prepare_sample(first_electronic_step);
        elecstate::H_TDDFT_pw::set_field_state(*td_field_manager_);
    }
    if (this->inp_->td_stype == 2)
    {
        this->transport_image_state(ucell);
    }
    const bool restored_density = module_rt::uses_restored_rt_density(
        this->inp_->td_kpoint_symmetry, this->inp_->td_fixed_sewing_frame);
    if (restored_density)
    {
        // Full-crystal averaging would remove the field response at every MD
        // block. Fixed-full must use the same preparation as restored reduced;
        // the complete crystal group need not preserve the field trajectory.
        this->before_scf_with_density_symmetry(ucell, istep, nullptr);
    }
    else { this->before_scf(ucell, istep); }
    if (this->inp_->berry_phase)
    {
        if ((this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame) && !this->rt_full_grid_)
        {
            throw std::logic_error("Restricted Berry grid was not initialized");
        }
        const K_Vectors& berry_grid = (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
            ? *this->rt_full_grid_ : this->kv;
        const bool reuse_berry = this->rt_berry_
                                  && this->rt_berry_->lcao_method.can_reuse_integrals(
                                      ucell, this->orb_, this->pv, berry_grid.get_nkstot());
        if (!reuse_berry)
        {
            this->rt_berry_.reset(new berryphase(&this->pv));
            this->rt_berry_->lcao_init(ucell, this->gd, berry_grid, this->orb_, this->inp_->berry_link_order);
        }
        std::cout << "RT_BERRY_INTEGRALS step=" << this->totstep + 1
                  << " reused=" << reuse_berry << std::endl;
    }
    td_p->initialize_phase_hybrid(ucell, dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt)->getHR());
    // Only the force observer reads the endpoint derivative. The midpoint
    // connection below is distinct and still rebuilt at every arrival.
    if (force_frame)
    {
        td_p->calculate_grad_overlap(this->pv, ucell, this->gd, this->orb_.cutoffs(),
                                     this->two_center_bundle_.overlap_orb.get());
    }
    auto& setup_log = GlobalV::ofs_running;
    // Initialize the moving spatial gauge
    if (use_td_moving_gauge && istep > 0)
    {
        // Each ionic move can change the sparse pair/image topology.
        std::unique_ptr<module_rt::TD_MovingGauge> next(new module_rt::TD_MovingGauge());
        const auto& cutoffs = this->orb_.cutoffs();
        auto* overlap = this->two_center_bundle_.overlap_orb.get();
        next->init_DR(this->gd, cutoffs, &ucell, &this->pv, overlap, setup_log);
        delete this->td_mg_;
        this->td_mg_ = next.release();
    }

    if (this->inp_->td_kpoint_symmetry)
    {
        const int density_step = std::max(this->totstep, 0);
        const int preparation_iteration = 0;
        this->restore_trial_density(ucell, density_step, preparation_iteration);
    }
    else if (this->inp_->td_stype == 2)
    {
        // For an ordinary scalar PBE substep with no density-matrix
        // consumers, the first solve overwrites the entire fresh DMR.
        int overwrite = !force_frame && this->maxniter > 0 && execution_->replace_dmr
            && !this->exx_info_.info_global.cal_exx;
#ifdef __MPI
        if (!force_frame) { Parallel_Reduce::reduce_min(overwrite); }
#else
        overwrite = 0;
#endif
        if (!overwrite)
        {
            std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
            for (const auto* matrix : this->dmat.dm->get_dmr_vec())
            {
                append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
            }
            this->dmat.dm->cal_dmr_td(state_phase, td_field_manager_->A_state_ha(), -1);
            if (this->inp_->nspin == 4 && this->inp_->dft_plus_u == 1
                && (this->inp_->scf_algorithm == "hg_it" || this->inp_->scf_algorithm == "hg_rt"))
            {
                this->dftu_->spinor_state.reset();
                DFTU_LCAO::refresh_spinor(*this->dftu_, *this->dmat.dm, ucell.nat, state_phase);
            }
        }
    }
    else
    {
        this->dmat.dm->cal_dmr(-1);
    }
    ModuleBase::GlobalFunc::DONE(setup_log, "INIT SCF");

    // Initialize velocity operator for current calculation
    if (this->inp_->dft_plus_u && TD_info::out_current == 1
        && (this->inp_->dft_plus_u != 1 || this->inp_->td_stype == 1))
    {
        throw std::invalid_argument("Onsite Hubbard standard current requires dft_plus_u=1 and td_stype=0 or 2");
    }
    if (this->inp_->td_stype != 1 && TD_info::out_current == 1)
    {
        // initialize the velocity operator
        delete velocity_mat;
        velocity_mat = nullptr;
        velocity_mat = new Velocity_op<TR>(&ucell, &(this->gd), &this->pv, this->orb_, this->two_center_bundle_.overlap_orb.get());
        // calculate velocity operator
        velocity_mat->calculate_grad_term();
        velocity_mat->calculate_vcomm_r();
        if (this->inp_->dft_plus_u == 1)
        {
            velocity_mat->initialize_hubbard(this->gd, *this->dftu_,
                *this->two_center_bundle_.overlap_orb_onsite, *this->two_center_bundle_.orb_onsite_,
                this->inp_->onsite_radius, this->inp_->nspin);
        }
    }
}

template <typename TR, typename Device>
struct ESolver_KS_LCAO_TDDFT<TR, Device>::StepIO
{
    std::ofstream& log;
    const std::string& input;
    const std::string& output;
};

template <typename TR, typename Device>
struct ESolver_KS_LCAO_TDDFT<TR, Device>::TrialWorkspace
{
    explicit TrialWorkspace(const StepIO& io) : io(io) {}
    const StepIO& io;
    module_rt::TrialPlan plan;
    module_rt::TrialSchedule schedule;
    module_rt::ScfCheckHistory checks;
    ModuleGint::PanelResponse panel_response;
    trial_mix::Step mix_trial;
    std::unique_ptr<module_rt::DensitySecants> full_history;
    std::unique_ptr<module_rt::DensitySecants> previous_response;
    module_rt::DensitySecants* secants = nullptr;
    std::vector<int> response_layout;
    std::vector<double> correction;
    std::ofstream trace;
    bool blocked_fit = false;
    bool reciprocal_fit = false;
    bool spatial_fit = false;
    bool weighted_fit = false;
    bool field_fit = false;
    bool sample_grid = false;
    bool moving = false;
    bool moving_basis = false;
    bool propagate = false;
    bool predictor = false;
    bool predicted = false;
    bool restored = false;
    bool ground_state = false;
    bool share_positions = false;
};

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_trial_input(
    UnitCell& ucell, int istep, int estep, TrialWorkspace& work, module_rt::DensityPredictor* predictor,
    std::ostream& scf_log)
{
    const bool moving = work.moving;
    const auto& options = *execution_;
    this->print_step();
    // update At
    if (this->inp_->td_stype > 0)
    {
        if (this->inp_->td_stype == 2)
        {
            td_field_manager_->prepare_arrival(this->totstep);
        }
        else
        {
            td_field_manager_->prepare_interval(this->totstep, this->totstep);
        }
        elecstate::H_TDDFT_pw::set_field_state(*td_field_manager_);
        if (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
        { this->validate_unitary_field_state(ucell); }
        td_p->set_A_prop(this->totstep, td_field_manager_->A_prop_ha());
        if (this->inp_->out_vecpot && GlobalV::MY_RANK == 0)
        {
            ModuleIO::write_td_vector_pot(PARAM.globalv.global_out_dir, this->totstep, td_field_manager_->A_prop_ha());
        }
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ax(t)", TD_info::A_prop_ha[0]);
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ay(t)", TD_info::A_prop_ha[1]);
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Az(t)", TD_info::A_prop_ha[2]);
    }

    if (this->inp_->td_stype == 0)
    {
        td_field_manager_->prepare_sample(this->totstep);
        elecstate::H_TDDFT_pw::set_field_state(*td_field_manager_);
    }
    if (this->inp_->out_efield && GlobalV::MY_RANK == 0)
    {
        ModuleIO::write_td_field_values(*td_field_manager_, PARAM.globalv.global_out_dir);
    }

    // A moving substep already prepared CE, EXX and the SCF input at its own geometry.
    if (estep != 0 && !moving)
    {
        this->CE.update_all_dis(ucell);
        auto& charge_warning = GlobalV::ofs_warning;
        const module_charge::AtomicRhoCfg atomic_rho_cfg_tddft{PARAM.inp.nelec,
                                                               PARAM.inp.test_charge,
                                                               PARAM.globalv.domag,
                                                               PARAM.globalv.domag_z,
                                                               charge_warning};
        this->CE.set_fixed_atomic_cache(this->inp_->fixed_atoms && !ucell.cell_parameter_updated);
        this->CE.extrapolate_charge(&this->Pgrid,
                                    ucell,
                                    &this->chr,
                                    *this->pw_rhod,
                                    &this->sf,
                                    GlobalV::ofs_running,
                                    charge_warning,
                                    atomic_rho_cfg_tddft,
                                    PARAM.globalv.has_float_data);
        // CE still owns the displacement history and structure factors. Replace
        // only the first SCF input, before init_scf builds V and iter_init saves rho.
        if (predictor)
        {
            auto* dm = this->dmat.dm->get_dmr_ptr(1);
            const module_rt::DensityPredictor::View state{dm->get_wrapper(), dm->get_nnr(), this->chr.rho, this->chr.nrxx};
            work.predicted = predictor->apply(totstep, state);
        }
        this->exx_nao.before_scf(ucell, this->kv, this->orb_, this->p_chgmix, totstep, *this->inp_, this->exx_info_);
        elecstate::init_scf(ucell,
                            this->Pgrid,
                            this->sf.strucFac,
                            this->locpp.numeric,
                            istep,
                            PARAM.globalv.global_out_dir,
                            *this->inp_,
                            this->pelec,
                            this->exx_info_.info_global.cal_exx);

        if (totstep <= this->inp_->td_tend + 1)
        {
            TD_info::evolve_once = true;
        }
    }
    //----------------------------------------------------------------
    // 2) SCF iterations
    //----------------------------------------------------------------
    this->prepare_restart_exx_density(ucell);
    work.ground_state = (istep == 0 && estep == 0 && this->inp_->init_wfc != "file");
    this->scf_thr = work.ground_state || this->inp_->td_scf_thr <= 0.0
                        ? this->inp_->scf_thr
                        : this->inp_->td_scf_thr;
    if (moving && options.drift_trace)
    {
        for (int a = 0; a < ucell.nat; ++a)
        {
            const auto& atom = ucell.atoms[ucell.iat2it[a]];
            const int ia = ucell.iat2ia[a];
            auto& out = scf_log;
            out << "RT_DRIFT q=" << this->totstep << " j=" << estep + 1 << " atom=" << a;
            for (int d = 0; d < 3; ++d)
            {
                out << " f" << d << "=" << std::setprecision(16) << atom.taud[ia][d]
                    << " u" << d << "=" << atom.dis[ia][d] << " image" << d << "=" << atom.boundary_shift[ia][d];
            }
            out << '\n';
        }
    }
    scf_log << "RT SCF threshold = " << std::scientific << std::setprecision(16)
                         << this->scf_thr << (work.ground_state ? " (initial)" : " (propagation)")
                         << std::endl;
    this->maxniter = (this->totstep > 0 && this->inp_->td_scf_nmax > 0)
                         ? this->inp_->td_scf_nmax
                         : this->inp_->scf_nmax;
    this->niter = this->maxniter;
    this->diag_ethr = this->inp_->pw_diag_thr;
    if (this->inp_->nspin == 4 && this->inp_->dft_plus_u == 1
        && (this->inp_->scf_algorithm == "hg_it" || this->inp_->scf_algorithm == "hg_rt")
        && this->totstep > 0 && estep == 0)
    {
        this->dftu_->spinor_state.reset();
        std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
        for (const auto* matrix : this->dmat.dm->get_dmr_vec())
        {
            append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
        }
        DFTU_LCAO::refresh_spinor(*this->dftu_, *this->dmat.dm, ucell.nat, state_phase);
    }
    // A cold start, checkpoint replay or response worker does not advance this
    // physical map. An ordinary endpoint and a restored sewing endpoint do.
    const auto& input = *this->inp_;
    work.propagate = input.init_wfc == "file" ? this->totstep > TD_info::estep_shift : this->totstep >= 1;
    const bool ordinary = options.ordinary;
#ifdef __MPI
    if (!work.propagate && this->totstep == 0 && input.init_wfc == "file"
        && input.scf_algorithm != "hg_it" && input.scf_algorithm != "hg_rt")
    {
        // This loop mixes the input density but never evolves or
        // diagonalizes the file orbitals. The TD phase and geometry stay
        // fixed. Do not reuse the unphased density built by init_dm.
        const bool supported_spin = input.nspin == 1 || input.nspin == 2 || input.nspin == 4;
        const bool reuse = options.automatic && supported_spin && (options.spatial || (input.nspin == 4 && input.device == "cpu"))
            && !input.mdp.md_restart && !input.ocp && !input.mixing_dmr && !input.mixing_tau
            && !input.sc_mag_switch && !this->exx_info_.info_global.cal_exx && input.symmetry == "-1"
            && this->response_phase_ == ResponseWorkerPhase::Unprepared && this->chr.nrxx > 0
            && module_rt::zone_policy::selected(options.seed.get(), "reuse", true);
        int missing = !reuse;
        Parallel_Reduce::reduce_all(missing);
        if (!missing)
        {
            const std::size_t density_size = static_cast<std::size_t>(input.nspin) * this->chr.nrxx;
            initial_file_density_.resize(density_size);
        }
    }
    const bool noncollinear_mag = module_rt::spinor_policy::noncollinear_magnetization(
        input.nspin, input.noncolin);
    const bool tau_operator = XC_Functional::get_ked_flag() || XC_Functional::get_need_laplacian();
    const bool cpu_double = input.device == "cpu" && input.precision == "double"
        && input.gint_precision == "double";
    if (module_rt::spinor_policy::pauli_grid(options.automatic, options.grid, noncollinear_mag,
            cpu_double, input.gamma_only, this->exx_info_.info_global.cal_exx,
            tau_operator || input.mixing_tau))
    {
        // Prepare on the current geometry only. Both the panel and ordinary
        // integrators gather the same packed spin block before local work.
        ModuleGint::Gint::prepare_pauli_grid(true);
    }
#endif
    const char* position_mode = options.position.get();
    const bool scalar_positions = input.nspin == 1 && !input.shg_imag_time && std::is_same<TR, double>::value;
    const bool spinor_positions = module_rt::spinor_policy::position_sharing(
        options.automatic, position_mode != nullptr,
        module_rt::spinor_policy::spinor_wavefunction(input.nspin, input.lspinorb, input.noncolin),
        std::is_same<TR, std::complex<double>>::value, this->pv.get_block_size() % 2 == 0,
        input.gamma_only, this->exx_info_.info_global.cal_exx);
    const bool current_geometry = moving
        || (scalar_positions && use_td_moving_gauge && istep > 0 && input.estep_per_md == 1);
    work.share_positions = ordinary && (scalar_positions || spinor_positions)
        && input.td_stype == 2 && TD_info::out_current == 2
        && input.device == "cpu" && input.calculation == "md"
        && this->response_phase_ == ResponseWorkerPhase::Unprepared
        && module_rt::zone_policy::share_position(position_mode, this->use_td_moving_gauge, current_geometry,
            options.automatic && !input.td_orthonormalize_diagnostics
            && !input.td_sewing_diagnostics && input.kpar == 1 && input.bndpar == 1);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::configure_trials(
    UnitCell& ucell, TrialWorkspace& work, std::ostream& scf_log)
{
    const auto& options = *execution_;
    const auto& input = *this->inp_;
    const bool ordinary = options.ordinary;
    const bool prepared_drift = work.moving;
    const bool propagate = work.propagate;
    auto* secants = work.secants;
    auto& plan = work.plan;
    auto& schedule = work.schedule;
    schedule.reserve_readers(input, this->maxniter);
    const bool panel_window = schedule.permits_proposal(2);
    work.checks.step = this->totstep;
    // The sampled spinor path retains precedence. An ordinary SCF seed
    // requires neither an onsite projection nor a static bias.
    const bool ordinary_spinor_drift = !input.shg_imag_time
        && module_rt::spinor_policy::noncollinear_magnetization(input.nspin, input.noncolin)
        && !input.dft_plus_u && !input.mixing_dmr && !input.gamma_only && input.symmetry == "-1"
        && !input.cal_stress && !input.td_orthonormalize_diagnostics;
    const bool spinor_drift = prepared_drift && !work.sample_grid && input.nspin == 4
        && ((options.native_soc && ModuleRT::uses_onsite_u_endpoint(input) && !input.td_orthonormalize_diagnostics)
            || ordinary_spinor_drift);
    const bool spatial_fit_layout = !input.shg_imag_time && !input.dft_plus_u && !input.mixing_dmr
        && (input.nspin == 1 || (input.nspin == 2 && prepared_drift));
    const bool frozen_drift = work.moving_basis && ordinary
        && module_rt::zone_policy::frozen_gaussian(input.smearing_method, input.nspin,
                                                   input.td_orthonormalize, this->fixed_occupied_set_.ready());
    const bool physical_map = propagate && this->response_phase_ == ResponseWorkerPhase::Unprepared
        && (input.smearing_method == "fixed" || frozen_drift) && !this->exx_info_.info_global.cal_exx
        && this->scf_ene_thr <= 0.0;
    if (physical_map && options.mixing_supported && (spatial_fit_layout || spinor_drift))
    {
        const bool eligible = input.nspin == 1 && !this->use_td_moving_gauge && !input.td_orthonormalize_diagnostics;
        const bool fresh = ordinary && !input.fixed_atoms && this->chr.nrxx > 0;
        const bool mobile = eligible && secants && fresh && input.estep_per_md == 1
            && input.mdp.md_type == "nve" && !ucell.cell_parameter_updated;
        // All directions published to a later geometry come from
        // differences of full trials at a single geometry.
        bool local_drift = false;
        bool local_host = false;
        bool local_seed = false;
#ifdef __MPI
        const char* prediction = options.predict.get();
        // A single electronic step prepares its geometry in runner, outside
        // the split-interval loop. Only fit trials at this same geometry.
        const bool single_step = work.moving_basis && input.estep_per_md == 1
            && input.nspin == 1 && input.smearing_method == "fixed";
        const bool at_geometry = prepared_drift || single_step;
        const bool conservative = module_rt::zone_policy::conservative_fit(frozen_drift, input.nspin, this->scf_thr);
        const bool can_fit = secants && fresh && !work.predictor && !ucell.cell_parameter_updated && input.symmetry == "-1"
            && this->chr.nspin == input.nspin && this->chr.nrxx <= std::numeric_limits<int>::max() / input.nspin
            && options.automatic && (options.spatial || spinor_drift);
        local_drift = can_fit && module_rt::zone_policy::drift_fit(at_geometry, options.scf.get(), prediction, conservative);
        // Unlike a drift fit these proposals leave the host Broyden
        // history in control. Do not change explicit predictor choices.
        local_seed = can_fit && conservative && input.nspin == 1
            && module_rt::zone_policy::host_trial_occupations(input.smearing_method, prepared_drift, frozen_drift)
            && !input.scf_os_stop
            && !options.fit_override() && !options.check.get()
            && this->pw_rhod->nplane > 0
            && module_rt::zone_policy::motion(true, true, prediction) == module_rt::zone_policy::Motion::Predict;
        // Time extrapolation does not interpolate or redistribute a slab.
        // The original host sequence still needs the two-axis stencil.
        local_host = local_seed && this->pw_rhod->nx >= 4 && this->pw_rhod->ny >= 4
            && this->pw_rhod->nx % 2 == 0 && this->pw_rhod->ny % 2 == 0;
#endif
        const char* history = options.history.get();
        const bool single_fit = local_drift && use_td_moving_gauge && input.estep_per_md == 1 && input.nspin == 1;
        const bool has_override = options.fit_override();
        const bool choose_fit = single_fit && !has_override;
        const bool prefer_grid = choose_fit && module_rt::zone_policy::prefer_grid_response(
            this->pv.get_global_row_size(), this->pw_rhod->nxyz);
        const bool reuse_fit = module_rt::zone_policy::selected(history, "secants", choose_fit && !prefer_grid);
        // Time extrapolation on less regular meshes was checked for
        // tight residuals. Preserve the looser host path for those grids.
        const bool time_seed = local_seed && (local_host || this->scf_thr <= 1.e-8)
            && frozen_drift && prepared_drift && this->CE.get_pot_order() == 3
            && module_rt::time_density::available(input, this->totstep, this->CE.get_rho_extr(), this->scf_thr);
        const int affordable = module_rt::zone_policy::interior_budget(
            this->pw_rhod->nxyz, this->scf_thr, this->maxniter);
        const bool reducible = ModuleGint::PeriodicTrial::thin_axes(this->pw_rhod->nx, this->pw_rhod->ny);
        const bool prefer_interior = panel_window && time_seed && reducible && input.estep_per_md > 1
            && !options.custom_grid();
        bool matched = false;
#ifdef __MPI
        const auto& grid = *this->pw_rhod;
        if (prefer_interior && affordable > 0 && this->gint_info_)
        {
            const auto* split = this->gint_info_->paired_grid();
            matched = split
                ? split->matches_fft(grid.nx, grid.ny, grid.nz, grid.startz_current, grid.nplane, this->chr.nrxx)
                : this->gint_info_->matches_native_slab(grid.nx, grid.ny, grid.nz, grid.startz_current,
                                                        grid.nplane, this->chr.nrxx);
        }
#endif
        using V = module_rt::TrialVotes;
        V votes;
        votes.offer(V::Direct, eligible && options.scf.is("direct"));
        votes.offer(V::Secant, eligible && secants && options.scf.is("secant"));
        votes.offer(V::Spectral, eligible && secants && options.scf.is("spectral"));
        votes.offer(V::Start, eligible && secants && fresh && options.scf.is("spectral_start"));
        votes.offer(V::Channels, eligible && secants && fresh && options.scf.is("channels"));
        votes.offer(V::Recycle, mobile && options.scf.is("recycle"));
        votes.offer(V::RecycleChannels, mobile && options.scf.is("recycle_channels"));
        votes.offer(V::Cumulative, mobile && options.scf.is("cumulative"));
        votes.offer(V::Contracting, mobile && options.scf.is("contracting"));
        votes.offer(V::Drift, local_drift);
        votes.offer(V::ReuseDrift, local_drift && !input.shg_imag_time && !input.dft_plus_u && reuse_fit);
        votes.offer(V::HostTrials, local_host && panel_window);
        votes.offer(V::TimeSeed, time_seed);
        votes.offer(V::OneInterior, prefer_interior && affordable >= 1);
        votes.offer(V::TwoInterior, prefer_interior && affordable >= 2);
        votes.offer(V::MatchingSlab, matched);
        Parallel_Reduce::reduce_all(votes.veto, V::Count);
        plan = module_rt::TrialPlan::resolve(votes);
        schedule.interior = plan.interior;
        if (plan.time_seed())
        {
            work.panel_response.native_slab = plan.interior > 0;
            const double alpha = module_rt::time_density::coefficient(input.td_gauss_freq.front(), input.td_dt);
            auto& charge_history = this->CE;
            module_rt::time_density::correct(
                this->chr.rho[0], charge_history.get_delta_rho1()[0].data(),
                charge_history.get_delta_rho2()[0].data(), charge_history.get_delta_rho3()[0].data(),
                this->chr.nrxx, ucell.omega, charge_history.get_alpha(), charge_history.get_beta(), alpha);
            this->chr.renormalize_rho(input.nelec, ucell.omega);
            this->pelec->pot->update_from_charge(&this->chr, &ucell);
            scf_log << "RT_TIME_SEED q=" << this->totstep << " alpha=" << alpha << '\n';
        }
        if (plan.host_trials())
        {
            work.panel_response.residual_products = true;
            work.panel_response.sampled = true;
            schedule.sequence = true;
            schedule.ready = true;
        }
        if (plan.fit())
        {
            const int points = this->chr.nrxx * input.nspin;
            secants->begin(this->totstep, points, input.mixing_ndim, input.fixed_atoms);
        }
        if (plan.recycle())
        {
            const auto& pw = *this->pw_rhod;
            work.response_layout = {pw.nx, pw.ny, pw.nz, pw.startz_current, pw.nplane, pw.poolrank, pw.poolnproc,
                               ucell.nat, this->kv.get_nks(), input.nbands, static_cast<int>(plan.channels()),
                               input.nspin, static_cast<int>(plan.drift())};
            const auto& previous = this->real_space_hs_history_;
            const bool matched = previous.ready() && previous.electronic_step() == this->totstep - 1
                && previous.source_version() == this->accepted_source_version_ && previous.layout_owner() == &this->pv;
            secants->recycle(matched ? work.previous_response.get() : nullptr, this->accepted_source_version_, work.response_layout);
            scf_log << "RT_SCF_RECYCLE q=" << this->totstep << " rank=" << secants->recycled_rank() << '\n';
        }
#ifdef __MPI
        if (plan.recycle() && plan.drift())
        {
            // The original geometry, charge and FFT arrays must cover
            // the same slab. A local refusal keeps the full map everywhere.
            const auto& pw = *this->pw_rhod;
            const int local_points = this->chr.nrxx;
            int use_native = choose_fit && !prefer_grid && !input.scf_os_stop
                && !input.td_kpoint_symmetry && !input.td_fixed_sewing_frame
                && !options.slab && !options.check.get()
                && !options.grid && panel_window
                && this->maxniter >= 3 && !pw.gamma_only && pw.npw > 0
                && pw.nx >= 4 && pw.ny >= 4 && pw.nz >= 4
                && pw.nx % 2 == 0 && pw.ny % 2 == 0 && pw.nz % 2 == 0
                && this->gint_info_ && this->gint_info_->matches_native_slab(
                    pw.nx, pw.ny, pw.nz, pw.startz_current, pw.nplane, local_points);
            Parallel_Reduce::reduce_min(use_native);
            if (use_native)
            {
                work.full_history.reset(new module_rt::DensitySecants);
                work.full_history->begin(this->totstep, local_points, input.mixing_ndim, false);
                work.panel_response.native_slab = true;
                work.panel_response.mesh.interlace(pw);
                work.panel_response.sampled = true;
                work.panel_response.residual_products = true;
                schedule.sequence = true;
                schedule.ready = true;
            }
        }
#endif
        if (plan.start() && !plan.recycle() && (!plan.drift() || single_fit))
        {
            const char* request = options.response.get();
            if (prefer_grid) { request = "residual"; }
            const bool allow = (mobile || single_fit) && !input.scf_os_stop && input.symmetry == "-1"
                && !input.td_kpoint_symmetry && !input.td_fixed_sewing_frame
                && panel_window && !work.predictor && request;
            const char* study = options.fit.get();
            if (prefer_grid) { study = "field_reuse"; }
            const bool blocking = (mobile || single_fit) && plan.channels() && study;
            int unavailable[] = {!(allow && std::string(request) == "pair"),
                                 !(allow && std::string(request) == "wide"),
                                 !(blocking && std::string(study) == "blocks"),
                                 !(blocking && std::string(study) == "reciprocal"),
                                 !(blocking && std::string(study) == "spatial"),
                                 !(allow && std::string(request) == "mesh" && this->pw_rhod->nx >= 4
                                   && this->pw_rhod->ny >= 4 && this->pw_rhod->nx % 2 == 0
                                   && this->pw_rhod->ny % 2 == 0 && this->pw_rhod->nplane > 0),
                                 !(blocking && std::string(study) == "weighted"),
                                 !(allow && plan.contracting() && std::string(request) == "sequence"
                                   && this->pw_rhod->nx >= 4 && this->pw_rhod->ny >= 4
                                   && this->pw_rhod->nx % 2 == 0 && this->pw_rhod->ny % 2 == 0
                                   && this->pw_rhod->nplane > 0),
                                 !(blocking && std::string(study) == "field"),
                                 !(blocking && std::string(study) == "field_reuse"),
                                 !(allow && plan.contracting() && (std::string(request) == "interlaced"
                                                           || std::string(request) == "residual")
                                   && !this->pw_rhod->gamma_only && this->pw_rhod->nx >= 4
                                   && this->pw_rhod->ny >= 4 && this->pw_rhod->nz >= 4
                                   && this->pw_rhod->nx%2 == 0 && this->pw_rhod->ny%2 == 0
                                   && this->pw_rhod->nz%2 == 0 && this->pw_rhod->nplane > 0
                                   && this->pw_rhod->npw > 0),
                                 !(allow && std::string(request) == "residual")};
            Parallel_Reduce::reduce_all(unavailable, 12);
            const bool no_field = unavailable[8] && unavailable[9];
            if (!unavailable[10]) { work.panel_response.mesh.interlace(*this->pw_rhod); }
            work.panel_response.residual_products = !unavailable[10] && !unavailable[11];
            schedule.sequence = !unavailable[7] || work.panel_response.residual_products;
            if (!unavailable[6] || !no_field) { work.weighted_fit = secants->use_weighted_stencil(*this->pw_rhod); }
            if (!no_field) { work.field_fit = secants->enable_field(*this->pw_rhod); }
            if (work.field_fit && !unavailable[9]) { secants->reuse_field(); }
            if (!unavailable[4]) { work.spatial_fit = secants->use_stencil(*this->pw_rhod, 3); }
            work.reciprocal_fit = !unavailable[3];
            work.blocked_fit = !unavailable[2] || work.reciprocal_fit || !unavailable[4] || !unavailable[6] || !no_field;
            work.panel_response.sampled = !unavailable[5] || schedule.sequence || !unavailable[10];
            schedule.ready = !unavailable[0] || !unavailable[1] || work.panel_response.sampled;
            work.panel_response.ratio = work.panel_response.sampled ? 0.0 : (!unavailable[0] ? 1.e-3 : 2.e-2);
        }
    }
    // For the scalar residual path only. Disagreement keeps the existing
    // schedule on every rank. Fixed 2/3/4 variants are experimental controls.
    if (schedule.interior)
    {
        work.panel_response.mesh.allow_stripes();
        work.panel_response.sampled = true;
        work.panel_response.residual_products = true;
        work.panel_response.ratio = 0.0;
        schedule.ready = true;
        schedule.sequence = false;
        schedule.full_at = 2 + schedule.interior;
    }
    else if (work.full_history)
    {
        // Only the second iteration may use the interlaced residual.
        schedule.full_at = 3;
    }
    else if (work.panel_response.residual_products)
    {
        const char* value = options.check.get();
        const std::string policy = value ? value : "";
        int veto[] = {policy != "2", policy != "3", policy != "4", policy != "auto", policy != "cost"};
        Parallel_Reduce::reduce_all(veto, 5);
        for (int i = 0; i < 3; ++i)
        {
            if (!veto[i]) { schedule.full_at = 2 + i; }
        }
        schedule.price = !veto[4];
        schedule.adaptive = schedule.price || !veto[3];
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::observe_trial(
    TrialWorkspace& work, int iter, bool proposal, std::ostream& scf_log)
{
    const auto& input = *this->inp_;
    const auto& plan = work.plan;
    const auto& schedule = work.schedule;
    auto* secants = work.secants;
        const auto fit_start_time = ac::now();
        using GridMap = module_rt::DensitySecants::GridMap;
        const GridMap grid_map = work.panel_response.sampled && proposal ? GridMap::Sampled : GridMap::Full;
        const bool rebase = secants->rebases(grid_map);
        if (work.full_history && !proposal)
        {
            work.full_history->record_full(this->chr.rho_save[0], this->chr.rho[0]);
        }
        // A small sampled residual may still suggest the next input.
        // Only the independent full-resolution map is carried forward.
        const bool propose = this->drho >= this->scf_thr || ((work.full_history || schedule.interior) && proposal);
        if (plan.drift() && input.nspin > 1)
        {
            secants->observe_spin(this->chr.rho_save, this->chr.rho, input.nspin, propose, work.correction);
        }
        else if (work.blocked_fit)
        {
            secants->observe_blocks(this->chr.rho_save[0], this->chr.rho[0], propose, work.correction,
                                     work.reciprocal_fit, grid_map);
        }
        else if (plan.channels())
        {
            secants->observe_channels(this->chr.rho_save[0], this->chr.rho[0], propose, work.correction,
                                       grid_map);
        }
        else
        {
            secants->observe(this->chr.rho_save[0], this->chr.rho[0], propose, work.correction, plan.spectral());
        }
        scf_log << "RT_SCF_FIT q=" << this->totstep << " iter=" << iter << " drho=" << this->drho
                << " rank=" << secants->rank() << " uncovered=" << secants->uncovered()
                << " reused=" << secants->field_recoveries()
                << " field=" << work.field_fit << " rebase=" << rebase << " weighted=" << work.weighted_fit << " spatial=" << work.spatial_fit << " blocks=" << work.blocked_fit << " reciprocal=" << work.reciprocal_fit
                << " seconds=" << ac::now() - fit_start_time << " proposed=" << !work.correction.empty() << '\n';
}

#ifdef __MPI
template <typename TR, typename Device>
ModuleGint::LocalFieldWindow* ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_local_field(
    const UnitCell& cell, const TrialWorkspace& work, bool restored, bool end_drift)
{
    const auto& input = *this->inp_;
    const bool moving_basis = this->use_td_moving_gauge;
    const bool affordable = module_rt::zone_policy::local_field_budget(
        this->pw_rhod->nxyz, this->scf_thr, input.estep_per_md, this->maxniter);
    // As with the time seed, eligibility is independent of past residuals.
    // All ranks in a single pool must agree even if a local grid is absent.
    if (input.kpar != 1 || input.bndpar != 1 || input.nspin != 1 || !affordable || !(work.moving || restored))
    {
        local_field_.reset();
        return nullptr;
    }
    // A checkpoint stores the SCF input but not the mixer's decisions.
    // Decide whether to keep its full operator from reproducible facts,
    // including the pulse window, on both continuous and replay paths.
    const bool anchor = (end_drift || restored) && module_rt::time_density::available(
        input, this->totstep, this->CE.get_pot_order(), this->scf_thr);
    const bool advancing = work.moving && !restored;
    const bool exchange = this->exx_info_.info_global.cal_exx;
    const auto mode = work.plan.local_field(advancing, anchor, work.schedule.ready, exchange);
    const bool enabled = execution_->local_field_supported && moving_basis
        && mode != module_rt::FieldMode::Off && this->gint_info_;
    bool rebuild = mode == module_rt::FieldMode::Rebuild;
    for (int i = 0; enabled && !rebuild && i < cell.nat; ++i)
    {
        const auto& image = cell.atoms[cell.iat2it[i]].boundary_shift[cell.iat2ia[i]];
        if (image.x || image.y || image.z) { rebuild = true; }
    }
    if (enabled && !local_field_) { local_field_.reset(new (std::nothrow) ModuleGint::LocalFieldWindow); }
    // A crossing invalidates prior image labels. The full matrix at the
    // new geometry can still seed a new sequence, just as after replay.
    int veto[] = {!enabled || !local_field_, rebuild};
    Parallel_Reduce::reduce_all(veto, 2);
    if (veto[0])
    {
        local_field_.reset();
        return nullptr;
    }
    local_field_->arrive(this->totstep, veto[1] != 0);
    return local_field_.get();
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::sample_response(
    UnitCell& ucell, TrialWorkspace& work, int iter, const module_rt::zone_sampling::Policy& interval, bool interior)
{
    const auto& input = *this->inp_;
    const bool moving = work.moving;
    const auto density_view = [&]()
    {
        auto* dm = this->dmat.dm->get_dmr_ptr(1);
        return module_rt::DensityPredictor::View{dm->get_wrapper(), dm->get_nnr(), this->chr.rho, this->chr.nrxx};
    };
    const auto start=ac::now();
    auto& grid_trial = *handoff_->sampling;
    work.sample_grid = work.sample_grid && grid_trial.enable(this->pv.comm());
    const auto n=this->chr.nrxx;
    for(int j=0;j<4;++j)
        std::copy_n(this->chr.rho_save[j],n,this->chr.rho[j]);
    this->pelec->pot->update_from_charge(&this->chr,&ucell);
    if(iter==1)work.mix_trial.save(work.mix_trial.y0,this->chr.rho,n);
    const bool follow = moving || this->drho * work.mix_trial.rate >= this->scf_thr;
    int micro = iter == 1 ? 3 : int(follow);
    // At an ionic endpoint SCC forces depend on the last input
    // potential. Preserve the full response sequence on this step.
    const bool adapt = interior && input.scf_thr_type == 2 && iter == 1 && input.nelec > 0.0;
    const double anchor=ac::now();
    double pack = 0;
    double solve = 0;
    double grid = 0;
    for(int i=0;i<micro;++i)
    {
        const auto init=ac::now();
        this->p_hamilt->refresh(true);
        this->p_hamilt->updateHk(0);
        this->p_hamilt->updateHk(this->kv.get_nks()-1);
        auto* ham=static_cast<hamilt::HamiltLCAO<std::complex<double>,TR>*>(this->p_hamilt);
        const auto fold=ac::now();
        this->zone_->probe(*module_rt::complex_bank(ham->getHR()), *this->dmat.dm, interval.sample);
        const auto rho=ac::now();
        LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr,
                            this->inp_->nelec, ucell.omega, false);
        if(iter==1&&i==0)work.mix_trial.first(density_view());
        if(iter==1&&i==1){
            work.mix_trial.correct(totstep,density_view(),this->pv.comm());
            this->chr.renormalize_rho(this->inp_->nelec,ucell.omega);
            work.mix_trial.save(work.mix_trial.estimate,this->chr.rho,n);
        }
        if(iter==1&&i==2)work.mix_trial.save(work.mix_trial.third,this->chr.rho,n);
        if (adapt && i < 2)
        {
            const double scale = ucell.omega / this->pw_rho->nxyz / input.nelec;
            const bool second = i == 1;
            const auto comm = this->pv.comm();
            const double delta = work.mix_trial.predicted_change(second, scale, comm);
            const double decay = second ? work.mix_trial.rate : delta / this->drho;
            if (module_rt::zone_sampling::return_to_full(delta, decay, this->scf_thr))
            {
                micro = i + 1;
            }
        }
        this->pelec->pot->update_from_charge(&this->chr,&ucell);
        pack+=fold-init;solve+=rho-fold;grid+=ac::now()-rho;
    }
    if (work.sample_grid) { grid_trial.disable(micro); }
    std::ostringstream info;
    info << std::scientific << std::setprecision(11) << "TD_PROBE q=" << totstep << " it=" << iter
        << " anchor_k=" << interval.sample.count
        << " sample=" << (micro ? interval.sample.indices.size() : 0)
        << " grid=" << (work.sample_grid ? "paired" : "full")
        << " exact_blocks=" << (work.sample_grid ? grid_trial.kept : grid_trial.tiles)
        << " compact_blocks=" << (work.sample_grid ? grid_trial.tiles - grid_trial.kept : 0)
        << " repeats=" << micro << " begin_s=" << (anchor-start)
        << " hr_s=" << pack << " delta_s=" << solve << " rho_v_s=" << grid << " total_s=" << ac::now()-start;
    std::cout<<info.str()<<std::endl;
}
#endif

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::advance_rt_electronic_step(
    UnitCell& ucell, const ElectronicStep& step, const module_rt::zone_sampling::Policy& interval,
    module_rt::DensityPredictor* predictor, module_rt::DensitySecants* secants)
{
    step.validate(this->totstep);
    const int istep = step.ionic;
    const int estep = step.index;
    // Consume once, even on failure, replay, a mode change or a discontinuity.
    const auto& directories = PARAM.globalv;
    const StepIO io{GlobalV::ofs_running, directories.global_readin_dir, directories.global_out_dir};
    TrialWorkspace work(io);
    work.previous_response = std::move(this->accepted_response_);
    work.secants = secants;
    work.predictor = predictor != nullptr;
    auto& route = *handoff_;
    using module_rt::zone_sampling::Handoff;
    const bool handoff = interval.handoff != Handoff::Off;
    const bool micro_enabled = interval.micro;
    work.sample_grid = micro_enabled;
    work.moving_basis = use_td_moving_gauge && istep > 0;
    const bool moving = work.moving_basis && this->inp_->estep_per_md > 1;
    work.moving = moving;
    if ((estep == 0 || moving) && (handoff || micro_enabled))
    {
        if (estep == 0) { route.begin(this->totstep + 1); }
        else { route.change_geometry(); }
    }
    if (micro_enabled && !route.sampling) { route.sampling = std::make_shared<spatial_probe::Dual>(); }
    if (!micro_enabled) { route.sampling.reset(); }
    const bool carry = !moving && !step.final();
    route.start(this->totstep + 1, interval, carry);
    ac::OperatorScope operators(route);

    if(route.fast()&&route.saved){
        ac::check(route.prev_source==this->accepted_source_version_,this->pv.comm(),"left source mismatch");
    }
    if(route.fast() && estep==0){
        this->Hk_laststep=ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
        this->Sk_laststep=ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    }
    auto& scf_log = work.io.log;
    // Consume the arrival once. Only a trial inside it can be retried.
    this->totstep = step.expected_step;
    prepare_trial_input(ucell, istep, estep, work, predictor, scf_log);
    const auto& input = *this->inp_;
    const TD_info* position_owner = work.share_positions ? this->td_p : nullptr;
    module_rt::PositionScope position_scope(position_owner, this->totstep);
    const bool response_worker = this->response_phase_ != ResponseWorkerPhase::Unprepared;
    const module_rt::EndpointReaders::Step timing{totstep, TD_info::estep_shift, step.final(),
        use_td_moving_gauge, this->exx_info_.info_global.cal_exx, response_worker, step.defer_fixed, step.next_overwrites};
    auto readers = module_rt::EndpointReaders::plan(input, timing);
    const bool hg_initial = this->totstep == 0
        && (input.scf_algorithm == "hg_it" || input.scf_algorithm == "hg_rt");
    if (hg_initial)
    {
        const bool matched_field
            = (td_field_manager_->efield_ha() * 2.0 - input.hg_field_ry_bohr()).norm() < 1e-10
              && td_field_manager_->A_state_ha().norm() < 1e-12
              && td_field_manager_->A_prop_ha().norm() < 1e-12;
        if (!matched_field)
        {
            ModuleBase::WARNING_QUIT(
                "HG-RT",
                "Initial HG RT frame requires A=0 and total E(0) equal to hg_dc_field.");
        }
        TD_info::evolve_once = true;
        this->p_hamilt->refresh(true);
        this->solve_hg(ucell, 0);
        this->chr.save_rho_before_sum_band();
        this->current_density_frame_.electronic_step = 0;
        this->current_density_frame_.source_A_ha = this->td_field_manager_->A_state_ha();
        ModuleBase::matrix potential_before;
        ModuleBase::matrix charge_before;
        if (readers.capture_scc || readers.native_scc)
        {
            potential_before = this->pelec->pot->get_eff_v();
            charge_before.create(this->inp_->nspin, this->chr.nrxx);
            for (int spin = 0; spin < this->inp_->nspin; ++spin)
            {
                std::copy(this->chr.rho[spin], this->chr.rho[spin] + this->chr.nrxx,
                          charge_before.c + spin * this->chr.nrxx);
            }
        }
        module_rt::NativeEndpointSccView scc_view{this->pelec->vnew, potential_before, charge_before};
        const double accepted_at = ac::now();
        this->commit_rt_endpoint(ucell, 0, this->niter, readers, scc_view, accepted_at, work.io,
                                 this->psi != nullptr, this->dmat.dm != nullptr);
        this->deliver_rt_endpoint(ucell, readers, work, predictor);
        const auto accepted_field_ry = td_field_manager_->efield_ha() * 2.0;
        const auto& accepted_a_ha = td_field_manager_->A_state_ha();
        scf_log << std::setprecision(15)
                << "HG_RT_ACCEPT step 0 E_Ry_bohr "
                << accepted_field_ry.x << " " << accepted_field_ry.y << " " << accepted_field_ry.z
                << " A_state_ha " << accepted_a_ha.x << " " << accepted_a_ha.y << " " << accepted_a_ha.z
                << " A_norm " << accepted_a_ha.norm()
                << " iterations " << this->niter << std::endl;
        return true;
    }
    configure_trials(ucell, work, scf_log);
    if (!solve_rt_trials(ucell, istep, work, readers, interval, predictor)) { return false; }
    deliver_rt_endpoint(ucell, readers, work, predictor);
    if (input.scf_algorithm == "hg_it" || input.scf_algorithm == "hg_rt")
    {
        const auto accepted_field_ry = td_field_manager_->efield_ha() * 2.0;
        const auto& accepted_a_ha = td_field_manager_->A_state_ha();
        scf_log << std::setprecision(15)
                << "HG_RT_ACCEPT step " << this->totstep
                << " E_Ry_bohr " << accepted_field_ry.x << " " << accepted_field_ry.y << " " << accepted_field_ry.z
                << " A_state_ha " << accepted_a_ha.x << " " << accepted_a_ha.y << " " << accepted_a_ha.z
                << " A_norm " << accepted_a_ha.norm()
                << " drho " << std::scientific << this->drho << std::defaultfloat
                << " iterations " << this->niter << std::endl;
    }
    return true;
}

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::solve_rt_trials(
    UnitCell& ucell, int istep, TrialWorkspace& work, module_rt::EndpointReaders& readers,
    const module_rt::zone_sampling::Policy& interval, module_rt::DensityPredictor* predictor)
{
    auto& route = *handoff_;
    auto& scf_log = work.io.log;
    const auto& input = *this->inp_;
    const auto& options = *execution_;
    const bool moving = work.moving;
    const bool micro_enabled = interval.micro;
    bool conv_esolver = false;
    const auto density_view = [&]()
    {
        auto* dm = this->dmat.dm->get_dmr_ptr(1);
        return module_rt::DensityPredictor::View{dm->get_wrapper(), dm->get_nnr(), this->chr.rho, this->chr.nrxx};
    };
    const auto occupation = [&]()
    {
        if (!ModuleRT::uses_onsite_u_endpoint(*this->inp_))
        {
            return std::vector<double>{};
        }
        const double energy = this->pelec->f_en.etot;
        return module_rt::capture_native_endpoint_dftu(ucell, this->kv, this->kv, *this->td_field_manager_,
            *this->dftu_, this->inp_->onsite_radius, energy).occupation;
    };
    const auto& plan = work.plan;
    auto& schedule = work.schedule;
    const auto* prior_checks = work.previous_response ? &work.previous_response->checks : nullptr;
    using Update = module_charge::DirectDensity;
    Update direct_step = plan.host_trials() ? Update(work.correction, Update::Progress::HostMixer)
                                    : plan.contracting() ? Update(work.correction, Update::Progress::Contracting)
                                    : plan.cumulative() ? Update(work.correction, Update::Progress::SinceStart)
                                    : Update(work.correction, plan.start());
    Update field_guess = Update::initial_guess();
    const std::string& endpoint_directory = work.io.output;
    // A diagnostic run can retain the actual input/output pairs for
    // offline comparisons without modifying the iteration or its state.
    if (options.sample.is("mesh") && work.blocked_fit && !schedule.ready)
    {
        const auto& pw = *this->pw_rhod;
        if (pw.nx * pw.ny * pw.nplane == this->chr.nrxx)
        {
            const std::string path = endpoint_directory + "fit_" + std::to_string(this->totstep)
                + "_" + std::to_string(pw.poolrank) + ".bin";
            work.trace.open(path, std::ios::binary | std::ios::out);
            const int stride = pw.nxyz > 1000000 ? 4 : 3;
            const int header[] = {pw.nx, pw.ny, pw.nz, pw.startz_current, pw.nplane, stride};
            work.trace.write(reinterpret_cast<const char*>(header), sizeof(header));
        }
    }
#ifdef __MPI
    // A disagreement must fail on every rank before any companion I/O.
    const int density_action = static_cast<int>(readers.density);
    int bounds[] = {density_action, -density_action, !readers.skip_host_dmk};
    Parallel_Reduce::reduce_comm_in_place(bounds, 3, MPI_MAX, this->pw_rhod->pool_world);
    readers.skip_host_dmk = !bounds[2];
    if (bounds[0] != -bounds[1]) { throw std::logic_error("Inconsistent density companion plan"); }
    const bool gaussian = module_rt::zone_policy::gaussian_smearing(input.smearing_method);
    const auto& state_field = this->td_field_manager_->A_state_ha();
    const module_rt::GaussianSeed seed{this->pelec->wg, input.smearing_sigma,
                                       this->pelec->f_en.demet, this->pelec->eferm.ef};
    const module_rt::ScalarEndpoint endpoint{this->totstep, input.estep_per_md, input.td_dt, ucell,
                                              state_field, gaussian ? &seed : nullptr};
    const bool restored = readers.load_density() && module_rt::load_scalar_input(
        work.io.input, endpoint, *this->pw_rhod, this->chr.rho, this->CE);
    work.restored = restored;
    if (restored)
    {
        // iter_init must see the original SCF input for both the Harris
        // energy and the saved density used to test this trial.
        this->pelec->pot->update_from_charge(&this->chr, &ucell);
        scf_log << "RT_INPUT_RESTORED step=" << this->totstep << '\n';
    }
    else if (readers.load_density())
    {
        std::ifstream marker(work.io.input + "Restart_md.txt");
        ModuleIO::TDGeneration generation;
        if (generation.read(marker))
        {
            throw std::runtime_error("Missing committed RT input density history");
        }
        scf_log << "RT_INPUT_LEGACY step=" << this->totstep
                << " missing density history; replay may differ from a continuous trajectory\n";
    }
    const bool end_drift = readers.final_substep;
    auto* window = prepare_local_field(ucell, work, restored, end_drift);
    const bool predict_field = window && !restored && window->ready();
    const double tone = predict_field
        ? module_rt::time_density::coefficient(input.td_gauss_freq.front(), input.td_dt) : 0.0;
#else
    const bool predict_field = false;
#endif
    int proposal_count = 0;
    bool last_proposal = false;
    for (int iter = 1; iter <= this->maxniter; ++iter)
    {

        if(iter==1)route.mark(1);
        route.mark(2);
        ModuleIO::write_head_td(scf_log, istep, totstep, iter, this->basisname);

        // 3) Initialization of SCF iterations
        this->iter_init(ucell, totstep, iter); // From ESolver_KS_LCAO


        using Evaluation = module_rt::Evaluation;
        const auto evaluation = schedule.request(iter, this->maxniter, direct_step.fallback(), predict_field);
#ifdef __MPI
        const bool request_field = evaluation == Evaluation::Field;
        ModuleGint::LocalFieldTrial field(window, request_field, tone);
        auto* field_grid = window ? this->gint_info_.get() : nullptr;
        if (restored)
        {
            ModuleGint::GintInfo::FieldScope recording(field_grid, &field);
            // A file replay keeps the coefficients fixed. Rebuild the
            // original input Hamiltonian before forming its output density.
            this->p_hamilt->refresh(true);
            this->p_hamilt->updateHk(0);
            // A replay keeps the wave fixed and skips the ordinary solver
            // sweep. Materialize BOTH spin banks on the input density. An
            // uncached bank built after update_pot would see the output instead.
            if (readers.two_spins && this->kv.get_nks() > 1)
            {
                this->p_hamilt->updateHk(this->kv.get_nks() - 1);
            }
        }
#endif
        const bool take = work.sample_grid && iter <= 2;
        if(take)route.sampling->start(this->chr.rho,this->chr.nrxx);

        // 4) Use Hamiltonian to obtain charge density
        // Bracket only the Hamiltonian and charge builds. No grid state
        // leaks into a force, output callback, restart or a new geometry.
        const bool panel = evaluation == Evaluation::Panel;
        const bool preview = panel || evaluation == Evaluation::Anchor;
        work.panel_response.begin(panel);
        bool field_prediction = false;
        bool field_usable = true;
        bool panel_complete = true;
        const bool refresh_anchor = work.panel_response.narrow() && !plan.host_trials() && iter == 3;
        work.panel_response.mesh.refresh(refresh_anchor);
        const double check_start = schedule.price ? ac::now() : 0.0;
        {
            ModuleGint::PanelResponse::Scope view(preview ? &work.panel_response : nullptr);
#ifdef __MPI
            ModuleGint::GintInfo::FieldScope recording(restored ? nullptr : field_grid, &field);
#endif
            this->hamilt2rho(ucell, totstep, iter, this->diag_ethr);
        }
#ifdef __MPI
        field_prediction = field.used();
        if (field_prediction)
        {
            int usable = field.valid_residual(this->drho);
            Parallel_Reduce::reduce_min(usable);
            scf_log << "RT_LOCAL_FIELD q=" << totstep << " history=" << window->size()
                    << " drho=" << this->drho << " usable=" << usable << " end_drift=" << end_drift << '\n';
            field_usable = usable != 0;
        }
#endif
        const bool predicted_map = panel || field_prediction;
        proposal_count += static_cast<int>(predicted_map);
        const double seconds = schedule.price ? ac::now() - check_start : 0.0;
        if (preview)
        {
            const bool early = schedule.adaptive && work.checks.check_next(
                iter, this->drho, this->scf_thr, prior_checks, schedule.price);
            const bool separate = work.full_history != nullptr;
            const bool more = schedule.continue_after(plan, iter, this->drho, this->scf_thr, separate);
            // Every rank schedules the same next map. Reuse the vote for
            // availability and early acceptance, including the longer sequence.
            const bool second = schedule.interior == 2 && iter == 1
                && module_rt::zone_policy::early_residual_trial(this->drho, this->scf_thr);
            const bool incomplete = !work.panel_response.complete();
            int status[] = {incomplete || !more, !early, !second, incomplete};
            Parallel_Reduce::reduce_all(status, 4);
            schedule.advance(iter, !status[0], !status[1], !status[2]);
            panel_complete = !status[3];
            scf_log << "RT_PANEL_RESPONSE q=" << this->totstep << " iter=" << iter
                    << " bcc=" << (work.panel_response.mesh.interlaced() && !work.panel_response.mesh.refreshing())
                    << " narrow=" << work.panel_response.narrow() << " refresh=" << work.panel_response.mesh.refreshing()
                    << " projected_s=" << work.panel_response.mesh.projection_seconds()
                    << " sequence=" << schedule.sequence << " mesh=" << work.panel_response.sampled << " ratio=" << work.panel_response.ratio << " proposal=" << predicted_map << " complete=" << work.panel_response.complete()
                    << " skipped=" << (work.panel_response.mesh.refreshing() ? 0 : work.panel_response.skipped) << " possible=" << work.panel_response.possible
                    << " drho=" << this->drho << '\n';
        }
        using Action = module_rt::TrialAction;
        const auto action = module_rt::classify_trial(field_prediction, field_usable, panel, panel_complete);
        if (action == Action::Retry)
        {
            // Neither failed proposal reaches the mixer, history, or output.
#ifdef __MPI
            if (this->zone_) { this->zone_->finish(iter, false, this->psi[0], scf_log, false); }
#endif
            std::copy_n(this->chr.rho_save[0], this->chr.nrxx, this->chr.rho[0]);
            this->p_hamilt->refresh(true);
            if (panel) { scf_log << "RT_PANEL_RETRY q=" << this->totstep << " iter=" << iter << '\n'; }
            continue;
        }
        const bool proposal = action != Action::Full;
        // Only a complete map may inform this or the next step's schedule.
        if (schedule.adaptive) { work.checks.record(iter, this->drho, proposal, seconds); }
        last_proposal = proposal;

        if (take)
        {
            int missing = !route.sampling->complete(this->chr.rho);
            Parallel_Reduce::reduce_all(missing);
            // A different FFT slab or an empty panel does not invalidate
            // a physical k subset. Use the full grid for its trial maps.
            work.sample_grid = missing == 0;
        }

        if (work.trace.is_open())
        {
            const auto& pw = *this->pw_rhod;
            const int stride = pw.nxyz > 1000000 ? 4 : 3;
            const int first = (stride - pw.startz_current % stride) % stride;
            std::vector<double> snapshot;
            for (int i = 0; i < pw.nx; i += stride)
            {
                for (int j = 0; j < pw.ny; j += stride)
                {
                    const int start = (i * pw.ny + j) * pw.nplane;
                    for (int k = first; k < pw.nplane; k += stride)
                    {
                        snapshot.push_back(this->chr.rho_save[0][start + k]);
                        snapshot.push_back(this->chr.rho[0][start + k]);
                    }
                }
            }
            work.trace.write(reinterpret_cast<const char*>(snapshot.data()), snapshot.size() * sizeof(double));
        }
        // Keep approximate and fresh local potentials off the same secant.
        if (plan.fit() && action != Action::Field && !direct_step.fallback())
        {
            observe_trial(work, iter, proposal, scf_log);
        }

        if (predictor && iter == 1)
        {
            const auto trial = density_view();
            const double scale = ucell.omega / this->pw_rho->nxyz / this->inp_->nelec;
            auto input_u = occupation();
            predictor->first_trial(trial, this->chr.rho_save, scale, std::move(input_u));
        }

        const auto u_before= predictor ? occupation():std::vector<double>{};
        // 5) Finish SCF iterations
        {
            // A paired checkpoint writes a private file. Keep replay,
            // setup and periodic unconverged SCF output synchronous.
            const bool overlap_candidate = action == Action::Full && this->drho < this->scf_thr
                && schedule.may_overlap_backup(this->maxniter);
            const bool interior = (plan.contracting() || plan.host_trials()) && input.out_freq_td > 0
                && !readers.periodic;
            bool paired = false;
#ifdef __MPI
            paired = readers.paired() && this->scf_ene_thr <= 0.0
                && module_rt::zone_policy::density_checkpoint(input) && !options.rhog;
#endif
            module_charge::ChargeWriteScope::Permit permit(overlap_candidate && (interior || paired), paired);
            auto* trial_update = schedule.update_for(action, plan, direct_step, field_guess);
            this->finish_rt_trial(ucell, totstep, readers, iter, conv_esolver, work.io, trial_update);
        }
        route.mark(10);
#ifdef __MPI
        if (window && conv_esolver)
        {
            auto veto = field.vetoes(end_drift);
            const int count = static_cast<int>(veto.size());
            Parallel_Reduce::reduce_all(veto.data(), count);
            field.accept(totstep, veto);
        }
#endif

        if(predictor && conv_esolver)
        {
            work.mix_trial.assess(totstep,this->chr.rho,this->chr.nrxx,ucell.omega / this->pw_rho->nxyz / this->inp_->nelec,this->pv.comm());
            const auto u=occupation();
            double total=0.;
            for(std::size_t i=0;i<u.size();++i) total+=std::pow(u[i]-u_before.at(i),2);
            std::cout << "TD_FULL q="<<totstep<<" iter="<<iter<<" final_U_l2="<< std::sqrt(total)<<std::endl;
        }

        // 6) Check convergence
        if (conv_esolver || this->oscillate_esolver)
        {
            this->niter = iter;
            if (this->oscillate_esolver)
            {
                std::cout << " !! Density oscillation is found, STOP HERE !!" << std::endl;
            }
            break;
        }

#ifdef __MPI
        const double microclock=ac::now();
        // A rejected full moving trial may still have a stiff component
        // even when the previous sampled contraction factor looks small.
        const bool need_response = !moving || this->drho >= this->scf_thr;
        if (micro_enabled && need_response && this->zone_ && this->zone_->feedback()
            && iter <= 2 && iter < this->maxniter)
        {
            const bool interior = moving && !readers.final_substep;
            sample_response(ucell, work, iter, interval, interior);
        }
        route.trial += ac::now() - microclock;
#endif
    } // end SCF iterations
    // Include the ordinary mixer and the seed replay. A small SCF residual
    // alone gives no bound on the error of an individual force component.
    const char* mixer = plan.host_trials() ? "host_trials" : plan.direct() ? "direct" : "host";
    scf_log << "RT_SCF_SUMMARY q=" << this->totstep << " initial=" << work.ground_state
            << " nspin=" << input.nspin << " thr=" << this->scf_thr << " mixer=" << mixer
            << " iterations=" << this->niter << " proposals=" << proposal_count
            << " last_proposal=" << last_proposal << " converged=" << conv_esolver
            << " drho=" << this->drho << '\n';
    if (plan.direct())
    {
        if (plan.fit() && (!conv_esolver || (direct_step.fallback() && (!plan.recycle() || plan.drift()))))
        {
            *work.secants = module_rt::DensitySecants{};
        }
        const char* strategy = plan.name(input.nspin);
        if (schedule.adaptive || schedule.full_at < 5)
        {
            scf_log << "RT_CHECK q=" << this->totstep << " adaptive=" << schedule.adaptive << " cost=" << schedule.price
                    << " first_full=" << schedule.full_at << " history=" << (prior_checks && prior_checks->step + 1 == work.checks.step)
                    << " full_s=" << work.checks.full_seconds << " t2=" << work.checks.trial_seconds[1]
                    << " t3=" << work.checks.trial_seconds[2] << " t4=" << work.checks.trial_seconds[3] << '\n';
        }
        scf_log << "RT_SCF q=" << this->totstep << " mode=" << strategy
                << " updates=" << direct_step.updates()
                << " fallback=" << direct_step.fallback() << " iterations=" << this->niter << std::endl;
    }
    if (!initial_file_density_.empty())
    {
        scf_log << "RT_SEED_DENSITY q=" << this->totstep << " iterations=" << this->niter << '\n';
        std::vector<double>().swap(initial_file_density_);
    }
    this->resident_k_.reset();
#ifdef __MPI
    this->zone_.reset();
#endif

    //----------------------------------------------------------------
    // 7) Exit the trial loop before delivering an accepted state.
    //----------------------------------------------------------------
    // Host after_scf also writes files and advances the charge history.
    // Leave the iteration diagnostics intact, but never publish a failed TD step.
    if (!conv_esolver)
    {
        scf_log.flush();
        if (input.td_kpoint_symmetry || input.td_fixed_sewing_frame || input.shg_imag_time
            || input.scf_algorithm == "hg_rt")
        {
            throw std::runtime_error("Restricted RT SCF did not converge; refusing to advance an unaccepted endpoint");
        }
        return false;
    }
#ifdef __MPI
    if (readers.save_density())
    {
        const bool prepare = readers.paired() && options.archive;
        auto* publication = prepare ? ModuleIO::wfc_tar::FrameOutput::current() : nullptr;
        module_rt::save_scalar_input(endpoint_directory, endpoint, *this->pw_rhod, this->Pgrid,
                                     this->chr.rho_save, this->CE, publication);
    }
#endif
    return true;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::deliver_rt_endpoint(
    UnitCell& ucell, const module_rt::EndpointReaders& readers, TrialWorkspace& work,
    module_rt::DensityPredictor* predictor)
{
    auto& route = *handoff_;
    auto& scf_log = work.io.log;
    const auto& plan = work.plan;
    const auto& schedule = work.schedule;
    const std::string& endpoint_directory = work.io.output;
    route.mark(11);
    auto* frame = ModuleIO::wfc_tar::FrameOutput::current();
#ifdef __MPI
    // Only a newly accepted paired checkpoint can live until the force.
    // Keep setup, restart replay and interior electronic steps synchronous.
    if (frame)
    {
        frame->allow(readers.paired());
        if (work.restored)
        {
            const auto marker_path = endpoint_directory + "Restart_md.txt";
            int existing = std::ifstream(marker_path).good();
            Parallel_Reduce::reduce_max(existing);
            if (existing) { frame->protect_generation(this->totstep); }
        }
    }
#endif
    this->after_scf(ucell, totstep, true);
    if (readers.final_substep) { route.clear_columns(); }
    if (frame) { frame->allow(false); }
#ifdef __MPI
    if (frame && !frame->pending() && frame->awaiting_density())
    {
        // The packed writer may have selected synchronous output. Finish
        // its companion before the field clock can identify this generation.
        int failed = !frame->finish_density();
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Cannot save the RT input density history"); }
    }
    if (readers.save_density() && (!frame || !frame->pending()) && !module_charge::ChargeWriteScope::before_backup())
    {
        throw std::runtime_error("Cannot save the RT density backup");
    }
#endif
    if (predictor)
    {
        std::vector<double> accepted_u;
        if (ModuleRT::uses_onsite_u_endpoint(*this->inp_))
        {
            accepted_u = module_rt::capture_native_endpoint_dftu(
                ucell, this->kv, this->kv, *this->td_field_manager_, *this->dftu_,
                this->inp_->onsite_radius, this->pelec->f_en.etot).occupation;
        }
        predictor->report(totstep, work.predicted, accepted_u);
        if (work.predicted) { ++route.counters.pred_used; }
        if (!readers.final_substep)
        {
            auto* dm = this->dmat.dm->get_dmr_ptr(1);
            const module_rt::DensityPredictor::View state{
                dm->get_wrapper(), dm->get_nnr(), this->chr.rho, this->chr.nrxx};
            predictor->accept(totstep, state);
        }
    }
    if (readers.periodic)
    {
#ifdef __EXX
        if (this->exx_info_.info_global.cal_exx && this->inp_->td_fixed_sewing_frame)
        {
            this->exx_nao.exc->write_native_endpoint(endpoint_directory, ucell, this->kv,
                this->pv, this->exx_density_frame(), this->pelec->f_en.exx);
        }
#endif
        if (GlobalV::MY_RANK == 0)
        {
            if (frame && frame->pending())
            {
                const auto field = td_field_manager_;
                const int step = this->totstep;
                frame->on_clock([field, endpoint_directory, step]() {
                    return field->current_step() == step && field->try_write_restart(endpoint_directory);
                });
            }
            else { td_field_manager_->write_restart(endpoint_directory); }
        }
    }
    route.mark(19);
    if (route.active()) { route.finish(this->pv.comm()); }
    if (execution_->automatic && this->pv.get_coord_row() == 0 && this->pv.get_coord_col() == 0)
    {
        route.report_counters(this->totstep);
    }
    // A Broyden rescue does not invalidate the measured F(x) pairs before
    // the switch. No proposed density or post-switch pair is exported.
    if (schedule.adaptive)
    {
        this->accepted_response_.reset(new module_rt::DensitySecants());
        this->accepted_response_->checks = work.checks;
    }
    if (plan.recycle() && work.secants->rank() > 0)
    {
        this->accepted_response_.reset(new module_rt::DensitySecants());
        auto& source = work.full_history ? *work.full_history : *work.secants;
        if (work.full_history)
        {
            scf_log << "RT_SCF_FULL_HISTORY q=" << this->totstep << " rank=" << source.rank() << '\n';
        }
        source.publish(*this->accepted_response_, this->accepted_source_version_, std::move(work.response_layout));
    }
}


template <typename TR, typename Device>
ModuleRT::ResponseSolverStateView<TR> ESolver_KS_LCAO_TDDFT<TR, Device>::response_state_view(UnitCell& ucell)
{
    ModuleRT::ResponseSolverStateView<TR> view;
    view.cell = &ucell;
    view.input = this->inp_;
    view.kpoints = &this->kv;
    view.layout = &this->pv;
    view.rho_basis = this->pw_rho;
    view.charge = &this->chr;
    view.electronic = this->pelec;
    view.field = this->td_field_manager_.get();
    view.coefficients = this->psi;
    view.previous_coefficients = this->psi_laststep;
    view.previous_h = &this->Hk_laststep;
    view.previous_s = &this->Sk_laststep;
    view.density = this->dmat.dm;
    auto* hamiltonian = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    if (hamiltonian)
    {
        view.hamiltonian_r = hamiltonian->getHR();
        view.overlap_r = hamiltonian->getSR();
    }
    view.history = &this->real_space_hs_history_;
    return view;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_response_memory_worker(BaseCell& basecell, const std::vector<int>& berry_sample_steps)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (this->response_phase_ != ResponseWorkerPhase::Unprepared || this->totstep != -1)
    {
        throw std::logic_error("Response worker can only be prepared once after initialization");
    }
    ModuleRT::require_response_memory_input(*this->inp_, ucell,
        this->exx_info_.info_global.cal_exx, this->rt_identity_full_bz_, this->use_tensor);
    try
    {
        this->response_berry_sample_steps_ = berry_sample_steps;
        this->prepare_rt_runner(ucell, 0, true);
        // Warm only this worker's native operator storage; no eigensolver or SCF.
        for (int k = 0; k < this->kv.get_nks(); ++k)
        {
            this->p_hamilt->updateHk(k);
        }
        this->response_branch_layout_.reset(new ModuleRT::ResponseBranchLayout());
        auto& layout = *this->response_branch_layout_;
        layout.reduced = this->inp_->td_kpoint_symmetry;
        layout.identity_map = this->rt_identity_full_bz_;
        layout.full_kpoints = this->rt_full_grid_->get_nks();
        layout.representative_kpoints = this->kv.get_nks();
        layout.permitted_operations = this->rt_unitary_map_.permitted_operations;
        layout.full_to_representative = this->rt_unitary_map_.representative_indices;
        layout.member_operations = this->rt_unitary_map_.member_operations;
        layout.restoration_indices = this->rt_unitary_map_.restoration_indices;
        layout.star_sizes = this->rt_unitary_map_.star_sizes;
        if (this->rt_identity_full_bz_) { ModuleRT::set_response_identity_full_indices(layout); }
        this->response_sequence_step_ = 0;
        this->response_phase_ = ResponseWorkerPhase::Prepared;
    }
    catch (...)
    {
        this->response_phase_ = ResponseWorkerPhase::Failed;
        throw;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_response_native_restart(
    BaseCell& basecell, const std::vector<int>& berry_sample_steps, const int expected_electronic_step)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (!ModuleRT::native_fixed_frame_restart(*this->inp_) || expected_electronic_step < 0
        || expected_electronic_step == std::numeric_limits<int>::max()
        || this->response_phase_ != ResponseWorkerPhase::Unprepared
        || this->totstep != expected_electronic_step - 1 || !this->td_field_manager_ || !this->td_p
        || this->td_field_manager_->current_step() != expected_electronic_step
        || TD_info::estep_shift != expected_electronic_step || this->psi_laststep
        || this->real_space_hs_history_.ready() || this->CE.get_istep() != 0)
    {
        throw std::logic_error("Native response restart requires a fresh initialized worker at the requested saved endpoint");
    }
    ModuleRT::require_response_memory_input(*this->inp_, ucell,
        this->exx_info_.info_global.cal_exx, this->rt_identity_full_bz_, this->use_tensor);
    try
    {
        this->response_berry_sample_steps_ = berry_sample_steps;
        // The original reader restored integrated endpoints before potential
        // registration. Publish the saved coefficient frame before preparing
        // finite-A density/sewing owners, not the saved propagation midpoint.
        elecstate::H_TDDFT_pw::set_field_state(*this->td_field_manager_);
        this->td_p->set_A_prop(expected_electronic_step, this->td_field_manager_->A_state_ha());
        this->prepare_rt_runner(ucell, 0, true);
        this->response_branch_layout_.reset(new ModuleRT::ResponseBranchLayout());
        auto& layout = *this->response_branch_layout_;
        layout.reduced = this->inp_->td_kpoint_symmetry;
        layout.identity_map = this->rt_identity_full_bz_;
        layout.full_kpoints = this->rt_full_grid_->get_nks();
        layout.representative_kpoints = this->kv.get_nks();
        layout.permitted_operations = this->rt_unitary_map_.permitted_operations;
        layout.full_to_representative = this->rt_unitary_map_.representative_indices;
        layout.member_operations = this->rt_unitary_map_.member_operations;
        layout.restoration_indices = this->rt_unitary_map_.restoration_indices;
        layout.star_sizes = this->rt_unitary_map_.star_sizes;
        ModuleRT::set_response_native_representatives(layout, *this->rt_full_grid_, this->kv);
        // sequence=0 deliberately keeps native CE cold and reconstructs q at
        // fixed saved Psi. init_wfc=file forbids propagation until q+1, so this
        // executes no initial eigensolve and does not reset the physical clock.
        this->response_phase_ = ResponseWorkerPhase::Prepared;
        const ElectronicStep replay{expected_electronic_step, 0, 0, 1, false, false};
        if (!this->advance_rt_electronic_step(ucell, replay, {}, nullptr, nullptr)
            || this->totstep != expected_electronic_step || !this->rt_accepted_state_
            || this->rt_accepted_state_->identity().electronic_step != expected_electronic_step
            || this->real_space_hs_history_.electronic_step() != expected_electronic_step)
        {
            throw std::runtime_error("Native response joining endpoint failed to reach acceptance");
        }
        this->response_sequence_step_ = expected_electronic_step + 1;
        const ModuleRT::ResponseMemoryIdentity native_identity;
        const auto restored_layout = ModuleRT::response_solver_identity(this->response_state_view(ucell), native_identity);
        // The native WFC source is this same representative branch, not a
        // reusable full-BZ mother snapshot. Parent lineage is recorded by the
        // worker receipt; these IDs describe the actual local native layout.
        layout.source_layout_id = restored_layout.layout_fingerprint;
        layout.target_layout_id = restored_layout.layout_fingerprint;
        layout.common_layout_verified = false;
        this->restart_done = true;
        this->response_phase_ = ResponseWorkerPhase::Accepted;
    }
    catch (...)
    {
        this->response_phase_ = ResponseWorkerPhase::Failed;
        throw;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::write_response_native_restart(
    BaseCell& basecell, const std::string& directory, const bool is_world_root)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    if (this->response_phase_ != ResponseWorkerPhase::Accepted || !this->rt_accepted_state_
        || this->rt_accepted_state_->identity().electronic_step != this->totstep
        || this->rt_accepted_state_->identity().source_version != this->accepted_source_version_
        || this->td_field_manager_->current_step() != this->totstep || directory.empty())
    {
        throw std::logic_error("Native response restart output requires an accepted matching endpoint and explicit directory");
    }
    const std::string root = directory.back() == '/' ? directory : directory + "/";
    const std::string wfc_directory = root + "WFC/";
    ModuleIO::write_wfc_nao_to_dir(wfc_directory, 2, false, *this->psi,
        this->pelec->ekb, this->pelec->wg, this->kv.kvec_c, this->kv.ik2iktot,
        this->kv.get_nkstot(), this->pv, this->inp_->nspin, this->totstep);
    if (is_world_root) { this->td_field_manager_->write_restart(root); }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::advance_response_memory(BaseCell& basecell, const int step_count)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (step_count <= 0 || (this->response_phase_ != ResponseWorkerPhase::Prepared
        && this->response_phase_ != ResponseWorkerPhase::Accepted))
    {
        throw std::logic_error("Response advance requires a prepared or accepted worker and positive steps");
    }
    if (step_count > std::numeric_limits<int>::max() - this->response_sequence_step_)
    {
        throw std::overflow_error("Response electronic-step count overflow");
    }
    const int end = this->response_sequence_step_ + step_count;
    try
    {
        for (; this->response_sequence_step_ < end; ++this->response_sequence_step_)
        {
            this->RA.for_2d(ucell, this->gd, this->pv, false, 1, this->orb_.cutoffs());
            const ElectronicStep request{this->totstep + 1, 0, this->response_sequence_step_, end, false, false};
            const bool accepted = this->advance_rt_electronic_step(ucell, request, {}, nullptr, nullptr);
            if (!accepted)
            {
                throw std::runtime_error("Response electronic step did not reach SCF acceptance");
            }
        }
        this->response_phase_ = ResponseWorkerPhase::Accepted;
    }
    catch (...)
    {
        this->response_phase_ = ResponseWorkerPhase::Failed;
        throw;
    }
}

template <typename TR, typename Device>
ModuleRT::ResponseMemoryIdentity ESolver_KS_LCAO_TDDFT<TR, Device>::response_memory_identity(
    BaseCell& basecell, const ModuleRT::ResponseMemoryIdentity& supplied)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    auto view = this->response_state_view(ucell);
    const auto identity = ModuleRT::response_solver_identity(view, supplied);
    if (this->response_branch_layout_)
    {
        this->response_branch_layout_->target_layout_id = identity.layout_fingerprint;
    }
    return identity;
}

template <typename TR, typename Device>
const ModuleRT::ResponseBranchLayout& ESolver_KS_LCAO_TDDFT<TR, Device>::response_branch_layout() const
{
    if (!this->response_branch_layout_)
    {
        throw std::logic_error("Response layout evidence requires a prepared native worker");
    }
    return *this->response_branch_layout_;
}

template <typename TR, typename Device>
ModuleRT::ResponseMemoryImage ESolver_KS_LCAO_TDDFT<TR, Device>::capture_response_ground_state(
    BaseCell& basecell, const ModuleRT::ResponseMemoryIdentity& identity)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (this->response_phase_ != ResponseWorkerPhase::Accepted || this->totstep != 0
        || !this->rt_accepted_state_ || this->inp_->td_kpoint_symmetry)
    {
        throw std::logic_error("Response capture requires the accepted initial SCF boundary");
    }
    ModuleRT::ResponseGroundStateMetadata metadata;
    metadata.source_version = this->accepted_source_version_;
    metadata.scf_iteration = this->rt_accepted_state_->identity().scf_iteration;
    auto view = this->response_state_view(ucell);
    auto image = ModuleRT::capture_response_solver_state(view, identity, metadata);
    if (this->response_branch_layout_)
    {
        this->response_branch_layout_->source_layout_id = image.identity().layout_fingerprint;
        this->response_branch_layout_->target_layout_id = image.identity().layout_fingerprint;
        this->response_branch_layout_->common_layout_verified = true;
    }
    return image;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::import_response_ground_state(
    BaseCell& basecell, const ModuleRT::ResponseMemoryImage& image,
    const ModuleRT::ResponseMemoryIdentity& identity)
{
    const double symmetry_tolerance = 1e-8;
    this->import_response_ground_state(basecell, image, identity, symmetry_tolerance);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::import_response_ground_state(
    BaseCell& basecell, const ModuleRT::ResponseMemoryImage& image,
    const ModuleRT::ResponseMemoryIdentity& identity, const double symmetry_tolerance)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    int local_failure = 0;
    int accepted_iteration = 0;
    std::string local_error;
    try
    {
        if (this->response_phase_ != ResponseWorkerPhase::Prepared || this->totstep != -1
            || this->psi_laststep || this->real_space_hs_history_.ready() || !this->response_branch_layout_
            || this->CE.get_istep() != 0)
        {
            throw std::logic_error("Response import must precede any electronic solve in this worker");
        }
        if (!std::isfinite(symmetry_tolerance) || symmetry_tolerance <= 0.0 || symmetry_tolerance > 1e-8)
        {
            throw std::invalid_argument("Unsupported response symmetry compatibility tolerance");
        }
        std::unique_ptr<ModuleRT::ResponseMemoryImage> derived;
        const ModuleRT::ResponseMemoryImage* target = &image;
        const auto initial_view = this->response_state_view(ucell);
        if (this->inp_->td_kpoint_symmetry)
        {
            auto branch_image = ModuleRT::derive_response_solver_branch(
                initial_view, *this->rt_full_grid_, image, identity, *this->response_branch_layout_);
            derived.reset(new ModuleRT::ResponseMemoryImage(std::move(branch_image)));
            target = derived.get();
        }
        else
        {
            const auto actual_identity = ModuleRT::response_solver_identity(initial_view, identity);
            image.validate_identity(actual_identity);
            this->response_branch_layout_->source_layout_id = actual_identity.layout_fingerprint;
            this->response_branch_layout_->target_layout_id = actual_identity.layout_fingerprint;
            this->response_branch_layout_->common_layout_verified = true;
        }
        this->td_field_manager_->prepare_arrival(0);
        elecstate::H_TDDFT_pw::set_field_state(*this->td_field_manager_);
        this->td_p->set_A_prop(0, this->td_field_manager_->A_state_ha());
        this->psi_laststep = new psi::Psi<std::complex<double>>(this->kv.get_nks(),
            this->psi->get_nbands(), this->psi->get_nbasis(), this->kv.ngk, true);
        const int local_hs = this->pv.get_row_size() * this->pv.get_col_size();
        const ct::TensorShape history_shape({this->kv.get_nks(), local_hs});
        this->Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, history_shape);
        this->Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, history_shape);
        auto view = this->response_state_view(ucell);
        const auto metadata = ModuleRT::restore_response_solver_state(view, *target, identity);
        accepted_iteration = metadata.scf_iteration;
        this->p_hamilt->refresh(false);
        this->accepted_source_version_ = metadata.source_version;
        this->current_density_frame_.electronic_step = 0;
        this->current_density_frame_.source_A_ha = this->td_field_manager_->A_state_ha();
        if (this->inp_->td_orthonormalize)
        {
            this->fixed_occupied_set_.capture(this->kv.get_nks(), this->inp_->nbands, this->pelec->wg.c);
        }
        this->totstep = 0;
    }
    catch (const std::exception& exception)
    {
        local_failure = 1;
        local_error = exception.what();
    }
    catch (...)
    {
        local_failure = 1;
        local_error = "Unknown local response import failure";
    }
    try
    {
        ModuleRT::require_response_import_stage(local_failure, local_error);
        // Normal t=0 finalization seeds CE from the accepted SCF density.
        // Import skips that finalization, so reconstruct the same history once
        // after every rank has restored rho; do not advance the CE clock here.
        const module_charge::AtomicRhoCfg atomic_rho_cfg_response{
            this->inp_->nelec, this->inp_->test_charge, false, false, GlobalV::ofs_warning};
        this->CE.update_delta_rho(ucell, &this->chr, *this->pw_rhod, &this->sf, atomic_rho_cfg_response);
        this->capture_accepted_state(ucell, 0, accepted_iteration, false, false);
        if (this->inp_->td_kpoint_symmetry)
        {
            const auto view = this->response_state_view(ucell);
            ModuleRT::validate_response_branch_density(view, image, *this->rt_accepted_state_,
                symmetry_tolerance, *this->response_branch_layout_);
            ModuleRT::validate_response_branch_operators(view, *this->rt_full_grid_, *this->rt_endpoint_hamilt_,
                symmetry_tolerance, *this->response_branch_layout_);
        }
        // Publish the same t=0 observables once, without repeating base SCF
        // finalization or constructing another electronic ground state.
        if (handoff_)
        {
            handoff_->artifacts.publish(0, this->accepted_source_version_,
                                        this->psi != nullptr, this->dmat.dm != nullptr, false);
        }
        this->observe_rt_accepted_state(ucell, 0, true);
        this->response_sequence_step_ = 1;
        this->response_phase_ = ResponseWorkerPhase::Accepted;
    }
    catch (...)
    {
        this->response_phase_ = ResponseWorkerPhase::Failed;
        throw;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::response_cal_force(BaseCell& basecell, ModuleBase::matrix& force)
{
    ModuleBase::matrix native_corrected_force;
    this->response_cal_force(basecell, force, native_corrected_force);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::response_cal_force(
    BaseCell& basecell, ModuleBase::matrix& raw_force, ModuleBase::matrix& native_corrected_force)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (this->response_phase_ != ResponseWorkerPhase::Accepted || &raw_force == &native_corrected_force)
    {
        throw std::logic_error("Response force requires an accepted endpoint and independent output matrices");
    }
    try
    {
        this->RA.for_2d(ucell, this->gd, this->pv, false, 1, this->orb_.cutoffs());
        this->cal_force_accepted(ucell, native_corrected_force, &raw_force);
        if (raw_force.nr != ucell.nat || raw_force.nc != 3)
        {
            throw std::logic_error("Native force observer did not supply the raw response force");
        }
        this->RA.for_2d(ucell, this->gd, this->pv, false, 1, this->orb_.cutoffs());
    }
    catch (...)
    {
        this->response_phase_ = ResponseWorkerPhase::Failed;
        throw;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::finish_response_memory_worker()
{
    delete this->velocity_mat;
    this->velocity_mat = nullptr;
    this->response_phase_ = ResponseWorkerPhase::Finished;
}

template <typename TR, typename Device>
ModuleBase::Vector3<double> ESolver_KS_LCAO_TDDFT<TR, Device>::response_electric_field_ha() const
{
    if (!this->td_field_manager_) { throw std::logic_error("Uninitialized response field manager"); }
    return this->td_field_manager_->efield_ha();
}

template <typename TR, typename Device>
ModuleBase::Vector3<double> ESolver_KS_LCAO_TDDFT<TR, Device>::response_vector_potential_ha() const
{
    if (!this->td_field_manager_) { throw std::logic_error("Uninitialized response field manager"); }
    return this->td_field_manager_->A_state_ha();
}

template <typename TR, typename Device>
struct ESolver_KS_LCAO_TDDFT<TR, Device>::ElectronicInterval
{
    module_rt::zone_sampling::Policy policy{};
    std::unique_ptr<module_rt::DensityPredictor> predictor;
    module_rt::DensitySecants scratch;
};

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::select_rt_interval(
    int istep, int estep_max, bool split, ElectronicInterval& state)
{
#ifdef __MPI
    namespace sampling = module_rt::zone_sampling;
    auto& interval = state.policy;
    auto& history = state.predictor;
    interval = sampling::Policy{};
    if (istep <= 0) { return; }
    const auto& input = *this->inp_;
    const bool mobile_imag = ModuleRT::mobile_imaginary_rt(input);
    const bool spinor_basis = module_rt::spinor_policy::spinor_wavefunction(
        input.nspin, input.lspinorb, input.noncolin);
    const bool noncollinear_mag = module_rt::spinor_policy::noncollinear_magnetization(
        input.nspin, input.noncolin);
    if (!mobile_imag && (!spinor_basis || input.shg_imag_time)) { return; }
    if (mobile_imag && estep_max < 4) { return; }
    const bool exact_exchange = this->exx_info_.info_global.cal_exx;
    const bool ked = XC_Functional::get_ked_flag();
    const bool laplacian = XC_Functional::get_need_laplacian();
    const bool tau_operator = ked || laplacian;
    const bool semilocal_xc = module_rt::zone_policy::semilocal_operator(
        XC_Functional::get_func_type(), exact_exchange, ked, laplacian, input.mixing_tau);
    const bool ordinary_full_bz = execution_->ordinary && !input.shg_imag_time && !input.gamma_only
        && input.symmetry == "-1" && input.kpar == 1 && input.bndpar == 1;
    const bool cpu_double = input.device == "cpu" && input.precision == "double"
        && input.gint_precision == "double";
    const bool shg_cn_ortho = input.esolver_type == "tddft" && input.basis_type == "lcao"
        && input.calculation == "md" && input.td_stype == 2 && input.propagator == 3
        && input.td_orthonormalize && input.td_orthonormalize_every == 1
        && !input.td_orthonormalize_diagnostics && !input.td_sewing_diagnostics;
    const bool fixed_occupations = !input.ocp
        && (input.smearing_method == "fixed"
            || (module_rt::zone_policy::nonnegative_smearing(input.smearing_method)
                && input.td_orthonormalize && this->fixed_occupied_set_.ready()
                && module_rt::ZoneStep::permits_handoff(this->pelec->wg, this->pv)));
    const bool supported_u = !input.dft_plus_u
        || module_rt::zone_policy::static_onsite_u(input.dft_plus_u, input.yukawa_potential,
                                                   input.uramping_eV, input.occ_mat_ctrl, input.mixing_dftu);
    const bool spinor_hg_u_mixing_dmr = input.nspin == 4 && input.dft_plus_u == 1
        && (input.scf_algorithm == "hg_it" || input.scf_algorithm == "hg_rt")
        && input.mixing_restart > 0 && input.mixing_dmr;
    const bool semilocal_zone = semilocal_xc && supported_u && !spinor_hg_u_mixing_dmr
        && !input.deepks_scf && !input.sc_mag_switch
        && !input.imp_sol && !input.rdmft && !input.cal_stress;
    // Ordinary static onsite +U keeps dmr_is_full_bz=false (saved occ_mat on
    // iter 1), so DensityPredictor remains restricted to closed !dft_plus_u.
    const bool semilocal_closed = semilocal_zone && !input.dft_plus_u;
    const bool ordinary_zone_eligible = !mobile_imag && estep_max >= 2
        && module_rt::spinor_policy::zone_propagation(
            spinor_basis, ordinary_full_bz, cpu_double, shg_cn_ortho, fixed_occupations, semilocal_zone);
    // Handoff::Fast drops dense Hk/Sk history but exports accepted Psi and
    // materializes host DMK on due steps, so Berry, Mulliken, DMK, DMR, WFC,
    // and forces remain orthogonal to fast handoff and DensityPredictor.
    const bool compatible = mobile_imag
        ? (input.nspin == 4 && ModuleRT::uses_onsite_u_endpoint(input))
        : (ordinary_zone_eligible && !input.out_hsk[0] && !input.out_hsr[0]
           && module_rt::zone_policy::standard_grid_outputs(input)
           && this->response_phase_ == ResponseWorkerPhase::Unprepared);
    const char* zone = execution_->zone.get();
    const bool automatic = (mobile_imag ? split : (split || !use_td_moving_gauge)) && execution_->automatic;
    // A fit to previously accepted D(R) is invalid after a basis change.
    // Instead the first full CN trial anchors a response at this geometry.
    if (!split)
    {
        if (mobile_imag)
        {
            history = module_rt::DensityPredictor::request(compatible);
        }
        else
        {
            const bool closed_scf_state = ordinary_full_bz && cpu_double && shg_cn_ortho
                && fixed_occupations && semilocal_closed
                && this->response_phase_ == ResponseWorkerPhase::Unprepared;
            const bool predict_compatible = module_rt::spinor_policy::density_predictor(
                noncollinear_mag, estep_max, split, closed_scf_state,
                input.scf_os_stop, input.out_chg[0], input.out_pot[0]);
            history = module_rt::DensityPredictor::request_auto(predict_compatible, automatic);
        }
    }
    const char* prediction = execution_->predict.get();
    const auto motion = module_rt::zone_policy::motion(split, automatic, prediction);
    const bool local = motion != module_rt::zone_policy::Motion::Disabled;
    const char* setting = execution_->interval.get();
    const auto reuse = module_rt::zone_policy::interval_request(setting, automatic);
    const bool panel_grid = execution_->grid_mode.is("xsmm") || execution_->grid_mode.is("panel")
        || (!execution_->grid && automatic);
    const bool spinor_layout = mobile_imag ? ModuleRT::imaginary_rt_layout(input) : ordinary_zone_eligible;
    sampling::Support facts;
    facts.zone = compatible && (automatic || (zone && std::string(zone) == "feedback"))
                 && input.td_stype == 2 && input.device == "cpu"
                 && spinor_layout && !exact_exchange
                 && !use_tensor && !use_lapack && (!use_td_moving_gauge || local)
                 && this->kv.get_nks() == this->kv.get_nkstot()
                 && std::is_same<TR, std::complex<double>>::value;
    if (facts.zone)
    {
        const auto option_active = [](const module_rt::RunOption& opt) {
            return opt.get() && !opt.is("") && !opt.is("off");
        };
        const bool conflict = input.td_print_eij >= 0.0
            || option_active(execution_->k_owner) || option_active(execution_->fold);
        const bool structural = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(input.ks_solver)
            && this->td_p && TD_info::td_vel_op == this->td_p
            && this->pelec->wg.nr == this->kv.get_nks()
            && !exact_exchange && !tau_operator && !conflict
            && !input.deepks_out_labels && !input.mixing_tau && !input.td_orthonormalize_diagnostics
            && module_rt::ZoneStep::permits_handoff(this->pelec->wg, this->pv);
        if (automatic)
        {
            facts.zone = structural
                && module_rt::ZoneStep::automatic_readout(input, this->pelec->wg, this->pv, this->kv.isk,
                                                          module_rt::ZoneStep::Readout::Electronic, *execution_,
                                                          exact_exchange, tau_operator, semilocal_xc);
        }
        else
        {
            facts.zone = structural;
        }
    }
    // A disabled observable has no BLACS or position-bank dependency.
    if (TD_info::out_current == 0) { facts.current = sampling::Current::None; }
    else if (TD_info::out_current == 2 && this->pv.get_local_size() > 0
             && (execution_->current.is("zone") || (automatic && !execution_->current.get())))
    {
        facts.current = sampling::Current::Zone;
    }
    facts.interval = reuse != module_rt::zone_policy::Reuse::None && reuse != module_rt::zone_policy::Reuse::Invalid;
    facts.paired_grid = facts.zone && panel_grid
                        && ModuleGint::Gint::prepare_pauli_grid(automatic);
    // Direct scattering requires the two spin rows and columns of an
    // orbital to reside on the same owner, including the last block.
    if (facts.paired_grid && this->pv.get_block_size() % 2 != 0)
    {
        facts.paired_rows = false;
    }
    facts.joint = mobile_imag
                  && ((history && prediction && std::string(prediction) == "joint")
                      || motion == module_rt::zone_policy::Motion::Predict);
    const int nk = this->kv.get_nks();
    sampling::Sample sample;
    if (facts.zone && facts.joint && facts.interval && facts.paired_grid && this->pelec->wg.nr == nk
        && this->pelec->wg.nc > 0 && this->kv.kvec_d.size() >= static_cast<std::size_t>(nk))
    {
        std::vector<sampling::WeightedPoint> points;
        points.reserve(nk);
        for (int k = 0; k < nk; ++k)
        {
            const auto& point = this->kv.kvec_d[k];
            points.push_back({{point.x, point.y, point.z, this->pelec->wg(k, 0)}});
        }
        sample = sampling::select_points(points);
        facts.compatible_mesh = !sample.indices.empty();
    }
    const char* request = execution_->handoff.get();
    if (automatic && !request) { request = "fast"; }
    sampling::Votes votes;
    votes.add(facts, request);
    Parallel_Reduce::reduce_all(votes.count, sampling::Votes::Count);
    interval = votes.decision();
    if (interval.micro) { interval.sample = std::move(sample); }
    if (request || facts.zone || history)
    {
        const char* requested = request ? request : "off";
        std::cout << "RT_INTERVAL_POLICY first=" << this->totstep + 1
                  << " polynomial=" << (history && (facts.joint || !mobile_imag)) << " micro=" << interval.micro
                  << " handoff=" << static_cast<int>(interval.handoff)
                  << " requested=" << requested << " reason=" << interval.reason
                  << " current=" << interval.read_current << std::endl;
    }
#endif
}

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::defer_rt_endpoint() const
{
    // Only the ordinary MD runner knows that no force or response client can
    // observe an intermediate endpoint before the next electronic step.
    const auto& input = *this->inp_;
    int defer = 0;
    namespace policy = module_rt::zone_policy;
    const bool response_worker = this->response_phase_ != ResponseWorkerPhase::Unprepared;
    if (policy::scalar_endpoint(input, this->exx_info_.info_global.cal_exx, response_worker)
        && policy::fixed_current_endpoint(input, TD_info::out_current, TD_info::out_current_k)
        && !policy::needs_matrix_output(input))
    {
        const char* request = execution_->endpoint.get();
        const bool automatic = ModuleBase::SpatialKernelScope::fixed();
        defer = policy::selected(request, "defer", automatic);
        Parallel_Reduce::reduce_min(defer);
    }
    return defer != 0;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::runner(BaseCell& basecell, const int istep)
{
    ZoneBlasScope threads(execution_->automatic);
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO_TDDFT", "runner");
    ModuleBase::timer::start(this->classname, "runner");

    const bool split = use_td_moving_gauge && istep > 0 && this->inp_->estep_per_md > 1;
    if (!split) { this->prepare_rt_runner(ucell, istep, true); }
    if (use_td_moving_gauge && istep == 0 && this->inp_->mdp.md_restart
        && TD_info::estep_shift % this->inp_->estep_per_md != 0)
    {
        throw std::invalid_argument("Moving basis replay requires a complete ionic endpoint");
    }
    int estep_max = (istep == 0 && !this->inp_->mdp.md_restart) ? 1 : this->inp_->estep_per_md;
    // mohan change md_nstep from 0 to 1, 2026-01-04
    if (ModuleRT::mobile_imaginary_rt(*this->inp_))
    {
        // Replay just the saved endpoint (including its force), never a
        // second interval at the checkpoint geometry.
        estep_max = istep == 0 ? 1 : this->inp_->estep_per_md;
    }
    else if (this->inp_->mdp.md_nstep == 1 && !use_td_moving_gauge)
    {
        estep_max = this->inp_->estep_per_md + 1;
    }

    // Reset laststep matrix and wfc, if any atom cross the boundary
    // Apply a phase correction to H, S, and psi to keep consistency when atoms cross periodic boundaries
    const size_t len_hs_ik = use_tensor && use_lapack ? PARAM.globalv.nlocal * PARAM.globalv.nlocal : this->pv.nloc;
    if (this->inp_->td_stype != 2)
    {
        module_rt::reset_matrix_boundary(ucell, this->kv, &(this->pv), this->Hk_laststep,
                                         this->Sk_laststep, this->psi_laststep, len_hs_ik, use_tensor && use_lapack);
    }

    ElectronicInterval state;
    if (!split) { select_rt_interval(istep, estep_max, split, state); }
    const auto& input = *this->inp_;
    const bool defer = defer_rt_endpoint();
    const int drift_count = split ? estep_max : 1;
    module_rt::IonicSubsteps drift(ucell, drift_count);
    for (int estep = 0; estep < estep_max; estep++)
    {
        if (split)
        {
            drift.arrive(estep + 1);
            const bool force_frame = estep + 1 == estep_max || (!restart_done && input.mdp.md_restart);
            this->prepare_rt_runner(ucell, istep, force_frame);
            select_rt_interval(istep, estep_max, split, state);
            if (estep > 0 && this->totstep + 1 <= input.td_tend + 1) { TD_info::evolve_once = true; }

        }
        const bool joining = !restart_done && input.mdp.md_restart;
        const bool intermediate = defer && !joining && estep + 1 < estep_max;
        // A periodic image change reads the left DMK before the new
        // geometry is prepared. The force frame also reconstructs its DMR.
        const bool replace = split && !joining && estep + 2 < estep_max && this->maxniter > 0
            && execution_->replace_dmr && !execution_->dmk.get() && !execution_->columns.get()
            && !drift.crosses(estep + 2);
        const ElectronicStep request{this->totstep + 1, istep, estep, estep_max, intermediate, replace};
        const bool accepted = this->advance_rt_electronic_step(ucell, request, state.policy, state.predictor.get(), &state.scratch);
        if (!accepted)
        {
            throw std::runtime_error("Unconverged TD electronic step " + std::to_string(this->totstep));
        }
        if (!restart_done && this->inp_->mdp.md_restart)
        {
            restart_done = true;
            estep += TD_info::estep_shift % this->inp_->estep_per_md;
            if (estep == 0)
            {
                break;
            }
            // mohan add 2026-01-04, change md_nstep!=0 to md_nstep!=1
            if (this->inp_->mdp.md_nstep != 1)
            {
                estep -= 1;
            }
        }
    }

    if (this->inp_->td_stype != 1 && TD_info::out_current == 1)
    {
        delete velocity_mat;
        velocity_mat = nullptr;
    }

    ModuleBase::timer::end(this->classname, "runner");
    return;
}

// Output electronic step information
template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::print_step()
{
    std::cout << " -------------------------------------------" << std::endl;
    std::cout << " STEP OF ELECTRON EVOLVE : " << unsigned(totstep) + 1 << std::endl;
    std::cout << " -------------------------------------------" << std::endl;
}

#ifdef __MPI
template <>
void ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>::propose_zone(
    const UnitCell& cell, int step, int iteration, const module_rt::FixedSewingStep* frame)
{
    const int nk = this->kv.get_nks();
    if (this->zone_->feedback())
    {
        // Trigger each spin's real-space assembly before taking the two wrappers.
        this->p_hamilt->updateHk(0);
        if (nk > 1)
        {
            this->p_hamilt->updateHk(nk - 1);
        }
    }
    auto* ham = static_cast<hamilt::HamiltLCAO<std::complex<double>, double>*>(this->p_hamilt);
    const auto h = ham->getHR_vector();
    module_rt::ZonePhases fields{cell.a1, cell.a2, cell.a3, cell.lat0,
                                 td_field_manager_->A_prop_ha(), td_field_manager_->A_state_ha(), {}};
    if (frame && iteration == 1)
    {
        fields.frame = std::make_shared<const module_rt::FixedSewingStep>(*frame);
    }
    const auto* motion = this->use_td_moving_gauge ? this->td_mg_ : nullptr;
    const auto* left_field = this->inp_->init_vecpot_file ? nullptr : &td_field_manager_->A_left_ha();
    const module_rt::ZoneSetup setup{this->pv, this->kv.kvec_d, this->pelec->wg, fields,
        this->inp_->td_dt, &cell, motion, left_field, this->accepted_source_version_};
    const module_rt::CollinearBanks banks{h, *ham->getSR(), this->real_space_hs_history_,
                                           this->accepted_source_version_};
    this->zone_->propose_collinear(setup, iteration, banks, *this->dmat.dm, *this->psi_laststep,
                                   this->psi[0], this->pelec->ekb);
}
#endif

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr)
{
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
                                 timing_writer, "hamilt2rho", istep, iter);
    const int spin_channels = this->inp_->nspin == 2 ? 2 : 1;
    timing.set_workload(this->kv.kstars.size(), this->rt_unitary_map_.full_points.size(), spin_channels,
                        this->rt_unitary_map_.permitted_operations.size(), this->rt_identity_full_bz_);
    timing.phase("propagation_setup");
    const bool propagate = this->inp_->init_wfc == "file" ? istep >= TD_info::estep_shift + 1 : istep >= 1;
#ifdef __MPI
    if (propagate)
    {
        module_rt::validate_propagation_basis(this->pv);
    }
#endif
    // Apply the RT occupations before selecting/propagating any RHS, never
    // after propagation when a newly occupied column would still be stale.
    const bool use_rt_weights = propagate || this->inp_->init_wfc == "file";
    if (use_rt_weights && this->inp_->ocp)
    {
        elecstate::fixed_weights(this->inp_->ocp_kb,
                                this->inp_->nbands,
                                this->inp_->nelec,
                                this->pelec->klist,
                                this->pelec->wg,
                                this->pelec->skip_weights);
    }
    if (propagate && this->inp_->td_orthonormalize)
    {
        this->fixed_occupied_set_.validate(this->kv.get_nks(), this->inp_->nbands, this->pelec->wg.c);
    }
    if (propagate && this->inp_->td_orthonormalize_diagnostics && !this->inp_->td_orthonormalize)
    {
        throw std::invalid_argument("td_orthonormalize_diagnostics requires td_orthonormalize");
    }
    const bool apply_orthonormalization = this->inp_->td_orthonormalize
                                          && istep % this->inp_->td_orthonormalize_every == 0;
    std::ostream* diagnostics_output = nullptr;
    if (this->occupied_orth_diagnostics_.is_open())
    {
        diagnostics_output = &this->occupied_orth_diagnostics_;
    }
    const bool common_phase = this->inp_->td_stype == 2 && propagate;
    if (common_phase && iter == 1)
    {
        const auto phase = ModuleRT::SewingTiming::PropagationPhase::HistoryFold;
        ModuleRT::SewingTiming::PropagationScope history_scope(&timing, phase);
        this->resident_k_.reset();
#ifdef __MPI
        const bool scalar = std::is_same<TR, double>::value;
        const bool cpu = std::is_same<Device, base_device::DEVICE_CPU>::value;
        const bool stars = this->kv.kstars.size() == static_cast<std::size_t>(this->kv.get_nks());
        const bool field_ready = this->td_p && TD_info::td_vel_op == this->td_p && this->td_p->get_istep() == istep;
        const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver);
        const bool ked = XC_Functional::get_ked_flag();
        const bool laplacian = XC_Functional::get_need_laplacian();
        const bool tau = ked || laplacian;
        const bool exact_exchange = this->exx_info_.info_global.cal_exx;
        const bool semilocal_xc = module_rt::zone_policy::semilocal_operator(
            XC_Functional::get_func_type(), exact_exchange, ked, laplacian, this->inp_->mixing_tau);
        const module_rt::ZoneStep::Request request{*this->inp_, *execution_, this->pelec->wg, this->pv,
            this->kv.isk, this->kv.get_nks(), this->kv.get_nkstot(), scalar, cpu, apply_orthonormalization,
            use_td_moving_gauge, exact_exchange, tau, semilocal_xc, use_tensor || use_lapack,
            field_ready, this->fixed_occupied_set_.ready(), this->rt_identity_full_bz_, stars, column_major};
        this->zone_ = module_rt::ZoneStep::request(*handoff_, istep, request, last_zone_route_);
        if (!this->zone_ || !this->zone_->feedback())
#endif
        {
            this->prepare_common_phase_history(ucell, istep);
        }
    }
    ct::Tensor& previous_h = common_phase ? this->common_phase_h_history_ : this->Hk_laststep;
    ct::Tensor& previous_s = common_phase ? this->common_phase_s_history_ : this->Sk_laststep;
    std::unique_ptr<module_rt::EndpointMatrixProvider> endpoint_provider;
    if (common_phase)
    {
        auto* hamilt_lcao = static_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver);
        const auto& state_a = td_field_manager_->A_state_ha();
        const auto* h_bank = module_rt::complex_bank(hamilt_lcao->getHR());
        const auto* s_bank = module_rt::complex_bank(hamilt_lcao->getSR());
        if (h_bank && s_bank && column_major && !use_tensor && !use_lapack && !use_td_moving_gauge
            && ModuleRT::mobile_imaginary_rt(*this->inp_) && ModuleRT::imaginary_rt_layout(*this->inp_)
            && !this->exx_info_.info_global.cal_exx && this->kv.get_nks() == this->kv.get_nkstot()
            && this->td_p && TD_info::td_vel_op == this->td_p && this->td_p->get_istep() == istep)
        {
            if (!this->resident_k_)
            {
                this->resident_k_.reset(new module_rt::ResidentK());
            }
            const auto& prop = td_field_manager_->A_prop_ha();
            this->resident_k_->enter(istep, iter, this->accepted_source_version_,
                                     {{prop.x, prop.y, prop.z, state_a.x, state_a.y, state_a.z}});
            endpoint_provider.reset(new module_rt::PairedFold(*h_bank, *s_bank, ucell, this->pv,
                this->kv.kvec_d, state_a, this->td_p->get_phase_hybrid(), &timing, this->resident_k_.get()));
        }
        else
        {
            endpoint_provider.reset(new module_rt::RealSpaceEndpointMatrices<TR>(
                *hamilt_lcao->getHR(), *hamilt_lcao->getSR(), ucell, this->pv,
                this->kv.kvec_d, state_a, column_major, &timing));
        }
        // Feedback folds the physical endpoint on its k owners. Only
        // the native solver (including check mode) consumes the stored copy.
        bool store = use_tensor || use_td_moving_gauge;
#ifdef __MPI
        if (this->zone_ && this->zone_->feedback()) { store = false; }
#endif
        if (store)
        {
            auto* stored = new module_rt::StoredEndpointMatrices(*this->p_hamilt,
                *endpoint_provider, this->kv.get_nks(), &timing);
            endpoint_provider.reset(stored);
        }
    }
    module_rt::FixedSewingStep fixed_step;
    const module_rt::FixedSewingStep* fixed_frame = nullptr;
    if (propagate && this->inp_->td_fixed_sewing_frame)
    {
        if (!common_phase || use_tensor || use_lapack || use_td_moving_gauge)
        { throw std::invalid_argument("Fixed sewing frame requires CPU common-phase fixed-basis propagation"); }
        const auto& old_lattice_field = this->real_space_hs_history_.lattice_field_ry();
        const auto historical_e = (ucell.latvec.Inverse()*old_lattice_field)/(2.0*ucell.lat0);
        fixed_step = module_rt::make_fixed_sewing_step(ucell,this->pv.get_global_row_size(),
            this->inp_->nspin,this->td_field_manager_->A_left_ha(),this->td_field_manager_->A_prop_ha(),
            this->td_field_manager_->A_state_ha(),this->td_field_manager_->efield_ha(),historical_e);
        fixed_frame = &fixed_step;
    }
    if (use_td_moving_gauge && propagate)
    {
        if (!std::isfinite(td_field_manager_->A_prop_ha().norm()) || this->td_mg_ == nullptr)
        {
            throw std::invalid_argument("Moving gauge propagation requires a finite stage vector potential and a connection");
        }
        if (iter == 1)
        {
            const double dt_au = this->inp_->td_dt / ModuleBase::AU_to_FS;
            const double drift_to_velocity = ucell.lat0 / dt_au;
            for (int iat = 0; iat < ucell.nat; ++iat)
            {
                const int it = ucell.iat2it[iat];
                const int ia = ucell.iat2ia[iat];
                const auto& velocity = ucell.atoms[it].vel[ia];
                const auto expected = (ucell.atoms[it].dis[ia] * ucell.latvec) * drift_to_velocity;
                if ((velocity - expected).norm() > 1e-11)
                {
                    throw std::runtime_error("Moving gauge velocity differs from the MD drift velocity");
                }
            }
        }
    }

    if (use_rt_weights)
    {
        if (propagate)
        {
            timing.phase("propagate_psi");
#ifdef __MPI
            if (!this->zone_ || !this->zone_->feedback())
#endif
            {
                module_rt::Evolve_elec<Device>::solve_psi(istep,
                                                          this->inp_->td_dt,
                                                          this->inp_->nbands,
                                                          PARAM.globalv.nlocal,
                                                          this->kv.get_nks(),
                                                          static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                                                          this->pv,
                                                          this->psi,
                                                          this->psi_laststep,
                                                          previous_h,
                                                          previous_s,
                                                          this->pelec->ekb,
                                                          GlobalV::ofs_running,
                                                          this->inp_->propagator,
                                                          use_tensor,
                                                          use_lapack,
                                                          this->td_mg_,
                                                          &ucell,
                                                          this->kv.kvec_d,
                                                          td_field_manager_->A_prop_ha(),
                                                          use_td_moving_gauge,
                                                          this->inp_->td_orthonormalize,
                                                          this->fixed_occupied_set_.bands(),
                                                          this->fixed_occupied_set_.positive_weights(),
                                                          apply_orthonormalization,
                                                          this->inp_->td_orthonormalize_diagnostics,
                                                          iter,
                                                          diagnostics_output,
                                                          endpoint_provider.get(),
                                                          fixed_frame,
                                                          &timing);
            }
#ifdef __MPI
            if (this->zone_)
            {
                this->propose_zone(ucell, istep, iter, fixed_frame);
            }
#endif
        }
        timing.phase("density_pipeline");
        this->weight_dm_rho(ucell, istep, iter);
    }
    else
    {
        // For the first step, do normal SCF calculation to get initial state
        this->pelec->f_en.eband = 0.0;
        this->pelec->f_en.demet = 0.0;
        if (this->psi != nullptr)
        {
            const bool skip_charge = this->inp_->calculation == "nscf"
                || this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame;
            hsolver::HSolverLCAO<std::complex<double>> hsolver_lcao_obj(&this->pv,
                                                                        this->inp_->ks_solver,
                                                                        PARAM.globalv.kpar_lcao,
                                                                        PARAM.globalv.nlocal,
                                                                        this->inp_->nbands,
                                                                        this->inp_->nelec,
                                                                        this->inp_->device == "gpu",
                                                                        GlobalV::NPROC,
                                                                        GlobalV::MY_RANK);
            hamilt::HamiltHSMatrix<std::complex<double>> hs(static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
            timing.phase("initial_eigensolve");
            hsolver_lcao_obj.solve(hs, this->psi[0], this->pelec, *this->dmat.dm, this->chr, this->inp_->nspin, ucell.omega, skip_charge);
            timing.phase("density_pipeline");
            if (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
            {
                this->restore_trial_density(ucell, istep, iter);
                timing.phase("initial_dm2rho");
                LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr,
                                   this->inp_->nelec, ucell.omega, false);
            }
        }
    }

    timing.phase("density_postprocess_and_energy");
    // The stage-evaluated moving-basis ODE returns arriving coefficients.
    // Their density source frame is the endpoint, not the generator stage.
    current_density_frame_.source_A_ha = this->inp_->td_stype == 2
        ? this->td_field_manager_->A_state_ha() : this->td_field_manager_->A_prop_ha();
    current_density_frame_.electronic_step = istep;

    // A fixed-sewing full-BZ reference must follow the same restored-density
    // trajectory as the reduced path.  Traditional crystal averaging is only
    // valid for the legacy ground-state branch; applying it here would make
    // the full reference and the symmetry-restored path start from different
    // charge densities.
    const bool restored_density = module_rt::uses_restored_rt_density(
        this->inp_->td_kpoint_symmetry, this->inp_->td_fixed_sewing_frame);
    if (istep <= 1 && !restored_density)
    {
        module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rho, ucell.symm);
    }
#ifdef __EXX
    if (this->exx_info_.info_ri.real_number)
        this->exx_nao.exd->exx_hamilt2rho(*this->pelec, this->pv, iter);
    else
        this->exx_nao.exc->exx_hamilt2rho(*this->pelec, this->pv, iter);
#endif

    // Calculate delta energy
    this->pelec->f_en.deband = this->pelec->cal_delta_eband(ucell);
    timing.finish();
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::finish_rt_trial(
    UnitCell& ucell, int istep, const module_rt::EndpointReaders& readers, int& iter,
    bool& conv_esolver, const StepIO& io, module_charge::DirectDensity* direct)
{
    std::ofstream& log = io.log;
    // Print occupation of each band
    if (iter == 1 && istep <= 2)
    {
        log << " k-point  State   Occupations" << std::endl;
        log << std::setiosflags(std::ios::showpoint);
        log << std::left;
        std::setprecision(6);
        for (int ik = 0; ik < this->kv.get_nks(); ik++)
        {
            for (int ib = 0; ib < this->inp_->nbands; ib++)
            {
                log << " " << std::setw(9) << ik + 1 << std::setw(8) << ib + 1 << std::setw(12) << this->pelec->wg(ik, ib)
                                     << std::endl;
            }
        }
        log << std::endl;
    }

    // Natural SCC increments exist only for a requested force calculation.
    // State/H/S diagnostics remain available for no-force hybrid propagation.
    const bool mobile = readers.mobile_spinor;
    const bool replay = readers.replay;
    ModuleBase::matrix potential_before;
    ModuleBase::matrix charge_before;
    if (readers.capture_scc || readers.native_scc)
    {
        potential_before = this->pelec->pot->get_eff_v();
        charge_before.create(this->inp_->nspin, this->chr.nrxx);
        for (int spin=0; spin<this->inp_->nspin; ++spin)
        {
            std::copy(this->chr.rho[spin], this->chr.rho[spin]+this->chr.nrxx,
                      charge_before.c+spin*this->chr.nrxx);
        }
    }
    module_rt::NativeEndpointSccView scc_view{this->pelec->vnew, potential_before, charge_before};
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
                                 timing_writer, "scf_finish", istep, iter);
    const int spin_channels = this->inp_->nspin == 2 ? 2 : 1;
    timing.set_workload(this->kv.kstars.size(), this->rt_unitary_map_.full_points.size(), spin_channels,
                        this->rt_unitary_map_.permitted_operations.size(), this->rt_identity_full_bz_);
    timing.phase("mixing_potential_output");
    const int completed_iteration = iter;
    ESolver_KS_LCAO<std::complex<double>, TR>::finish_lcao_trial(ucell, istep, iter, conv_esolver, direct);

    auto& route = *handoff_;
    route.mark(3);
    route.gv+=route.diff(2,3);
    timing.finish();
    const bool restricted = this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame;
    if (restricted && this->exx_info_.info_global.cal_exx
        && ModuleRT::unitary_exx_outer_restart(true, completed_iteration, iter, conv_esolver, this->maxniter, this->pv))
    {
        return;
    }
    bool collective = restricted || this->inp_->shg_imag_time || this->inp_->scf_algorithm == "hg_rt";
#ifdef __MPI
    collective = collective || this->zone_ != nullptr;
#endif
    if (collective)
    {
        ModuleRT::require_unitary_scf_progress(conv_esolver, this->oscillate_esolver, iter, this->maxniter, this->pv);
    }
    const bool detail = execution_->final_trace && conv_esolver;
    const double accepted_at = detail ? ac::now() : 0.0;

    bool host_psi_ready = this->psi != nullptr;
    bool host_dmk_ready = this->dmat.dm != nullptr;
#ifdef __MPI
    if (this->zone_)
    {
        // At acceptance the k owners still have their physical columns. finish()
        // exports to the host before lending storage to the endpoint readers.
        const auto& input = *this->inp_;
        const bool supported_u = !input.dft_plus_u
            || module_rt::zone_policy::static_onsite_u(input.dft_plus_u, input.yukawa_potential,
                                                       input.uramping_eV, input.occ_mat_ctrl, input.mixing_dftu);
        const bool spatial = (input.nspin == 1 || input.nspin == 2) && supported_u;
        const bool spinor = input.nspin == 4
            && ((route.fast() && mobile && use_td_moving_gauge)
                || (!input.shg_imag_time
                    && module_rt::spinor_policy::spinor_wavefunction(input.nspin, input.lspinorb, input.noncolin)
                    && supported_u));
        // Keep the frozen positive-weight owner export separate from trial eligibility.
        const bool frozen = module_rt::zone_policy::nonnegative_smearing(input.smearing_method)
            && input.td_orthonormalize && this->fixed_occupied_set_.ready();
        const bool ordinary = conv_esolver && this->zone_->provides_density() && (spatial || spinor)
            && input.symmetry == "-1" && !input.td_fixed_sewing_frame && !input.td_kpoint_symmetry
            && (input.smearing_method == "fixed" || frozen) && !input.ocp && !input.deepks_scf;
        const bool host_dmk_due = module_rt::spinor_policy::host_dmk_due(
            input.out_freq_td, readers.periodic, input.out_mul, input.out_dmk[0] != 0,
            input.deepks_out_labels, input.restart_save, readers.transient(), readers.final_substep);
        const bool discard_dmk = ordinary && readers.skip_host_dmk && !host_dmk_due;
        const bool allow_defer = route.reads_current() || TD_info::out_current == 0;
        const bool will_defer_dmk = module_rt::spinor_policy::defer_host_dmk(
            ordinary, route.fast(), route.save_next, allow_defer, host_dmk_due);
        const bool owner_dmk = ordinary && !discard_dmk && !will_defer_dmk && this->zone_->representative_dmk(
            istep, completed_iteration, this->pelec->wg, this->psi[0], *this->dmat.dm, log);
        const bool next = !readers.final_substep && !input.init_vecpot_file;
        const bool current = input.nspin == 1 && TD_info::out_current == 2;
        const bool keep_columns = ordinary && !replay && (next || current);
        this->zone_->finish(completed_iteration, conv_esolver, this->psi[0], log, keep_columns);
        if (conv_esolver && readers.final_substep) { ac::VC{}.swap(route.column_workspace); }
        route.mark(4);
        if (conv_esolver && this->zone_->provides_density())
        {
            host_psi_ready = this->psi != nullptr;
            // Only an interior step without host DMK consumers can defer DMK.
            // Replay, final endpoints, due Mulliken/DMK outputs, and saves always materialize it.
            const bool allow_deferred_state = route.pending_current()
                || (!route.reads_current() && TD_info::out_current == 0);
            route.deferred = module_rt::spinor_policy::defer_host_dmk(
                ordinary, route.fast(), route.save_next, allow_deferred_state, host_dmk_due);
            if (discard_dmk)
            {
                host_dmk_ready = false;
                ++route.counters.dmk_discarded;
                log << "RT_DENSITY step=" << istep << " host_dmk=unused next=overwrite" << '\n';
            }
            else if (route.deferred)
            {
                host_dmk_ready = false;
                ++route.counters.dmk_deferred;
            }
            else if (owner_dmk)
            {
                host_dmk_ready = true;
                ++route.counters.dmk_owner;
            }
            else
            {
                module_dm::dm_from_psi(&this->pv, this->pelec->wg, this->psi[0], *this->dmat.dm);
                host_dmk_ready = true;
                ++route.counters.dmk_fallback;
            }
        }
    }
#endif

    // This is the only path to the next TD left endpoint. The host has
    // finished its iteration readers, including the EXX outer-loop update.
    if (conv_esolver)
    {
        commit_rt_endpoint(ucell, istep, iter, readers, scc_view, accepted_at, io,
                           host_psi_ready, host_dmk_ready);
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::commit_rt_endpoint(
    UnitCell& ucell, int istep, int iter, const module_rt::EndpointReaders& readers,
    module_rt::NativeEndpointSccView& before, double accepted_at, const StepIO& io,
    const bool host_psi_ready, const bool host_dmk_ready)
{
    auto& route = *handoff_;
    auto& log = io.log;
    const auto& endpoint_directory = io.output;
    const bool mobile = readers.mobile_spinor;
    const bool replay = readers.replay;
    const bool detail = execution_->final_trace;
    auto* scc = readers.native_scc ? &before : nullptr;
    if (this->inp_->td_orthonormalize && !this->fixed_occupied_set_.ready())
    {
        // Keep the accepted GS weights, DM and H/S history intact. Only the
        // future RT selection is prepared from the explicitly requested weights.
        const auto rt_weights = elecstate::initial_rt_weights(this->pelec->wg,
                                                            this->inp_->ocp,
                                                            this->inp_->ocp_kb,
                                                            this->inp_->nbands,
                                                            this->inp_->nelec,
                                                            this->pelec->klist);
        this->fixed_occupied_set_.capture(this->kv.get_nks(), this->inp_->nbands, rt_weights.c);
    }

#ifdef __EXX
    if (this->inp_->td_stype == 2 && this->exx_info_.info_global.cal_exx)
    {
        const auto frame = this->exx_density_frame();
        const auto& dmk = this->dmat.dm->get_dmk_vec();
        if (this->exx_info_.info_ri.real_number)
        {
            this->exx_nao.exd->capture_rt_density(dmk, frame);
        }
        else
        {
            this->exx_nao.exc->capture_rt_density(dmk, frame);
        }
    }
#endif

    const bool onsite_dftu = readers.onsite;
    const bool hg_spinor_u = this->inp_->nspin == 4 && this->inp_->dft_plus_u == 1
        && (this->inp_->scf_algorithm == "hg_it" || this->inp_->scf_algorithm == "hg_rt");
    route.mark(5);
    if (onsite_dftu || (hg_spinor_u && istep > 0))
    {
        // The preceding H(R) used the previous SCF input DMR. Project the
        // converged endpoint DMR before the H/S history and observables are
        // committed, so the next interval starts with the accepted V_U.
        const auto& endpoint_a = this->td_field_manager_->A_state_ha();
        this->td_p->set_A_prop(istep, endpoint_a);
        this->p_hamilt->refresh(true);
        this->p_hamilt->updateHk(0);
        this->pelec->set_dftu_energy(this->dftu_->get_energy());
        this->pelec->f_en.edftu = this->dftu_->get_energy();
    }
    if (readers.native_history && replay)
    {
        auto* hamiltonian = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        if (!onsite_dftu) { hamiltonian->updateHk(0); }
        std::unique_ptr<module_rt::NativeEndpointDftuView> hubbard;
        if (onsite_dftu)
        {
            const double total_energy = this->pelec->f_en.etot;
            hubbard.reset(new module_rt::NativeEndpointDftuView{
                *this->dmat.dm->get_dmr_ptr(1), module_rt::capture_native_endpoint_dftu(
                ucell, this->kv, mobile ? this->kv : *this->rt_full_grid_, *this->td_field_manager_,
                *this->dftu_, this->inp_->onsite_radius, total_energy)});
        }
        module_rt::restore_native_endpoint_hs(this->inp_->read_file_dir, istep,
            *hamiltonian->getHR(), *hamiltonian->getSR(),
            this->chr, this->pelec->pot->get_eff_v(), *this->pw_rho, this->CE, scc, hubbard.get());
        if (hubbard)
        {
            module_rt::apply_native_endpoint_dftu(hubbard->state, ucell, *this->dftu_, this->pelec->f_en);
            this->pelec->set_dftu_energy(this->dftu_->get_energy());
        }
        hamiltonian->refresh(false);
    }
    route.mark(6);
    const double published_at = detail ? ac::now() : 0.0;
    bool real_history = false;
#ifdef __MPI
    namespace policy = module_rt::zone_policy;
    const auto& input = *this->inp_;
    const bool response_worker = this->response_phase_ != ResponseWorkerPhase::Unprepared;
    if (readers.transient() && this->zone_ && this->zone_->feedback()
        && policy::scalar_endpoint(input, this->exx_info_.info_global.cal_exx, response_worker))
    {
        const auto layout = policy::history_layout(input, TD_info::out_current, TD_info::out_current_k, istep);
        const bool fixed = layout == policy::History::Fixed;
        const char* mode = fixed ? "real" : "scalar";
        const bool automatic = fixed ? ModuleBase::SpatialKernelScope::fixed() && !policy::needs_matrix_output(input)
                                     : execution_->automatic;
        const char* option = execution_->history_mode.get();
        const bool planned = layout != policy::History::Dense && policy::selected(option, mode, automatic);
        const auto& previous = this->real_space_hs_history_;
        int usable = planned && previous.ready() && previous.electronic_step() == istep - 1
            && previous.spin_count() == 1 && previous.source_version() == this->accepted_source_version_
            && previous.layout_owner() == &this->pv;
        Parallel_Reduce::reduce_min(usable);
        real_history = usable != 0;
        if (real_history && !fixed && this->kv.get_nks() > 1) { this->p_hamilt->updateHk(0); }
        if (real_history)
        {
            log << "RT_HISTORY step=" << istep << " mode=" << mode << " nk=" << this->kv.get_nks() << '\n';
        }
        else if (planned)
        {
            log << "RT_HISTORY step=" << istep << " mode=dense reason=prior_generation_unavailable\n";
        }
    }
#endif
    const double refreshed_at = detail ? ac::now() : 0.0;
    this->store_h_s_psi(real_history);
    const double stored_at = detail ? ac::now() : 0.0;
    route.mark(7);

    if (this->inp_->td_stype == 2)
    {
        // The operator chain is on the last k with all spin banks assembled.
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const auto spin_hr = hamilt_lcao->getHR_vector();
        const auto& sr = *hamilt_lcao->getSR();
        const auto& e = this->td_field_manager_->efield_ha();
        const ModuleBase::Vector3<double> lattice_field_ry(
            2.0 * (e * ucell.a1) * ucell.lat0,
            2.0 * (e * ucell.a2) * ucell.lat0,
            2.0 * (e * ucell.a3) * ucell.lat0);
        if (this->accepted_source_version_ == std::numeric_limits<unsigned long long>::max())
        {
            throw std::overflow_error("RT accepted H/S source version exhausted");
        }
        const unsigned long long next_source = this->accepted_source_version_ + 1;
        this->real_space_hs_history_.capture(spin_hr, sr, istep, lattice_field_ry, next_source);
        // Commit provenance only after capture succeeds, not on force-save or
        // a failed partial history allocation.
        this->accepted_source_version_ = next_source;

        route.publish_source(next_source);
        route.mark(8);
        auto& energy = this->pelec->f_en;
        if (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
        {
            // Converged iter_finish updates rho and the potential but leaves
            // the propagated coefficients, frozen weights and DMK intact.
            const bool accept_trial_dmr = istep > 0 && this->fixed_occupied_set_.ready();
            this->capture_accepted_state(ucell, istep, iter, accept_trial_dmr, readers.defer_fixed);
            const bool imaginary_seed = ModuleRT::native_fixed_frame_imaginary_seed(*this->inp_);
            if ((onsite_dftu || imaginary_seed) && !replay)
            {
                // Use the same physical BZ and accepted H for the reported
                // energy as for the density and current. A static seed carries
                // the reference SCF eigenvalues rather than RT band energies.
                energy.eband = this->rt_endpoint_hamilt_->band_energy(*this->rt_accepted_state_);
            }
        }
        else if (this->inp_->shg_imag_time)
        {

            if(route.fast()){
                const auto t=ac::now();
                ac::check(route.accepted() && route.map && route.q==istep && onsite_dftu && !replay, this->pv.comm(),"unexpected endpoint");
                route.h.pairs=route.map->graph().pairs();
                route.map->gather(*module_rt::complex_bank(hamilt_lcao->getHR()),route.h.values);

                if(route.save_next)route.local_h=route.map->values(*module_rt::complex_bank(hamilt_lcao->getHR()));
                route.new_energy=route.energy(route.h,this->pv.comm());
                energy.eband=route.new_energy;
                route.sparse_time=ac::now()-t;
            }else{
            // Full grid, no sewing. store_h_s_psi has just folded the
            // accepted endpoint at A_state into the rank-local H(k) blocks.
            const auto* h = this->Hk_laststep.template data<std::complex<double>>();
            std::vector<const std::complex<double>*> blocks;
            for (int k = 0; k < this->kv.get_nks(); ++k) { blocks.push_back(h + k * this->pv.nloc); }
            energy.eband = ModuleRT::endpoint_band_energy(this->pv, this->dmat.dm->get_dmk_vec(), blocks);
            route.old_energy=energy.eband;
            }
            route.mark(9);
        }
        else if (route.fast())
        {
            const double t = ac::now();
            const auto* hr = module_rt::complex_bank(hamilt_lcao->getHR());
            ac::check(route.accepted() && route.map && hr != nullptr && route.q == istep && !replay,
                      this->pv.comm(), "unexpected endpoint");
            route.h.pairs = route.map->graph().pairs();
            route.map->gather(*hr, route.h.values);
            if (route.save_next)
            {
                route.local_h = route.map->values(*hr);
            }
            if (hg_spinor_u && istep > 0)
            {
                route.new_energy = route.energy(route.h, this->pv.comm());
                energy.eband = route.new_energy;
            }
            route.sparse_time = ac::now() - t;
            route.mark(9);
        }
        else if (hg_spinor_u && istep > 0 && !replay)
        {
            const auto* h = this->Hk_laststep.template data<std::complex<double>>();
            std::vector<const std::complex<double>*> blocks;
            for (int k = 0; k < this->kv.get_nks(); ++k) { blocks.push_back(h + k * this->pv.nloc); }
            energy.eband = ModuleRT::endpoint_band_energy(this->pv, this->dmat.dm->get_dmk_vec(), blocks);
            route.old_energy = energy.eband;
        }
        if ((onsite_dftu || this->inp_->shg_imag_time || (hg_spinor_u && istep > 0)) && !replay)
        {
            energy.deband = this->pelec->cal_delta_eband(ucell);
            energy.calculate_etot();
            energy.etot_old = energy.etot;
        }
    }
    const bool heff_ready = this->inp_->td_stype == 2 && route.fast() && !route.h.values.empty();
    route.artifacts.publish(istep, this->accepted_source_version_, host_psi_ready, host_dmk_ready, heff_ready);

    // cal_converged() has already produced the natural vnew = V(new)-V(old)
    // used by force_scc().  Capture that exact buffer after the accepted
    // source identity is committed; do not call get_vnew() again here.
    if (readers.capture_scc)
    {
        int snapshot_failure = 0;
        try
        {
            if (!this->rt_accepted_state_ || !this->pelec->vnew_exist
                || this->pelec->vnew.nc!=this->pw_rho->nrxx)
            { throw std::logic_error("Missing accepted SCC source or mismatched force grid"); }
            ModuleBase::matrix charge_after(this->inp_->nspin, this->chr.nrxx);
            for (int spin=0; spin<this->inp_->nspin; ++spin)
            {
                std::copy(this->chr.rho[spin], this->chr.rho[spin]+this->chr.nrxx,
                          charge_after.c+spin*this->chr.nrxx);
            }
            ModuleRT::write_scc_natural_snapshot(scc_vnew_diagnostics_,
                this->rt_accepted_state_->identity(), before.input_potential,
                this->pelec->pot->get_eff_v(), this->pelec->vnew, before.input_charge, charge_after);
        }
        catch (const std::exception&) { snapshot_failure = 1; }
        Parallel_Reduce::reduce_max(snapshot_failure);
        if (snapshot_failure) { throw std::runtime_error("Cannot write natural SCC vnew diagnostics"); }
    }

    if (detail)
    {
        std::fprintf(stderr, "RT_PUBLISH q=%d iter=%d columns=%.9g refresh=%.9g store=%.9g capture=%.9g\n",
            istep, iter, published_at-accepted_at, refreshed_at-published_at,
            stored_at-refreshed_at, ac::now()-stored_at);
    }
    // after_scf shifts the charge predictor. Store its input at the very
    // same point where a replay restores it; otherwise the joined step shifts it twice.
    if (readers.save_native)
    {
        const auto h = this->real_space_hs_history_.copy_hamiltonian(0, istep, this->accepted_source_version_);
        const auto s = this->real_space_hs_history_.copy_overlap(istep, this->accepted_source_version_);
        std::unique_ptr<module_rt::NativeEndpointDftuView> hubbard;
        if (onsite_dftu)
        {
            const double total_energy = this->pelec->f_en.etot;
            hubbard.reset(new module_rt::NativeEndpointDftuView{
                *this->dmat.dm->get_dmr_ptr(1), module_rt::capture_native_endpoint_dftu(
                ucell, this->kv, mobile ? this->kv : *this->rt_full_grid_, *this->td_field_manager_,
                *this->dftu_, this->inp_->onsite_radius, total_energy)});
        }
        module_rt::write_native_endpoint_hs(endpoint_directory, istep, *h, *s,
            this->chr, this->pelec->pot->get_eff_v(), *this->pw_rho, this->CE, scc, hubbard.get());
    }

    // Calculate energy-density matrix for RT-TDDFT
    if (readers.final_substep && istep >= (this->inp_->init_wfc == "file" ? 0 : 1) && this->inp_->td_edm == 0
        && this->inp_->td_stype != 2)
    {
        if (use_tensor && use_lapack)
        {
            module_dm::edm_tddft_lapack<Device>(this->pv,
                                                this->dmat,
                                                this->kv,
                                                static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
        else
        {
            module_dm::edm_tddft(this->pv, this->dmat, this->kv, static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::store_h_s_psi(const bool real_history)
{
    const int nbands = this->inp_->nbands;
    const int nlocal = PARAM.globalv.nlocal;

    const bool dense = !real_history && !handoff_->fast();
    if (real_history && this->Hk_laststep.NumElements() != 0)
    {
        // Retire the old dense generation. The next step folds H(R), S(R)
        // at its own stage phase rather than reusing this arrival phase.
        this->Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
        this->Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    }
    if (this->psi_laststep == nullptr)
    {
        this->psi_laststep = new psi::Psi<std::complex<double>>(this->kv.get_nks(),
#ifdef __MPI
                                                                this->pv.ncol_bands,
                                                                this->pv.nrow,
#else
                                                                nbands,
                                                                nlocal,
#endif
                                                                this->kv.ngk,
                                                                true);
    }

    // Length of Hk_laststep and Sk_laststep, nlocal * nlocal for global, nloc for local
    const int len_HS_ik = use_tensor && use_lapack ? nlocal * nlocal : this->pv.nloc;
    const int len_HS_all = this->kv.get_nks() * len_HS_ik;

    // Allocate memory for Hk_laststep, if (use_tensor && use_lapack), should be global
    if (dense && this->Hk_laststep.NumElements() != len_HS_all)
    {
        this->Hk_laststep
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
        this->Hk_laststep.zero();
    }

    // Allocate memory for Sk_laststep, if (use_tensor && use_lapack), should be global
    if (dense && this->Sk_laststep.NumElements() != len_HS_all)
    {
        this->Sk_laststep
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
        this->Sk_laststep.zero();
    }

    // Keep every band and advance both wavefunction cursors in host order.
    for (int ik = 0; ik < this->kv.get_nks(); ++ik)
    {
        this->psi->fix_k(ik);
        this->psi_laststep->fix_k(ik);

        // Copy data from psi to psi_laststep at k-point ik
        const int len_psi_ik = this->psi->get_nbands() * this->psi->get_nbasis();
        for (int index = 0; index < len_psi_ik; ++index)
        {
            psi_laststep[0].get_pointer()[index] = this->psi[0].get_pointer()[index];
        }

        // Preserve the final Hamiltonian cursor and refresh the live
        // matrix pointers even when no dense copy will be consumed.
        if (real_history && ik + 1 < this->kv.get_nks()) { continue; }
        if (handoff_->fast())
        {
            if (ik + 1 == this->kv.get_nks()) { this->p_hamilt->updateHk(ik); }
            continue;
        }
        // Get H and S matrices at k-point ik
        this->p_hamilt->updateHk(ik);
        hamilt::MatrixBlock<std::complex<double>> h_mat;
        hamilt::MatrixBlock<std::complex<double>> s_mat;
        static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)->matrix(h_mat, s_mat);

        if (real_history) { continue; }
        const bool gather_global = use_tensor && use_lapack;
        auto* stored_h = this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik;
        auto* stored_s = this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik;
        module_rt::store_hs_matrix(h_mat, gather_global, len_HS_ik, stored_h);
        module_rt::store_hs_matrix(s_mat, gather_global, len_HS_ik, stored_s);
    } // end ik
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::setup_k_points(UnitCell& ucell, const Input_para& inp,
                                                    const std::string& global_out_dir)
{
    this->rt_unitary_map_ = K_Vectors::UnitaryStarMap();
    this->rt_identity_full_bz_ = false;
    if (!inp.td_kpoint_symmetry)
    {
        // The fixed-frame full-BZ reference keeps the analyzed crystal
        // operations available for the identity sewing map, but must not use
        // the ordinary IBZ reduction when constructing its reference grid.
        const int saved_symmetry_flag = ModuleSymmetry::Symmetry::symm_flag;
        if (inp.td_fixed_sewing_frame)
        {
            ModuleSymmetry::Symmetry::symm_flag = -1;
        }
        ESolver_FP::setup_k_points(ucell, inp, global_out_dir);
        ModuleSymmetry::Symmetry::symm_flag = saved_symmetry_flag;
        if (inp.td_fixed_sewing_frame)
        {
            if (ucell.symm.nrotk <= 0)
            {
                throw std::invalid_argument("Fixed sewing full-BZ reference requires symmetry=1 so the identity operation is available");
            }
            const int channels = inp.nspin == 2 ? 2 : 1;
            const int full_count = this->kv.get_nkstot_nospin();
            if (full_count <= 0 || this->kv.get_nkstot() != channels * full_count
                || this->kv.kvec_c_full.size() < static_cast<std::size_t>(full_count)
                || this->kv.wk.empty())
            {
                throw std::invalid_argument("Invalid full-BZ k-grid for fixed sewing reference");
            }
            // After MPI k distribution, kvec_d/wk are pool-local while
            // kvec_c_full remains the broadcast spin-free mesh. Reconstruct
            // direct coordinates from the global Cartesian list and use the
            // uniform MP weight carried by every local point.
            const auto reciprocal_inverse = ucell.G.Inverse();
            this->rt_unitary_map_.full_points.resize(full_count);
            for (int point = 0; point < full_count; ++point)
            {
                this->rt_unitary_map_.full_points[point] = this->kv.kvec_c_full[point] * reciprocal_inverse;
            }
            this->rt_unitary_map_.full_weights.assign(full_count, this->kv.wk.front());
            this->rt_unitary_map_.representative_points = this->rt_unitary_map_.full_points;
            this->rt_unitary_map_.representative_indices.resize(full_count);
            this->rt_unitary_map_.member_operations.assign(full_count, 0);
            this->rt_unitary_map_.restoration_indices.resize(full_count);
            this->rt_unitary_map_.star_sizes.assign(full_count, 1);
            this->rt_unitary_map_.permitted_operations = {0};
            // The ordinary full-BZ setup does not populate kstars because it
            // normally follows the legacy (non-sewing) consumer path.  The
            // identity sewing reference still needs one explicit identity
            // member per full point for the sewing cache validators.
            this->kv.kstars.resize(full_count);
            this->kv.is_mp = true;
            for (int point = 0; point < full_count; ++point)
            {
                this->rt_unitary_map_.representative_indices[point] = point;
                this->rt_unitary_map_.restoration_indices[point] = point;
                this->kv.kstars[point] = {{0, this->rt_unitary_map_.full_points[point]}};
            }
            this->rt_full_grid_.reset(new K_Vectors());
            this->rt_full_grid_->set_full_unitary_view(this->kv, this->rt_unitary_map_, inp.nspin, ucell.G);
            this->rt_identity_full_bz_ = ModuleRT::is_identity_full_bz_map(this->kv, this->rt_unitary_map_);
        }
        return;
    }
    std::vector<int> operations;
    int invalid = ModuleSymmetry::Symmetry::symm_flag != 1 || ucell.symm.nrotk <= 0
        || inp.td_vext_dire.empty();
    if (!invalid)
    {
        try
        {
            operations = select_rt_field_operations(ucell,inp);
        }
        catch (const std::exception&) { invalid = 1; }
    }
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("RT field/atom-center selection does not define a valid static unitary subgroup"); }
    this->configure_k_points(ucell, inp, global_out_dir, &operations, &this->rt_unitary_map_);
    this->rt_full_grid_.reset(new K_Vectors());
    this->rt_full_grid_->set_full_unitary_view(this->kv, this->rt_unitary_map_, inp.nspin, ucell.G);
    // A field-selected subgroup can contain only the identity. Reuse the
    // full-BZ bypass only after validating the complete point/order map;
    // equal representative/full counts alone do not imply an identity map.
    this->rt_identity_full_bz_ = ModuleRT::is_identity_full_bz_map(this->kv, this->rt_unitary_map_);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_common_phase_history(const UnitCell& ucell,
                                                               const int electronic_step)
{
    if (!this->real_space_hs_history_.ready()
        || this->real_space_hs_history_.electronic_step() != electronic_step - 1)
    {
        throw std::runtime_error("Missing preceding accepted real-space H/S history for sHG propagation");
    }
    const int nks = this->kv.get_nks();
    const int global_dimension = this->pv.get_global_row_size();
    const bool gather_global = use_tensor && use_lapack;
    const int stored_size = gather_global ? global_dimension * global_dimension : this->pv.nloc;
    const ct::TensorShape shape({nks, stored_size});
    this->common_phase_h_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, shape);
    this->common_phase_s_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, shape);
    this->common_phase_h_history_.zero();
    this->common_phase_s_history_.zero();
    const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver);
    const int layout = column_major ? 1 : 0;
    const int leading_dimension = column_major ? this->pv.get_row_size() : this->pv.get_col_size();
    std::vector<std::complex<double>> local_h(this->pv.nloc);
    std::vector<std::complex<double>> local_s(this->pv.nloc);
    const auto& phase_a = this->td_field_manager_->A_prop_ha();
    const ModuleBase::Vector3<double> lattice_phase(
        phase_a * ucell.a1 * ucell.lat0,
        phase_a * ucell.a2 * ucell.lat0,
        phase_a * ucell.a3 * ucell.lat0);
    const auto phase = this->real_space_hs_history_.phase_map(lattice_phase);
    for (int ik = 0; ik < nks; ++ik)
    {
        const int spin = this->inp_->nspin == 2 ? this->kv.isk[ik] : 0;
        this->real_space_hs_history_.fold(spin, this->kv.kvec_d[ik], phase_a, phase,
                                         leading_dimension, layout, local_h, local_s);
        const hamilt::MatrixBlock<std::complex<double>> h_block = {
            local_h.data(), static_cast<std::size_t>(this->pv.nrow),
            static_cast<std::size_t>(this->pv.ncol), this->pv.desc};
        const hamilt::MatrixBlock<std::complex<double>> s_block = {
            local_s.data(), static_cast<std::size_t>(this->pv.nrow),
            static_cast<std::size_t>(this->pv.ncol), this->pv.desc};
        auto* stored_h = this->common_phase_h_history_.template data<std::complex<double>>() + ik * stored_size;
        auto* stored_s = this->common_phase_s_history_.template data<std::complex<double>>() + ik * stored_size;
        module_rt::store_hs_matrix(h_block, gather_global, stored_size, stored_h);
        module_rt::store_hs_matrix(s_block, gather_global, stored_size, stored_s);
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::after_scf(UnitCell& ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_LCAO_TDDFT", "after_scf");
    ModuleBase::timer::start(this->classname, "after_scf");

    if (this->inp_->td_stype == 2)
    {
        // Observables consume the arriving coefficient frame. The next
        // arrival restores the independently held propagation-stage A.
        td_p->set_A_prop(istep, td_field_manager_->A_state_ha());
    }

    if (conv_esolver && !this->inp_->td_kpoint_symmetry && !this->inp_->td_fixed_sewing_frame && handoff_)
    {
        const bool check_version = this->inp_->td_stype == 2;
        const bool ctrl_scf_due = (this->inp_->out_freq_td == 0)
            || ModuleIO::td_output_due(istep, this->inp_->out_freq_td);
        if (ctrl_scf_due && (this->inp_->out_mul || this->inp_->out_dmk[0] != 0))
        {
            int missing_dmk = !handoff_->artifacts.dmk_matches(
                istep, this->accepted_source_version_, check_version);
            Parallel_Reduce::reduce_max(missing_dmk);
            if (missing_dmk)
            {
                throw std::logic_error("Ordinary Mulliken/DMK output requires synchronized accepted host DMK");
            }
        }
        if (ctrl_scf_due && (elecstate::ElecStateLCAO<std::complex<double>>::out_wfc_lcao != 0
                             || this->inp_->out_dos != 0))
        {
            int missing_psi = !this->psi || !handoff_->artifacts.psi_matches(
                istep, this->accepted_source_version_, check_version);
            Parallel_Reduce::reduce_max(missing_psi);
            if (missing_psi)
            {
                throw std::logic_error("Ordinary WFC/DOS output requires synchronized accepted host Psi");
            }
        }
    }

    const auto begin_host = std::chrono::steady_clock::now();
    ESolver_KS_LCAO<std::complex<double>, TR>::after_scf(ucell, istep, conv_esolver);
    const auto begin_readout = std::chrono::steady_clock::now();

    this->observe_rt_accepted_state(ucell, istep, conv_esolver);
    if (execution_->post_trace)
    {
        std::ostringstream line;
        line << "RT_POST step=" << istep << " host=" << std::chrono::duration<double>(begin_readout-begin_host).count()
             << " readout=" << std::chrono::duration<double>(std::chrono::steady_clock::now()-begin_readout).count() << '\n';
        std::cout << line.str();
    }

    ModuleBase::timer::end(this->classname, "after_scf");
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::observe_rt_accepted_state(
    UnitCell& ucell, const int istep, const bool conv_esolver)
{
    const std::string& output_dir = PARAM.globalv.global_out_dir;
    std::ostream& running_log = GlobalV::ofs_running;
    if (conv_esolver && ModuleRT::uses_onsite_u_endpoint(*this->inp_))
    {
        running_log << "RT_HUBBARD_ACCEPTED electronic_step=" << istep << '\n';
        const int npol = ucell.get_npol();
        DFTU_BASE::output(*this->dftu_, ucell, this->inp_->out_chg[0], output_dir,
                          this->inp_->nspin, npol, DFTU_BASE::SOC_LAYOUT_PAULI);
    }

    // Output energy for sub-loop (electronic step)
    std::cout << " Potential (Ry): " << std::setprecision(15) << this->pelec->f_en.etot << std::endl;

    // Output dipole, current, etc.
    auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    if (this->inp_->dft_plus_u == 1 && TD_info::out_current == 1)
    {
        if (!conv_esolver)
        {
            throw std::runtime_error("Hubbard current requires a converged electronic endpoint");
        }
        this->velocity_mat->update_hubbard(*hamilt_lcao);
    }
    if (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
    {
        if (conv_esolver && TD_info::out_current != 0)
        {
            if (TD_info::out_current != 1 && TD_info::out_current != 2)
            {
                throw std::logic_error("Unknown restricted current consumer");
            }
            if (!this->rt_accepted_state_ || !this->rt_full_grid_
                || this->rt_accepted_state_->identity().electronic_step != istep
                || this->rt_accepted_state_->identity().source_version != this->accepted_source_version_)
            {
                throw std::logic_error("Current consumer requires the current accepted full-grid snapshot");
            }
            this->rt_accepted_state_->require_accepted();
            const auto& current_a = this->rt_accepted_state_->identity().a_ha;
            if (current_a.x != TD_info::A_prop_ha.x || current_a.y != TD_info::A_prop_ha.y
                || current_a.z != TD_info::A_prop_ha.z)
            {
                throw std::logic_error("Current operator phase does not match the accepted endpoint");
            }
            const auto& weights = this->rt_accepted_state_->weights();
            const auto* overlap = this->two_center_bundle_.overlap_orb.get();
            const bool use_accepted_dmk = this->inp_->td_fixed_sewing_frame && this->inp_->td_stype == 2;
            const auto* accepted_dmk = use_accepted_dmk ? &this->rt_accepted_state_->dmk() : nullptr;
            if (TD_info::out_current == 2)
            {
                const psi::Psi<std::complex<double>>* full_psi = nullptr;
                if (!accepted_dmk) { full_psi = &this->accepted_full_psi(ucell); }
                if (!this->rt_endpoint_hamilt_)
                {
                    throw std::logic_error("Commutator current requires accepted endpoint H/S");
                }
                this->rt_endpoint_hamilt_->require_source(*this->rt_accepted_state_);
                const auto& identity = this->rt_accepted_state_->identity();
                auto sr = this->real_space_hs_history_.copy_overlap(
                    identity.electronic_step, identity.source_version);
                std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> hr_owners;
                std::vector<const hamilt::HContainer<std::complex<double>>*> spin_hr;
                for (std::size_t spin = 0; spin < this->real_space_hs_history_.spin_count(); ++spin)
                {
                    auto hr = this->real_space_hs_history_.copy_hamiltonian(
                        spin, identity.electronic_step, identity.source_version);
                    std::unique_ptr<hamilt::HContainer<std::complex<double>>> converted(
                        new hamilt::HContainer<std::complex<double>>(&this->pv));
                    ModuleIO::init_from_hR(hr.get(), converted.get());
                    ModuleIO::add_HR(hr.get(), converted.get());
                    spin_hr.push_back(converted.get());
                    hr_owners.push_back(std::move(converted));
                }
                // History already includes EXX. No sum_HR/extra velocity term
                // or endpoint phase is added before the actual sHG folding.
                ModuleIO::write_current_comm_with_weights(ucell, this->gd, istep,
                    full_psi, weights, *this->rt_full_grid_, &this->pv, this->orb_,
                    this->td_p, *sr, spin_hr, accepted_dmk, nullptr);
            }
            else if (TD_info::out_current_k)
            {
                const psi::Psi<std::complex<double>>* full_psi = nullptr;
                if (!accepted_dmk) { full_psi = &this->accepted_full_psi(ucell); }
                ModuleIO::write_current_eachk_with_weights<TR>(ucell, istep, full_psi, weights,
                    *this->rt_full_grid_, overlap, &this->pv, this->orb_, this->velocity_mat,
                    this->td_p, this->RA, accepted_dmk);
            }
            else if (this->inp_->td_fixed_sewing_frame && this->inp_->td_stype == 2)
            {
                if (!this->rt_accepted_current_density_)
                {
                    this->rt_accepted_current_density_.reset(new ModuleIO::AcceptedCurrentDensity);
                }
                auto expected = this->rt_accepted_state_->identity();
                expected.electronic_step = istep;
                expected.source_version = this->accepted_source_version_;
                expected.time = istep * this->inp_->td_dt;
                expected.a_ha = this->td_field_manager_->A_state_ha();
                const int channels = this->inp_->nspin == 2 ? 2 : 1;
                ModuleIO::write_current_accepted<TR>(ucell, istep, *this->rt_accepted_state_, expected,
                    weights, *this->rt_full_grid_, channels, this->pv, *this->velocity_mat, this->RA,
                    this->td_p->get_phase_hybrid(), *this->rt_accepted_current_density_);
            }
            else
            {
                const bool sum_spin_channels = true;
                const auto* full_psi = &this->accepted_full_psi(ucell);
                ModuleIO::write_current_with_weights<TR>(ucell, istep, full_psi, weights,
                    *this->rt_full_grid_, overlap, &this->pv, this->orb_, this->velocity_mat,
                    this->td_p, this->RA, sum_spin_channels);
            }
        }
    }
    else
    {
        ModuleIO::CurrentDmkProbe audit;
        audit.handoff = handoff_.get();
        const char* request = execution_->current.get();
#ifdef __MPI
        if (!request && TD_info::out_current == 2)
        {
            const bool exact_exchange = this->exx_info_.info_global.cal_exx;
            const bool ked = XC_Functional::get_ked_flag();
            const bool laplacian = XC_Functional::get_need_laplacian();
            const bool tau_operator = ked || laplacian;
            const bool semilocal_xc = module_rt::zone_policy::semilocal_operator(
                XC_Functional::get_func_type(), exact_exchange, ked, laplacian, this->inp_->mixing_tau);
            if (module_rt::ZoneStep::automatic_readout(*this->inp_, this->pelec->wg, this->pv, this->kv.isk,
                                                       module_rt::ZoneStep::Readout::Electronic, *execution_,
                                                       exact_exchange, tau_operator, semilocal_xc))
            {
                request = "zone";
            }
        }
#endif
        if (request && *request && std::string(request) != "off" && TD_info::out_current == 2)
        {
            audit.mode = ModuleIO::CurrentDmkProbe::Mode::Unsupported;
            const std::string mode(request);
            const bool eligible = conv_esolver && this->inp_->td_stype == 2
                && this->inp_->device == "cpu"
                // The connection acts only during propagation. Read the
                // accepted physical endpoint at A_state for the current.
                && !use_tensor && !this->exx_info_.info_global.cal_exx
                && (!use_td_moving_gauge || mode == "zone" || mode == "zone_check")
                && this->psi && this->dmat.dm && this->td_p && this->td_p->get_istep() == istep
                && this->kv.get_nks() == this->kv.get_nkstot()
                && this->real_space_hs_history_.ready()
                && this->real_space_hs_history_.electronic_step() == istep
                && this->accepted_source_version_ != 0;
            bool zone = false;
#ifdef __MPI
            const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver);
            const bool ordinary_full_bz = !this->inp_->shg_imag_time && !this->inp_->td_fixed_sewing_frame
                && !this->inp_->td_kpoint_symmetry && !this->inp_->gamma_only && this->inp_->symmetry == "-1";
            const bool supported_u = !this->inp_->dft_plus_u
                || module_rt::zone_policy::static_onsite_u(this->inp_->dft_plus_u, this->inp_->yukawa_potential,
                    this->inp_->uramping_eV, this->inp_->occ_mat_ctrl, this->inp_->mixing_dftu);
            const bool ordinary_spinor_readout = module_rt::spinor_policy::zone_readout(
                module_rt::spinor_policy::spinor_wavefunction(
                    this->inp_->nspin, this->inp_->lspinorb, this->inp_->noncolin),
                std::is_same<TR, std::complex<double>>::value, column_major,
                ordinary_full_bz, supported_u);
            zone = (mode == "zone" || mode == "zone_check")
                && (ordinary_spinor_readout
                    || (std::is_same<TR, std::complex<double>>::value && column_major
                        && ModuleRT::mobile_imaginary_rt(*this->inp_)
                        && ModuleRT::imaginary_rt_layout(*this->inp_)));
            if (eligible && (mode == "zone" || mode == "zone_check")
                && std::is_same<TR, double>::value && (this->inp_->nspin == 1 || this->inp_->nspin == 2)
                && !this->inp_->td_fixed_sewing_frame && !this->inp_->td_kpoint_symmetry
                && ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver))
            {
                const auto& arriving = td_field_manager_->A_state_ha();
                const auto& active = TD_info::A_prop_ha;
                if (active.x == arriving.x && active.y == arriving.y && active.z == arriving.z)
                {
                    audit.mode = mode == "zone" ? ModuleIO::CurrentDmkProbe::Mode::Zone
                                                : ModuleIO::CurrentDmkProbe::Mode::ZoneCheck;
                    audit.source = this->accepted_source_version_;
                }
            }
#endif
            if (eligible && this->inp_->nspin == 4 && (mode == "check" || mode == "dmk" || zone))
            {
                const auto& arriving = td_field_manager_->A_state_ha();
                const auto& active = TD_info::A_prop_ha;
                const std::size_t extent = static_cast<std::size_t>(this->kv.get_nks()) * this->pv.nloc;
                if (active.x == arriving.x && active.y == arriving.y && active.z == arriving.z

                    && ((handoff_->fast() && zone && mode=="zone" && handoff_->accepted() && handoff_->q==istep)
                        || (this->Hk_laststep.NumElements()==extent && this->Sk_laststep.NumElements()==extent)))
                {
                    audit.mode = mode == "check" ? ModuleIO::CurrentDmkProbe::Mode::Check
                                                 : ModuleIO::CurrentDmkProbe::Mode::Dmk;
                    if (zone)
                    {
                        audit.mode = mode == "zone" ? ModuleIO::CurrentDmkProbe::Mode::Zone
                                                    : ModuleIO::CurrentDmkProbe::Mode::ZoneCheck;
                    }
                    audit.source = this->accepted_source_version_;
                    audit.density = handoff_->deferred ? nullptr : &this->dmat.dm->get_dmk_vec();
                    audit.h = handoff_->fast()?nullptr:this->Hk_laststep.template data<std::complex<double>>();
                    audit.s = handoff_->fast()?nullptr:this->Sk_laststep.template data<std::complex<double>>();
                }
            }
        }
        handoff_->mark(12);
        ModuleIO::ctrl_output_td<TR>(ucell,
                                 this->chr.rho_save,
                                 this->chr.rhopw,
                                 istep,
                                 this->psi,
                                 this->pelec,
                                 this->kv,
                                 this->two_center_bundle_.overlap_orb.get(),
                                 &this->pv,
                                 this->orb_,
                                 this->velocity_mat,
                                 this->gd,
                                 hamilt_lcao,
                                 this->RA,
                                 this->td_p,
                                 this->exx_nao,
                                 this->exx_info_,
                                 &audit);
        handoff_->mark(13);
    }

    // Checkpoint indices follow the absolute electronic clock across restarts.
    const int first_step = execution_->plateau_first;
    const int wfc_stride = execution_->plateau_stride;
    if (use_td_moving_gauge && conv_esolver && first_step >= 0 && istep >= first_step
        && (istep - first_step) % wfc_stride == 0)
    {
        const int binary_wfc = 2;
        const bool append = false;
        ModuleIO::write_wfc_nao_to_dir(output_dir, binary_wfc, append, *this->psi,
            this->pelec->ekb, this->pelec->wg, this->kv.kvec_c, this->kv.ik2iktot,
            this->kv.get_nkstot(), this->pv, this->inp_->nspin, istep);
        const auto& vector_potential = td_field_manager_->A_state_ha();
        running_log << std::scientific << std::setprecision(16)
                             << "RT_PLATEAU_WFC step=" << istep
                             << " a_state_ha=" << vector_potential.x << " " << vector_potential.y
                             << " " << vector_potential.z << '\n';
    }

    if (this->rt_berry_ && conv_esolver
        && (this->response_berry_sample_steps_.empty()
            || std::binary_search(this->response_berry_sample_steps_.begin(),
                                  this->response_berry_sample_steps_.end(), istep)))
    {
        if (GlobalV::MY_RANK == 0)
        {
            if (!rt_berry_output_.is_open())
            {
                rt_berry_output_.open(output_dir + "berry_pol.log");
                if (!rt_berry_output_)
                {
                    ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT", "Cannot open berry_pol.log");
                }
            }
            const double time_fs = istep * this->inp_->td_dt;
            rt_berry_output_ << "\nRT_BERRY_SAMPLE electronic_step=" << istep
                             << " time_fs=" << std::scientific << std::setprecision(15) << time_fs
                             << " gdir=" << this->inp_->gdir
                             << " link_order=" << this->inp_->berry_link_order << "\n";
        }
        ModuleBase::Vector3<double> berry_a_ha;
        if (this->inp_->td_stype == 2)
        {
            berry_a_ha = td_field_manager_->A_state_ha();
        }
        this->rt_berry_->begin_rt_sample(istep);
        this->rt_berry_->lcao_method.set_endpoint_vector_potential(berry_a_ha);
        if (this->inp_->td_kpoint_symmetry || this->inp_->td_fixed_sewing_frame)
        {
            if (!this->rt_accepted_state_ || !this->rt_full_grid_
                || this->rt_accepted_state_->identity().electronic_step != istep
                || this->rt_accepted_state_->identity().source_version != this->accepted_source_version_)
            {
                throw std::logic_error("Berry consumer requires the current accepted full-grid snapshot");
            }
            this->rt_accepted_state_->require_accepted();
            const auto& accepted_a = this->rt_accepted_state_->identity().a_ha;
            if (accepted_a.x != TD_info::A_prop_ha.x || accepted_a.y != TD_info::A_prop_ha.y
                || accepted_a.z != TD_info::A_prop_ha.z)
            {
                throw std::logic_error("Berry operator phase does not match the accepted endpoint");
            }
            const double occupation_tolerance = 1e-12;
            const auto& full_psi = this->accepted_full_psi(ucell);
            const auto berry_view = ModuleRT::make_accepted_full_state_view(
                *this->rt_accepted_state_, *this->rt_full_grid_, full_psi,
                this->inp_->nelec, this->inp_->nspin, occupation_tolerance);
            int invalid_berry = !berry_view.valid();
            Parallel_Reduce::reduce_max(invalid_berry);
            if (invalid_berry)
            {
                throw std::invalid_argument(berry_view.occupation.reason);
            }
            this->rt_berry_->lcao_method.set_endpoint_vector_potential(accepted_a);
            if (istep == 0 && berry_view.occupation.kind == ModuleRT::BerryOccupationKind::LeadingBandManifold)
            {
                running_log << "RT_BERRY_OCCUPATION: " << berry_view.occupation.reason
                                     << "; occupied_bands=" << berry_view.occupation.occupied_bands << std::endl;
            }
            this->rt_berry_->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max,
                berry_view.psi, this->pw_rho, this->pw_wfc, *berry_view.grid, rt_berry_output_);
        }
        else
        {
            const psi::Psi<std::complex<double>>* berry_psi = this->accepted_ordinary_psi(istep);
            this->rt_berry_->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max,
                berry_psi, this->pw_rho, this->pw_wfc, this->kv, rt_berry_output_);
        }
    }

}

template <typename TR, typename Device>
const psi::Psi<std::complex<double>>* ESolver_KS_LCAO_TDDFT<TR, Device>::accepted_ordinary_psi(
    const int electronic_step)
{
    const bool check_version = this->inp_->td_stype == 2;
    int missing = !this->psi || !handoff_
        || !handoff_->artifacts.psi_matches(electronic_step, this->accepted_source_version_, check_version);
    Parallel_Reduce::reduce_max(missing);
    if (missing)
    {
        throw std::logic_error(
            "Ordinary Berry requires a synchronized accepted wavefunction at the current source version");
    }
    handoff_->artifacts.berry_done = true;
    ++handoff_->counters.berry_checks;
    return this->psi;
}

template <typename TR, typename Device>
ExxDensityFrame ESolver_KS_LCAO_TDDFT<TR, Device>::exx_density_frame() const
{
    auto frame = current_density_frame_;
    frame.hybrid = this->inp_->td_stype == 2;
    return frame;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_restart_exx_density(UnitCell& ucell)
{
#ifdef __EXX
    if (!this->exx_info_.info_global.cal_exx || this->inp_->td_stype != 2
        || !this->inp_->mdp.md_restart || this->inp_->init_wfc != "file"
        || this->restart_done || this->totstep != TD_info::estep_shift)
    {
        return;
    }
    // WFC_q belongs to the saved accepted endpoint. Rebuild its density before
    // the first EXX iteration; no preceding-process DM pointer exists here.
    const auto& saved_a = this->td_field_manager_->A_state_ha();
    this->td_p->set_A_prop(this->totstep, saved_a);
    this->weight_dm_rho(ucell, this->totstep, 0);
    this->pelec->pot->update_from_charge(&this->chr, &ucell);
    this->pelec->f_en.descf = this->pelec->cal_delta_escf();
    this->current_density_frame_.source_A_ha = saved_a;
    this->current_density_frame_.electronic_step = this->totstep;
    const auto frame = this->exx_density_frame();
    const auto& dmk = this->dmat.dm->get_dmk_vec();
    if (this->exx_info_.info_ri.real_number)
    {
        this->exx_nao.exd->capture_rt_density(dmk, frame);
    }
    else
    {
        this->exx_nao.exc->capture_rt_density(dmk, frame);
        if (ModuleRT::native_fixed_frame_restart(*this->inp_))
        {
            this->exx_nao.exc->read_native_endpoint(this->inp_->read_file_dir,
                ucell, this->kv, this->pv, frame);
        }
    }
#endif
}

#ifdef __MPI
template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::propose_zone(
    const UnitCell& cell, int step, int iteration, const module_rt::FixedSewingStep*)
{
    const int nk = this->kv.get_nks();
    if (this->zone_->feedback())
    {
        // The restricted full-spin operator assembles H(R) on the first k.
        // Leave the host cursor at the last k, as in the per-k path.
        this->p_hamilt->updateHk(0);
        if (nk > 1)
        {
            this->p_hamilt->updateHk(nk - 1);
        }
    }
    auto* ham = static_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    const auto* h = module_rt::complex_bank(ham->getHR());
    const auto* s = module_rt::complex_bank(ham->getSR());
    const auto* dm = this->dmat.dm->get_dmr_ptr(1);
    const module_rt::ZoneBanks banks{*h, *s, *dm};
    if (iteration == 1)
    {
        const auto source = this->accepted_source_version_;
        const auto& left_h = this->real_space_hs_history_.hamiltonian(0, step - 1, source);
        const auto& left_s = this->real_space_hs_history_.overlap(step - 1, source);
        const auto* old_h = module_rt::complex_bank(&left_h);
        const auto* old_s = module_rt::complex_bank(&left_s);
        const module_rt::ZonePhases fields{cell.a1, cell.a2, cell.a3, cell.lat0,
                                          td_field_manager_->A_prop_ha(), td_field_manager_->A_state_ha()};
        const auto* motion = this->use_td_moving_gauge ? this->td_mg_ : nullptr;
        const auto* left_field = this->inp_->init_vecpot_file ? nullptr : &td_field_manager_->A_left_ha();
        const module_rt::ZoneSetup setup{this->pv, this->kv.kvec_d, this->pelec->wg, fields,
            this->inp_->td_dt, &cell, motion, left_field, this->accepted_source_version_};
        this->zone_->begin(setup, banks, *this->psi_laststep, *old_h, *old_s);
    }
    this->zone_->propose(iteration, banks, this->psi[0], this->pelec->ekb);
}
#endif

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::weight_dm_rho(const UnitCell& ucell,
                                                const int electronic_step, const int iteration)
{
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
                                 timing_writer, "density", electronic_step, iteration);
    const int spin_channels = this->inp_->nspin == 2 ? 2 : 1;
    timing.set_workload(this->kv.kstars.size(), this->rt_unitary_map_.full_points.size(), spin_channels,
                        this->rt_unitary_map_.permitted_operations.size(), this->rt_identity_full_bz_);
    timing.phase("dmk_from_psi");
    // Calculate Eband energy
    elecstate::calEBand(this->pelec->ekb, this->pelec->wg, this->pelec->f_en);

    if (!initial_file_density_.empty() && iteration > 1)
    {
        // DMK and DMR still hold the first trial. Restore only rho, which
        // the mixer overwrites, and preserve dm_from_psi's k cursor.
        this->psi[0].fix_k(this->psi[0].get_nk() - 1);
        for (int is = 0; is < this->inp_->nspin; ++is)
        {
            const std::size_t offset = static_cast<std::size_t>(is) * this->chr.nrxx;
            std::copy_n(initial_file_density_.data() + offset, this->chr.nrxx, this->chr.rho[is]);
        }
        timing.finish();
        return;
    }

#ifdef __MPI
    std::ostream& zone_log = GlobalV::ofs_running;
    if (!this->zone_ || !this->zone_->provides_density())
#endif
    {
#ifdef __MPI
        if (!this->zone_ || !this->zone_->representative_dmk(electronic_step, iteration, this->pelec->wg,
                                                              this->psi[0], *this->dmat.dm, zone_log))
#endif
        {
            module_dm::dm_from_psi(&this->pv, this->pelec->wg, this->psi[0], *this->dmat.dm);
        }
        timing.phase("dmr_pipeline");
        const bool restored_density = module_rt::uses_restored_rt_density(
            this->inp_->td_kpoint_symmetry, this->inp_->td_fixed_sewing_frame);
        if (restored_density)
        {
            this->restore_trial_density(ucell, electronic_step, iteration);
        }
        else if (this->inp_->td_stype == 2)
        {
            std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
            for (const auto* matrix : this->dmat.dm->get_dmr_vec())
            {
                append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
            }
            this->dmat.dm->cal_dmr_td(state_phase, td_field_manager_->A_state_ha(), -1);
            if (this->inp_->nspin == 4 && this->inp_->dft_plus_u == 1
                && (this->inp_->scf_algorithm == "hg_it" || this->inp_->scf_algorithm == "hg_rt"))
            {
                DFTU_LCAO::refresh_spinor(*this->dftu_, *this->dmat.dm, ucell.nat, state_phase);
            }
        }
        else
        {
            this->dmat.dm->cal_dmr(-1);
        }
    }
#ifdef __MPI
    module_rt::ScalarTrial trial_view;
    if (this->zone_)
    {
        this->zone_->density(*this->dmat.dm, iteration, zone_log);
        if (this->zone_->has_spinor_density())
        {
            if (!this->dftu_->spinor_state)
            {
                this->dftu_->spinor_state = std::make_shared<DFTU_LCAO::SpinorState>(
                    *this->dmat.dm->get_dmr_ptr(1), ucell.nat);
            }
            this->zone_->spinor_density(this->dftu_->spinor_state->density, iteration, zone_log);
            if (this->zone_->provides_density())
            {
                this->dftu_->set_occmat_stale();
            }
        }
    }
#endif

    // get the real-space charge density, mohan add 2025-10-24
    timing.phase("dm2rho");
    LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr, this->inp_->nelec, ucell.omega, false);
    if (!initial_file_density_.empty())
    {
        for (int is = 0; is < this->inp_->nspin; ++is)
        {
            const std::size_t offset = static_cast<std::size_t>(is) * this->chr.nrxx;
            std::copy_n(this->chr.rho[is], this->chr.nrxx, initial_file_density_.data() + offset);
        }
    }
    timing.finish();
}

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::retain_trial_dmk() const
{
#ifdef __MPI
    // Only a propagated representative sweep returns columns before dm_from_psi.
    // Startup, native replay and diagnostic captures use the owning route.
    const bool reduced = this->zone_ && this->zone_->feedback() && !this->zone_->provides_density()
        && this->inp_->td_fixed_sewing_frame && !this->rt_identity_full_bz_
        && this->inp_->nspin == 1 && !this->inp_->td_sewing_diagnostics;
    if (!reduced)
    {
        return false;
    }
    const char* choice = execution_->retain.get();
    int retain = module_rt::zone_policy::selected(choice, "dmk", execution_->automatic);
    Parallel_Reduce::reduce_min(retain);
    return retain != 0;
#else
    return false;
#endif
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::restore_trial_density(const UnitCell& ucell,
                                                         const int electronic_step, const int iteration)
{
    ModuleBase::timer::start("RTRestore", "restore_trial_density");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTRestore", "restore_trial_density"); }
    } finish_timer;
    if (!this->rt_sewing_ || this->inp_->td_stype != 2
        || (!this->rt_identity_full_bz_ && !this->rt_trial_density_))
    {
        throw std::logic_error("Restricted RT density owners/gauge were not initialized");
    }
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
                                 timing_writer, "trial", electronic_step, iteration);
    const std::size_t full_points = this->rt_unitary_map_.full_points.size();
    const int channels = this->inp_->nspin == 2 ? 2 : 1;
    timing.set_workload(this->kv.kstars.size(), full_points, channels,
                        this->rt_unitary_map_.permitted_operations.size(), this->rt_identity_full_bz_);
    timing.set_source(this->trial_source_version_, this->rt_sewing_->get_sewing_generation());
    timing.phase("geometry_and_phase");
    // MD-block preparation restores density before the first interval is prepared.
    // Check the current crystal map before any return-lattice rounding/cache rebuild.
    this->validate_unitary_field_state(ucell);
    std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
    for (const auto* matrix : this->dmat.dm->get_dmr_vec())
    {
        append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
    }
    if (this->rt_identity_full_bz_)
    {
        // The hsolver already owns the complete full-BZ DMK for an identity
        // map.  Apply the endpoint hybrid-gauge fold directly to that owner;
        // routing it through UnitaryFullState would copy the same 4096-point
        // DMK into a second owner and immediately fold/import it back.
        if (this->trial_source_version_ == std::numeric_limits<unsigned long long>::max())
        {
            throw std::overflow_error("RT trial density source version exhausted");
        }
        const unsigned long long next_source_version = this->trial_source_version_ + 1;
        timing.set_source(next_source_version, this->rt_sewing_->get_sewing_generation());
        timing.phase("identity_dmr_direct");
        this->dmat.dm->cal_dmr_td(state_phase, td_field_manager_->A_state_ha(), -1);
        this->trial_source_version_ = next_source_version;
        timing.finish();
        return;
    }
    timing.phase("sewing_cache");
    if (!this->rt_identity_full_bz_)
    {
        this->rt_sewing_->cal_Ms_for_operations(this->kv, ucell, this->pv, this->inp_->nspin,
                                              this->rt_unitary_map_.permitted_operations);
    }
    timing.phase("layout_and_metadata");
    if (this->trial_source_version_ == std::numeric_limits<unsigned long long>::max())
    {
        throw std::overflow_error("RT trial density source version exhausted");
    }
    ModuleRT::UnitaryStateIdentity identity;
    identity.layer = ModuleRT::UnitaryStateLayer::Trial;
    identity.electronic_step = electronic_step;
    identity.scf_iteration = iteration;
    identity.source_version = this->trial_source_version_ + 1;
    identity.sewing_generation = this->rt_sewing_->get_sewing_generation();
    identity.time = electronic_step * this->inp_->td_dt;
    identity.a_ha = this->td_field_manager_->A_state_ha();
    timing.set_source(identity.source_version, identity.sewing_generation);
    const int representatives = this->kv.kstars.size();
    if (!this->rt_density_source_validator_)
    {
        this->rt_density_source_validator_.reset(new ModuleRT::UnitaryDensitySourceValidator);
    }
    this->rt_density_source_validator_->validate(this->pelec->wg, identity, representatives, channels,
        this->inp_->nbands, this->rt_sewing_->get_sewing_generation(), this->pv);
    ModuleSymmetry::RestorationWorkCounts work;
    const ModuleRT::UnitaryDmrWorkspace<double>::Source source{
        this->rt_unitary_map_, this->pelec->wg, this->dmat.dm->get_dmk_vec()};
    const typename ModuleRT::UnitaryDmrWorkspace<double>::MemberProducer produce =
        [&](const typename ModuleRT::UnitaryDmrWorkspace<double>::MemberConsumer& consume) {
            if (this->inp_->td_fixed_sewing_frame)
            {
                timing.phase("finite_a_snapshot");
                const auto snapshot = this->rt_sewing_->make_shg_sewing_snapshot(this->kv, ucell, this->pv,
                    this->inp_->nspin, this->rt_unitary_map_.permitted_operations, identity.a_ha,
                    electronic_step, ModuleSymmetry::SewingTimeLayer::Endpoint);
                timing.phase("restore_dm_dmr_stream");
                const bool batch = execution_->automatic
                    && module_rt::zone_policy::automatic_frame(*this->inp_);
                this->rt_sewing_->visit_shg_dm_blocks(this->kv, source.map,
                    source.dmk, this->pv, snapshot, identity.a_ha,
                    electronic_step, ModuleSymmetry::SewingTimeLayer::Endpoint, consume, work, batch);
            }
            else
            {
                timing.phase("restore_dm_dmr_stream");
                this->rt_sewing_->visit_unitary_dm_blocks(this->kv, this->rt_unitary_map_,
                    this->dmat.dm->get_dmk_vec(), this->pv, consume, work);
            }
        };
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    const auto& restored = this->retain_trial_dmk()
        ? this->rt_trial_density_->refresh_retained(identity, this->accepted_source_version_,
            source, this->pv, shape, state_phase, produce)
        : this->rt_trial_density_->refresh_stream(identity, source.map.full_points, channels,
            this->pv, shape, state_phase, produce);
    timing.set_phase_gemm_calls(0, 0);
    timing.phase("dmr_import");
    this->dmat.dm->import_dmr_values(restored, this->pv);
    this->trial_source_version_ = identity.source_version;
    timing.finish();
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::capture_accepted_state(const UnitCell& ucell,
    const int electronic_step, const int iteration, const bool accept_trial_dmr, const bool defer_endpoint)
{
    ModuleBase::timer::start("RTRestore", "capture_accepted_state");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTRestore", "capture_accepted_state"); }
    } finish_timer;
    if (!this->rt_sewing_ || !this->rt_full_grid_ || !this->psi || !this->rt_accepted_density_)
    {
        throw std::logic_error("Restricted accepted-state owners were not initialized");
    }
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
                                 timing_writer, "accepted", electronic_step, iteration);
    const std::size_t full_points = this->rt_unitary_map_.full_points.size();
    const int channels = this->inp_->nspin == 2 ? 2 : 1;
    const std::size_t restored_blocks = static_cast<std::size_t>(channels) * full_points;
    const std::size_t dm_gemm_calls = this->rt_identity_full_bz_ ? 0 : 2 * restored_blocks;
    const bool pack_coefficients = this->rt_identity_full_bz_ || !this->inp_->td_fixed_sewing_frame
        || this->inp_->td_sewing_diagnostics;
    const std::size_t wfc_gemm_calls = this->rt_identity_full_bz_ || !pack_coefficients ? 0 : restored_blocks;
    timing.set_workload(this->kv.kstars.size(), full_points, channels,
                        this->rt_unitary_map_.permitted_operations.size(), this->rt_identity_full_bz_);
    timing.set_source(this->accepted_source_version_, this->rt_sewing_->get_sewing_generation());
    timing.phase("geometry");
    this->validate_unitary_field_state(ucell);
    timing.phase("sewing_cache");
    if (!this->rt_identity_full_bz_)
    {
        this->rt_sewing_->cal_Ms_for_operations(this->kv, ucell, this->pv, this->inp_->nspin,
                                              this->rt_unitary_map_.permitted_operations);
    }
    timing.phase("layout_and_coefficient_pack");
    Parallel_2D coefficients;
    const int rows = this->pv.get_global_row_size();
    const int bands = this->inp_->nbands;
#ifdef __MPI
    const int block = this->pv.get_block_size();
    coefficients.set(rows, bands, block, this->pv.blacs_ctxt);
#else
    coefficients.set_serial(rows, bands);
#endif
    std::vector<std::vector<std::complex<double>>> representative_coefficients;
    if (pack_coefficients)
    {
        const int nks = this->kv.get_nks();
        representative_coefficients = ModuleRT::pack_unitary_psi(*this->psi, nks, this->pv, coefficients);
    }
    ModuleRT::UnitaryStateIdentity identity;
    identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    identity.electronic_step = electronic_step;
    identity.scf_iteration = iteration;
    identity.source_version = this->accepted_source_version_;
    identity.sewing_generation = this->rt_sewing_->get_sewing_generation();
    identity.time = electronic_step * this->inp_->td_dt;
    identity.a_ha = this->td_field_manager_->A_state_ha();
    timing.set_source(identity.source_version, identity.sewing_generation);
    timing.phase("phase_map");
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
    for (const auto* matrix : this->dmat.dm->get_dmr_vec())
    {
        append_state_phase(*matrix, ucell, identity.a_ha, phase);
    }
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    const bool take_stream = accept_trial_dmr && !pack_coefficients && this->retain_trial_dmk();
    bool reused_dmr = false;
    const auto restore = [&]() {
        if (take_stream)
        {
            timing.phase("accept_streamed_dmk");
            const ModuleRT::UnitaryDmrWorkspace<double>::Source source{
                this->rt_unitary_map_, this->pelec->wg, this->dmat.dm->get_dmk_vec()};
            auto retained = this->rt_accepted_density_->try_accept_retained(*this->rt_trial_density_,
                this->trial_source_version_, identity, source, this->pv, coefficients, shape, phase);
            if (retained)
            {
                reused_dmr = true;
                return std::move(*retained);
            }
        }
        if (this->rt_identity_full_bz_)
        {
            timing.phase("identity_state_copy");
            // Packing is local to this capture. Transfer it into the immutable
            // snapshot; the live solver Psi and DMK remain independent owners.
            return ModuleRT::restore_identity_full_state(this->kv,this->rt_unitary_map_,
                this->pelec->wg,std::move(representative_coefficients),this->dmat.dm->get_dmk_vec(),identity,this->pv,coefficients);
        }
        if (this->inp_->td_fixed_sewing_frame)
        {
            timing.phase("finite_a_snapshot");
            const auto snapshot = this->rt_sewing_->make_shg_sewing_snapshot(this->kv,ucell,this->pv,
                this->inp_->nspin,this->rt_unitary_map_.permitted_operations,identity.a_ha,
                electronic_step,ModuleSymmetry::SewingTimeLayer::Endpoint);
            timing.phase("restore_dm_wfc", dm_gemm_calls, wfc_gemm_calls);
            return ModuleRT::restore_shg_unitary_state(*this->rt_sewing_,this->kv,this->rt_unitary_map_,
                this->pelec->wg,representative_coefficients,this->dmat.dm->get_dmk_vec(),identity,this->pv,coefficients,
                snapshot, pack_coefficients);
        }
        timing.phase("restore_dm_wfc", dm_gemm_calls, wfc_gemm_calls);
        return ModuleRT::restore_static_unitary_state(*this->rt_sewing_,this->kv,this->rt_unitary_map_,
            this->pelec->wg,representative_coefficients,this->dmat.dm->get_dmk_vec(),identity,this->pv,coefficients);
    };
    auto state = restore();
    timing.set_phase_gemm_calls(state.restored_dm_gemm_calls(), state.restored_wfc_gemm_calls());
    std::unique_ptr<psi::Psi<std::complex<double>>> full_psi;
    if (pack_coefficients)
    {
        timing.phase("make_full_psi");
        full_psi = ModuleRT::make_unitary_psi(state, this->pv, coefficients);
    }
    timing.phase("dmr_accept_trial");
    // A failed source match requires recomputing both Q and DMR together.
    if (!take_stream && accept_trial_dmr && !this->rt_identity_full_bz_ && this->rt_trial_density_)
    {
        reused_dmr = this->rt_accepted_density_->try_accept_trial(*this->rt_trial_density_,
            this->trial_source_version_, state, this->pv, shape, phase);
    }
    if (!reused_dmr)
    {
        timing.phase("dmr_refresh");
        this->rt_accepted_density_->refresh(state, this->pv, shape, phase);
    }
    timing.phase("endpoint_fold");
    // Standard total current uses accepted Q and the arrival phase. Keep
    // chronological H(R), S(R) intact. Publishing a null provider retires
    // the previous generation, just as publishing a new provider does.
    std::unique_ptr<ModuleRT::UnitaryEndpointHamilt> endpoint;
    if (!defer_endpoint || !ModuleRT::can_defer_unitary_endpoint(
            state, *this->rt_full_grid_, this->pv, ucell, this->real_space_hs_history_))
    {
        endpoint = ModuleRT::fold_unitary_endpoint(state, *this->rt_full_grid_, this->pv,
                                                   ucell, this->real_space_hs_history_);
    }
    timing.phase("publish_and_retire");
    std::unique_ptr<ModuleRT::UnitaryFullState> snapshot(new ModuleRT::UnitaryFullState(std::move(state)));
    this->rt_full_psi_ = std::move(full_psi);
    this->rt_accepted_state_ = std::move(snapshot);
    this->rt_endpoint_hamilt_ = std::move(endpoint);
    if (this->inp_->td_sewing_diagnostics)
    {
        timing.phase("operator_audit_and_snapshots");
        this->audit_accepted_sewing_operators(ucell);
    }
    timing.finish();
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::audit_accepted_sewing_operators(const UnitCell& ucell)
{
    const auto& state = *this->rt_accepted_state_;
    const auto& identity = state.identity();
    this->rt_endpoint_hamilt_->require_source(state);
    std::vector<int> operations;
    int invalid = 0;
    try { operations=select_rt_field_operations(ucell,*this->inp_); }
    catch (const std::exception&) { invalid=1; }
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("Cannot select accepted sewing audit subgroup"); }
    const auto audit = ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        *this->rt_full_grid_,ucell,this->pv,this->inp_->nspin,operations,identity.a_ha,
        identity.electronic_step,ModuleSymmetry::SewingTimeLayer::Endpoint);
    const auto& lattice_field = this->real_space_hs_history_.lattice_field_ry();
    const auto e = (ucell.latvec.Inverse()*lattice_field)/(2.0*ucell.lat0);
    const int count = audit.full_points.size();
    const int channels = this->inp_->nspin == 2 ? 2 : 1;
    const std::size_t local_size = this->pv.get_local_size();
    std::vector<std::vector<std::complex<double>>> h(count*channels);
    std::vector<std::vector<std::complex<double>>> s(count*channels);
    // Newly constructed endpoint has active k=0. Restore that cursor even on
    // diagnostic failure; matrix values and propagation H/S are never changed.
    struct ResetEndpoint
    {
        ModuleRT::UnitaryEndpointHamilt* endpoint;
        ~ResetEndpoint() { endpoint->updateHk(0); }
    } reset_endpoint = {this->rt_endpoint_hamilt_.get()};
    for (int point=0; point<count*channels; ++point)
    {
        this->rt_endpoint_hamilt_->updateHk(point);
        hamilt::MatrixBlock<std::complex<double>> hb;
        hamilt::MatrixBlock<std::complex<double>> sb;
        this->rt_endpoint_hamilt_->matrix(hb,sb);
        if (local_size>0)
        {
            h[point].assign(hb.p,hb.p+local_size);
            s[point].assign(sb.p,sb.p+local_size);
        }
    }
    for (int spin=0; spin<channels; ++spin)
    {
        for (const auto& pair : audit.pairs)
        {
            const auto connection = module_rt::make_center_sewing_connection(
                ucell,this->pv,this->inp_->nspin,pair.operation,e);
            const int source = spin*count+pair.source;
            const int target = spin*count+pair.target;
            const auto& m = audit.snapshot.matrices[pair.source].at(pair.operation);
            const auto residual = module_rt::measure_sewing_operator_covariance(
                h[source],s[source],h[target],s[target],m,connection,this->pv);
            if (sewing_operator_diagnostics_.is_open())
            {
                const int nontrivial = pair.operation != 0;
                sewing_operator_diagnostics_ << std::setprecision(17)
                    << identity.electronic_step << '\t' << identity.scf_iteration << '\t' << identity.source_version
                    << '\t' << spin << '\t' << pair.source << '\t' << pair.target << '\t' << pair.operation
                    << '\t' << pair.reciprocal_shift.x << '\t' << pair.reciprocal_shift.y << '\t' << pair.reciprocal_shift.z
                    << '\t' << nontrivial << '\t' << identity.a_ha.x << '\t' << identity.a_ha.y << '\t' << identity.a_ha.z
                    << '\t' << e.x << '\t' << e.y << '\t' << e.z
                    << '\t' << residual.overlap_max << '\t' << residual.overlap_frobenius << '\t' << residual.overlap_relative
                    << '\t' << residual.generator_max << '\t' << residual.generator_frobenius << '\t' << residual.generator_relative
                    << '\t' << residual.unitary_max << '\n';
            }
        }
    }
    int write_failure = 0;
    if (sewing_operator_diagnostics_.is_open())
    {
        sewing_operator_diagnostics_.flush();
        write_failure = !sewing_operator_diagnostics_;
    }
    Parallel_Reduce::reduce_max(write_failure);
    if (write_failure) { throw std::runtime_error("Cannot write sewing operator diagnostics"); }
    Parallel_2D coefficients;
    const int rows = this->pv.get_global_row_size();
    const int bands = this->inp_->nbands;
#ifdef __MPI
    const int block = this->pv.get_block_size();
    coefficients.set(rows, bands, block, this->pv.blacs_ctxt);
#else
    coefficients.set_serial(rows, bands);
#endif
    int snapshot_failure = 0;
    try
    {
        ModuleRT::write_unitary_state_snapshot(accepted_snapshot_diagnostics_, state,
            this->pv, coefficients, h, s);
    }
    catch (const std::exception&) { snapshot_failure = 1; }
    Parallel_Reduce::reduce_max(snapshot_failure);
    if (snapshot_failure) { throw std::runtime_error("Cannot write accepted full-state diagnostics"); }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::write_scc_grid_metadata(const UnitCell& ucell)
{
    // cal_force_with_views passes pw_rho to the SCC kernel. Reject a diagnostic
    // layout ambiguity rather than silently treating a dense/smooth mesh as it.
    const auto& pw = *this->pw_rho;
    if (this->pelec->pot->get_rho_basis()!=this->pw_rho)
    { throw std::logic_error("SCC diagnostics require the actual potential/force mesh"); }
    ModuleRT::SccGridSnapshot grid;
    grid.dimensions = {{pw.nx,pw.ny,pw.nz}};
    grid.startz = pw.startz_current;
    grid.nplane = pw.nplane;
    grid.poolrank = pw.poolrank;
    grid.poolsize = pw.poolnproc;
    grid.nspin = this->inp_->nspin;
    grid.total_g = pw.npwtot;
    grid.ig0 = pw.ig_gge0;
    grid.gamma_only = pw.gamma_only;
    grid.tpiba = ucell.tpiba;
    for (int ig=0; ig<pw.npw; ++ig)
    {
        grid.gdirect.push_back({{pw.gdirect[ig].x,pw.gdirect[ig].y,pw.gdirect[ig].z}});
        grid.gcar.push_back({{pw.gcar[ig].x,pw.gcar[ig].y,pw.gcar[ig].z}});
        grid.gsquared.push_back(pw.gg_uniq[pw.ig2igg[ig]]);
    }
    for (int type=0; type<ucell.ntype; ++type)
    {
        const auto& atoms = ucell.atoms[type];
        const auto& pp = atoms.ncpp;
        ModuleRT::SccRadialSnapshot radial;
        radial.r.assign(pp.r.begin(),pp.r.begin()+pp.msh);
        radial.rab.assign(pp.rab.begin(),pp.rab.begin()+pp.msh);
        radial.rho_at.assign(pp.rho_at.begin(),pp.rho_at.begin()+pp.msh);
        grid.species.push_back(std::move(radial));
        for (int atom=0; atom<atoms.na; ++atom)
        {
            grid.atom_types.push_back(type);
            grid.tau.push_back({{atoms.tau[atom].x,atoms.tau[atom].y,atoms.tau[atom].z}});
        }
    }
    ModuleRT::write_scc_grid_snapshot(scc_vnew_diagnostics_,grid);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::validate_unitary_field_state(const UnitCell& ucell) const
{
    std::vector<ModuleBase::Vector3<double>> positions;
    std::vector<int> atom_types;
    for (int type = 0; type < ucell.ntype; ++type)
    {
        for (const auto& position : ucell.atoms[type].taud)
        {
            positions.push_back(position);
            atom_types.push_back(type);
        }
    }
    std::vector<std::vector<int>> atom_maps;
    for (int operation = 0; operation < ucell.symm.nrotk; ++operation)
    {
        std::vector<int> map(ucell.nat);
        for (int atom = 0; atom < ucell.nat; ++atom) { map[atom] = ucell.symm.get_rotated_atom(operation, atom); }
        atom_maps.push_back(map);
    }
    const std::vector<ModuleBase::Matrix3> operations(ucell.symm.gmatrix, ucell.symm.gmatrix + ucell.symm.nrotk);
    const std::vector<ModuleBase::Vector3<double>> translations(
        ucell.symm.gtrans, ucell.symm.gtrans + ucell.symm.nrotk);
    const std::vector<ModuleBase::Vector3<double>> fields = {this->td_field_manager_->A_state_ha(),
        this->td_field_manager_->A_prop_ha(), this->td_field_manager_->efield_ha()};
    bool fields_valid = true;
    if (this->inp_->td_fixed_sewing_frame)
    {
        for (const int operation : this->rt_unitary_map_.permitted_operations)
        {
            if (operation < 0 || operation >= static_cast<int>(operations.size()))
            {
                fields_valid = false;
                continue;
            }
            const auto rotation = ModuleSymmetry::FieldSymmetry::cartesian_rotation(operations[operation],ucell.latvec);
            for (const auto& field : fields)
            { fields_valid &= ModuleSymmetry::FieldSymmetry::preserves_field(rotation,field,this->inp_->symmetry_prec); }
        }
    }
    else
    {
        fields_valid = ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(operations,
            this->rt_unitary_map_.permitted_operations,ucell.latvec,positions,atom_maps,fields,this->inp_->symmetry_prec);
    }
    int invalid = positions.size() != static_cast<std::size_t>(ucell.nat)
        || !ModuleSymmetry::FieldSymmetry::valid_unitary_geometry(operations, translations,
            this->rt_unitary_map_.permitted_operations, ucell.latvec, positions,
            atom_types, atom_maps, this->inp_->symmetry_prec)
        || !fields_valid;
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("Actual RT geometry or A/E is incompatible with the selected unitary subgroup"); }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::cal_force(BaseCell& basecell, ModuleBase::matrix& force)
{
    this->cal_force_accepted(basecell, force, nullptr);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::cal_force_accepted(
    BaseCell& basecell, ModuleBase::matrix& force, ModuleBase::matrix* raw_force)
{
    ZoneBlasScope threads(execution_->automatic);
    int skip_edm = 0;
    if (this->inp_->td_stype == 2 && this->inp_->esolver_type == "tddft")
    {
        const char* option = execution_->skip_edm.get();
        skip_edm = module_rt::zone_policy::selected(option, "1",
            module_rt::zone_policy::unused_edm(this->inp_->nspin, this->inp_->cal_stress)
            && execution_->automatic) && !this->inp_->td_sewing_diagnostics;
        Parallel_Reduce::reduce_min(skip_edm);
    }
    if (!this->inp_->td_kpoint_symmetry && !this->inp_->td_fixed_sewing_frame)
    {
        if (this->inp_->cal_force && this->inp_->td_stype == 2 && this->totstep >= 0 && handoff_)
        {
            int missing_force_state = !handoff_->artifacts.dmk_matches(
                this->totstep, this->accepted_source_version_, true)
                || !this->psi || !handoff_->artifacts.psi_matches(
                    this->totstep, this->accepted_source_version_, true);
            Parallel_Reduce::reduce_max(missing_force_state);
            if (missing_force_state)
            {
                throw std::logic_error(
                    "Ordinary TD force requires synchronized accepted DMK/Psi at the current source version");
            }
        }
        // The ordinary CalEDM fallback calls dm_from_psi, leaving the cursor on the last k.
        if (skip_edm && (this->inp_->cal_force || this->inp_->cal_stress)
            && this->dmat.dm->edmk.empty() && this->psi->get_nk() > 0)
        {
            const int last_k = this->psi->get_nk() - 1;
            this->psi->fix_k(last_k);
        }
        ESolver_KS_LCAO<std::complex<double>, TR>::cal_force(basecell, force);
        return;
    }
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    const bool no_force_onsite_dftu = ModuleRT::fixed_frame_onsite_dftu_supported(*this->inp_);
    const bool no_force_hse = this->exx_info_.info_global.cal_exx
        && !this->inp_->cal_force && !this->inp_->mdp.dump_force;
    if ((no_force_hse || no_force_onsite_dftu) && module_rt::fixed_sewing_atoms_are_frozen(ucell))
    {
        // The MD driver requests a force buffer even when every ion is frozen.
        // No physical force is calculated or output in this restricted branch.
        force.create(ucell.nat, 3);
        if (this->pv.get_coord_row() == 0 && this->pv.get_coord_col() == 0)
        {
            const char* message = no_force_hse ? "RT_HSE_FORCES disabled: fixed ions; EXX force is unavailable"
                                               : "RT_DFTU_FORCES disabled: fixed ions";
            std::cout << message << std::endl;
        }
        return;
    }
    if (this->inp_->cal_stress || this->exx_info_.info_global.cal_exx)
    {
        throw std::logic_error("Restricted stress/HSE force consumers have not been validated");
    }
    if (!this->rt_accepted_state_ || !this->rt_full_grid_
        || !this->rt_accepted_density_ || !this->rt_endpoint_hamilt_
        || this->rt_accepted_state_->identity().electronic_step != this->totstep
        || this->rt_accepted_state_->identity().source_version != this->accepted_source_version_
        || this->rt_accepted_density_->identity().source_version != this->accepted_source_version_)
    {
        throw std::logic_error("Total force requires the current accepted full-grid views");
    }
    this->rt_accepted_state_->require_accepted();
    this->rt_endpoint_hamilt_->require_source(*this->rt_accepted_state_);
    const auto& accepted_a = this->rt_accepted_state_->identity().a_ha;
    if (accepted_a.x != TD_info::A_prop_ha.x || accepted_a.y != TD_info::A_prop_ha.y
        || accepted_a.z != TD_info::A_prop_ha.z)
    {
        throw std::logic_error("Total-force phase does not match the accepted endpoint");
    }
    const int channels = this->inp_->nspin == 2 ? 2 : 1;
    const int nk = this->rt_accepted_state_->full_points().size();
    module_dm::Setup_DM<std::complex<double>> full_density;
    full_density.dm = new module_dm::DensityMatrix<std::complex<double>, double>(
        &this->pv, channels, this->rt_accepted_state_->full_points(), nk, this->inp_->nspin);
    full_density.dm->get_dmk_vec() = this->rt_accepted_state_->dmk();
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    full_density.dm->init_dmr(shape);
    const auto& accepted_density = this->rt_accepted_density_->accepted_values(
        this->rt_accepted_state_->identity());
    full_density.dm->import_dmr_values(accepted_density, this->pv);
    if (skip_edm)
    {
        // The full-grid EDM loop only advances the endpoint cursor, never the full Psi.
        const int last_k = this->rt_full_grid_->get_nks() - 1;
        this->rt_endpoint_hamilt_->updateHk(last_k);
    }
    else
    {
        module_dm::edm_tddft(this->pv, full_density, *this->rt_full_grid_, this->rt_endpoint_hamilt_.get());
    }
    if (this->inp_->td_sewing_diagnostics)
    {
        std::vector<const std::complex<double>*> energy_density;
        int snapshot_failure = 0;
        const std::size_t local_size = this->pv.get_local_size();
        for (const auto& matrix : full_density.dm->edmk)
        {
            const std::size_t size = static_cast<std::size_t>(matrix.nr)*matrix.nc;
            if (size != local_size) { snapshot_failure = 1; }
            energy_density.push_back(matrix.c);
        }
        Parallel_Reduce::reduce_max(snapshot_failure);
        if (snapshot_failure) { throw std::runtime_error("Consumer EDMK diagnostic shape mismatch"); }
        try
        {
            ModuleRT::write_unitary_edmk_snapshot(accepted_snapshot_diagnostics_,
                *this->rt_accepted_state_, this->pv, energy_density);
        }
        catch (const std::exception&) { snapshot_failure = 1; }
        Parallel_Reduce::reduce_max(snapshot_failure);
        if (snapshot_failure) { throw std::runtime_error("Cannot write consumer EDMK diagnostics"); }
    }
    ModuleSymmetry::Symmetry* no_crystal_averaging = nullptr;
    LCAOForceObserver observer;
    module_rt::OverlapForceObserver overlap_observer;
    int force_audit_failure = 0;
    if (this->inp_->td_sewing_diagnostics)
    {
        try
        {
            if (!this->pelec->vnew_exist || this->pelec->vnew.nc!=this->pw_rho->nrxx)
            { throw std::logic_error("Missing consumer SCC increment or mismatched force grid"); }
            ModuleRT::write_scc_consumer_snapshot(scc_vnew_diagnostics_,
                this->rt_accepted_state_->identity(),this->pelec->vnew);
        }
        catch (const std::exception&) { force_audit_failure=1; }
        Parallel_Reduce::reduce_max(force_audit_failure);
        if (force_audit_failure) { throw std::runtime_error("Cannot write consumer SCC diagnostics"); }
        const auto force_identity = this->rt_accepted_state_->identity();
        overlap_observer = [this, force_identity, &ucell](const module_rt::OverlapForceView& view) {
            if (view.direction != 2) { return; }
            module_rt::write_overlap_force_snapshot(overlap_force_diagnostics_, force_identity, ucell.nat, view);
            if (view.ik+1 == view.nks)
            {
                overlap_force_diagnostics_.flush();
                if (!overlap_force_diagnostics_)
                { throw std::runtime_error("Cannot flush overlap-force diagnostics"); }
            }
        };
        observer = [&](const LCAOForceParts& parts, const ModuleBase::matrix& raw) {
            try
            {
                const auto& id = this->rt_accepted_state_->identity();
                const std::pair<const char*,const ModuleBase::matrix*> terms[] = {
                    {"overlap",&parts.foverlap}, {"tvnl_dphi",&parts.ftvnl_dphi},
                    {"vnl_dbeta",&parts.fvnl_dbeta}, {"vl_dphi",&parts.fvl_dphi},
                    {"vl_dvl",&parts.fvl_dvl}, {"ewald",&parts.fewalds},
                    {"nlcc",&parts.fcc}, {"scc",&parts.fscc}, {"hybrid_pulay",&parts.fpothybrid},
                    {"deepks",&parts.fvnl_dalpha}, {"u",&parts.force_u},
                    {"dspin",&parts.force_dspin}, {"exx",&parts.force_exx},
                    {"vdw",&parts.force_vdw}, {"efield",&parts.fefield},
                    {"efield_tddft",&parts.fefield_tddft}, {"gate",&parts.fgate},
                    {"solvent",&parts.fsol}, {"raw_total",&raw}};
                for (const auto& term : terms)
                {
                    const auto& values = *term.second;
                    if (values.nr == 0 && values.nc == 0) { continue; }
                    if (values.nr != ucell.nat || values.nc != 3)
                    { throw std::invalid_argument("Raw force audit term shape mismatch"); }
                    for (int atom = 0; atom < values.nr; ++atom)
                    {
                        accepted_force_diagnostics_ << std::scientific << std::setprecision(17)
                            << id.electronic_step << '\t' << id.scf_iteration << '\t' << id.source_version
                            << '\t' << id.sewing_generation << '\t' << id.time
                            << '\t' << id.a_ha.x << '\t' << id.a_ha.y << '\t' << id.a_ha.z
                            << '\t' << term.first << '\t' << atom
                            << '\t' << values(atom,0) << '\t' << values(atom,1) << '\t' << values(atom,2) << '\n';
                    }
                }
                accepted_force_diagnostics_.flush();
                if (!accepted_force_diagnostics_) { force_audit_failure = 1; }
            }
            catch (const std::exception&) { force_audit_failure = 1; }
        };
    }
    const auto combined_observer = ModuleRT::response_force_observer(raw_force, observer);
    const auto* full_psi = &this->accepted_full_psi(ucell);
    hamilt::Hamilt<std::complex<double>>* force_endpoint = this->rt_endpoint_hamilt_.get();
#ifdef __MPI
    const auto& full_weights = this->rt_accepted_state_->weights();
    module_rt::EndpointForceView view(*this->rt_endpoint_hamilt_, *full_psi, full_weights);
    if (this->inp_->td_fixed_sewing_frame && this->inp_->td_stype == 2 && this->inp_->nspin == 1
        && this->inp_->device == "cpu" && !this->inp_->td_sewing_diagnostics
        && view.enabled(this->pv, *this->rt_full_grid_))
    {
        force_endpoint = &view;
    }
#endif
    this->cal_force_with_views(basecell, force, full_density, full_psi,
        *this->rt_full_grid_, force_endpoint, no_crystal_averaging, combined_observer, overlap_observer);
    Parallel_Reduce::reduce_max(force_audit_failure);
    if (force_audit_failure) { throw std::runtime_error("Cannot write raw RT force diagnostics"); }
}

template <typename TR, typename Device>
const psi::Psi<std::complex<double>>& ESolver_KS_LCAO_TDDFT<TR, Device>::accepted_full_psi(
    const UnitCell& ucell)
{
    if (this->rt_full_psi_) { return *this->rt_full_psi_; }
    if (!this->rt_accepted_state_ || !this->psi_laststep || !this->rt_sewing_
        || !this->inp_->td_fixed_sewing_frame || this->rt_identity_full_bz_)
    {
        throw std::logic_error("No accepted representatives for full-grid wavefunction restoration");
    }
    const auto& identity = this->rt_accepted_state_->identity();
    const auto& current_a = this->td_field_manager_->A_state_ha();
    if (identity.electronic_step != this->totstep
        || identity.source_version != this->accepted_source_version_
        || identity.sewing_generation != this->rt_sewing_->get_sewing_generation()
        || !this->real_space_hs_history_.ready()
        || identity.electronic_step != this->real_space_hs_history_.electronic_step()
        || identity.source_version != this->real_space_hs_history_.source_version()
        || identity.a_ha.x != current_a.x || identity.a_ha.y != current_a.y || identity.a_ha.z != current_a.z)
    {
        throw std::logic_error("Full-grid wavefunction restoration requires the current accepted endpoint");
    }
    const bool timing_writer = sewing_timing_diagnostics_.is_open();
    ModuleRT::SewingTiming timing(this->inp_->td_sewing_timing, sewing_timing_diagnostics_, this->pv,
        timing_writer, "accepted_wfc", identity.electronic_step, identity.scf_iteration);
    timing.set_source(identity.source_version, identity.sewing_generation);
    timing.phase("restore_on_demand");
    Parallel_2D coefficients;
    const int rows = this->pv.get_global_row_size();
    const int bands = this->inp_->nbands;
#ifdef __MPI
    const int block = this->pv.get_block_size();
    coefficients.set(rows, bands, block, this->pv.blacs_ctxt);
#else
    coefficients.set_serial(rows, bands);
#endif
    const auto layer = ModuleSymmetry::SewingTimeLayer::Endpoint;
    const auto snapshot = this->rt_sewing_->make_shg_sewing_snapshot(this->kv, ucell, this->pv,
        this->inp_->nspin, this->rt_unitary_map_.permitted_operations, identity.a_ha,
        identity.electronic_step, layer);
    this->rt_full_psi_ = ModuleRT::restore_shg_accepted_psi(*this->rt_accepted_state_, *this->rt_sewing_,
        this->kv, this->rt_unitary_map_, *this->psi_laststep, this->pv, coefficients, snapshot);
    timing.finish();
    return *this->rt_full_psi_;
}

template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_GPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace ModuleESolver
