#include "esolver_ks_lcao_tddft.h"

#include <cmath>
#include <algorithm>
#include <array>
#include <complex>
#include <map>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <type_traits>
#include <string>
#include <utility>

#include "source_base/constants.h"
#include "source_lcao/module_rt/boundary_fix.h"

//----------------IO-----------------
#include "source_base/global_variable.h"
#include "source_io/module_ctrl/ctrl_output_td.h"
#include "source_io/module_current/td_current_io.h"
#include "source_io/module_efield/td_efield_io.h"
#include "source_io/module_efield/td_vector_pot_io.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_unk/berryphase.h"
//------LCAO HSolver ElecState-------
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/chg_atomic.h"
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
#include "source_lcao/module_rt/actual_map_defect_parallel.h"
#include "source_lcao/module_rt/output_density_h_probe.h"
#include "source_lcao/module_rt/shg_compensation_runtime.h"
#ifdef __MPI
#include "source_lcao/module_rt/pt_compensation_runtime.h"
#endif
#include "source_lcao/module_rt/image_transport.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_lcao/module_rt/store_hs_matrix.h"
#include "source_lcao/rho_tau_lcao.h"
#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif

namespace ModuleESolver
{
namespace
{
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
    this->classname = "ESolver_rtTDDFT";
    this->basisname = "LCAO";
}

template <typename TR, typename Device>
ESolver_KS::DensityStage ESolver_KS_LCAO_TDDFT<TR, Device>::density_stage(const int istep, const int iter) const
{
    if (this->inp_->td_endpoint_predictor && istep > 0 && iter == 1)
    {
        return ESolver_KS::DensityStage::predictor;
    }
    return ESolver_KS::DensityStage::standard;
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
    this->fixed_occupied_set_.reset();
    this->totstep = -1;
    this->restart_done = false;
    this->current_density_frame_ = ExxDensityFrame();
    this->occupied_orth_diagnostics_.close();
    this->occupied_orth_diagnostics_.clear();
    this->h_closure_diagnostics_.close();
    this->h_closure_diagnostics_.clear();
    this->output_h_probe_.reset();
    this->shg_compensation_.reset();
#ifdef __MPI
    this->pt_compensation_.reset();
#else
    if (inp.td_pt_compensation)
    {
        throw std::invalid_argument("PT compensation requires the CPU MPI/BLACS backend");
    }
#endif
    this->shg_compensation_output_.close();
    this->shg_compensation_output_.clear();
    if (inp.td_quasistatic_compensation)
    {
        if (this->accepted_source_version_ == std::numeric_limits<unsigned long long>::max())
        {
            throw std::overflow_error("sHG compensation frame version exhausted");
        }
        this->shg_compensation_frame_epoch_ = this->accepted_source_version_ + 1;
    }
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
    this->scf_trial_h_.reset();
    this->h_closure_iteration_version_ = 0;
    this->rt_trial_density_.reset();
    this->rt_sewing_.reset();
    this->rt_full_grid_.reset();
    this->rt_accepted_state_.reset();
    this->rt_full_psi_.reset();
    this->rt_berry_.reset();
    this->rt_berry_output_.close();
    this->rt_berry_output_.clear();
    this->rt_accepted_density_.reset();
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

    // Build the shared field state before the base ESolver registers potential
    // components. Both propagation gauges and the length-gauge potential must
    // observe the same electronic-step counter.
    td_field_manager_ = elecstate::create_td_field_manager(inp);
    if (inp.init_vecpot_file)
    {
        const std::vector<ModuleBase::Vector3<double>> samples = ModuleIO::read_td_vector_pot("");
        td_field_manager_->set_A_samples(samples);
    }
    if (inp.mdp.md_restart)
    {
        td_field_manager_->read_restart(PARAM.globalv.global_readin_dir);
    }
    const bool is_world_root = GlobalV::MY_RANK == 0;
    const std::string& output_dir = PARAM.globalv.global_out_dir;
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
    if (inp.td_endpoint_predictor)
    {
        int rejected = this->exx_info_.info_global.cal_exx || !XC_Functional::is_builtin_pbe()
            || !std::is_same<Device,base_device::DEVICE_CPU>::value;
        Parallel_Reduce::reduce_max(rejected);
        if (rejected)
        {
            throw std::invalid_argument("td_endpoint_predictor requires the CPU builtin-PBE backend without EXX");
        }
    }
    if (inp.td_kpoint_symmetry)
    {
        const char* rejection = ModuleRT::unitary_consumer_rejection(inp, this->exx_info_.info_global.cal_exx);
        int rejected = rejection != nullptr;
        Parallel_Reduce::reduce_max(rejected);
        if (rejected)
        {
            const char* reason = rejection ? rejection : "Restricted consumer support differs across ranks";
            throw std::invalid_argument(reason);
        }
        this->rt_sewing_.reset(new ModuleSymmetry::Symmetry_rotation_k());
        this->rt_trial_density_.reset(new ModuleRT::UnitaryDmrWorkspace<double>(ModuleRT::UnitaryStateLayer::Trial));
        this->rt_accepted_density_.reset(new ModuleRT::UnitaryDmrWorkspace<double>(ModuleRT::UnitaryStateLayer::Accepted));
    }
    this->pelec->pot->set_td_field_manager(td_field_manager_);

    if (inp.td_orthonormalize_diagnostics && !inp.td_orthonormalize)
    {
        throw std::invalid_argument("td_orthonormalize_diagnostics requires td_orthonormalize");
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

    if (inp.td_quasistatic_compensation)
    {
#ifndef __MPI
        throw std::invalid_argument("sHG compensation requires the CPU MPI/BLACS backend");
#endif
        module_rt::OutputDensityHProbeOptions options;
        options.measurement_enabled = true;
        options.write_diagnostics = inp.td_h_closure_diagnostics;
        options.require_supported = true;
        this->output_h_probe_ = module_rt::OutputDensityHProbe::create_collective(
            inp, ucell, this->exx_info_.info_global.cal_exx, is_world_root, output_dir, options);
        int failed = 0;
        try
        {
            if (is_world_root)
            {
                shg_compensation_output_.open(output_dir + "td_compensation.tsv", std::ios::out | std::ios::trunc);
                shg_compensation_output_ << "# exploratory measured closure; no certified H/derivative error bounds\n"
                    << "# GS0/raw1/raw2 then active3; global order not claimed\n"
                    << "# active inner solver: SafeguardedAnderson; CN backend: DenseReference\n"
                    << "# Counts cover returned compensated inner calls, including unaccepted SCF trials; "
                    << "raw warmup and fatal/unreturned work are excluded. Counts are not total wall time.\n"
                    << "# sum_k counts are local sums of grid-broadcast reports, without an MPI-rank sum; "
                    << "root_cholesky_checks counts three frame-SPD checks per returned call.\n"
                    << "step\titer\tmode\taccepted\thistory\tsource_version\tframe_epoch"
                    << "\th_closure\th_closure_limit\terror_bounds_available"
                    << "\tmax_inner_iterations\tmax_inner_closure\tmax_endpoint_gram"
                    << "\tmax_cn_backward_error\treported_k_count"
                    << "\tsum_k_map_evaluations\tsum_k_svd_factorizations"
                    << "\tsum_k_full_cn_factorizations\tsum_k_small_factorizations"
                    << "\tsum_k_root_cholesky_checks\tsum_k_anderson_attempts"
                    << "\tsum_k_anderson_accepted\tsum_k_anderson_rejected"
                    << "\tsum_k_history_resets\tsum_k_damping_backtracks"
                    << "\tsum_k_fallback_steps\tsum_k_fresh_closure_failures"
                    << "\tmin_correction_scale_used\tmax_correction_retries\n";
                shg_compensation_output_.flush();
                failed = !shg_compensation_output_;
            }
        }
        catch (...) { failed = 1; }
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Cannot open td_compensation.tsv"); }
    }
    else if (inp.td_h_closure_diagnostics)
    {
        this->output_h_probe_.reset(new module_rt::OutputDensityHProbe(
            inp, ucell, this->exx_info_.info_global.cal_exx, is_world_root, output_dir));
    }
    if (inp.td_h_closure_diagnostics)
    {
        int open_failure = 0;
        if (is_world_root)
        {
            const std::string path = output_dir + "td_h_closure_diagnostics.tsv";
            const auto mode = std::ios::out | (inp.mdp.md_restart ? std::ios::app : std::ios::trunc);
            h_closure_diagnostics_.open(path, mode);
            open_failure = !h_closure_diagnostics_;
            if (!open_failure && (!inp.mdp.md_restart || h_closure_diagnostics_.tellp() == std::streampos(0)))
            {
                h_closure_diagnostics_ << "electronic_step\tscf_iteration\tconverged\titeration_version\tsquared_difference\tsquared_reference\tnormalized_residual\n";
                h_closure_diagnostics_.flush();
                open_failure = !h_closure_diagnostics_;
            }
        }
        Parallel_Reduce::reduce_all(open_failure);
        if (open_failure)
        {
            throw std::runtime_error("Failed to open td_h_closure_diagnostics.tsv");
        }
    }

    const int restart_step = inp.mdp.md_restart ? td_field_manager_->current_step() : 0;
    td_p = new TD_info(&ucell, this->pv, this->orb_, restart_step);
    TD_info::td_vel_op = td_p;
    totstep += TD_info::estep_shift;

    if (this->inp_->init_wfc == "file")
    {
        if (!ModuleIO::read_wfc_nao(PARAM.globalv.global_readin_dir,
                                    this->pv,
                                    *(this->psi),
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    this->inp_->nspin,
                                    this->inp_->init_wfc_file_format == "binary",
                                    0,
                                    TD_info::estep_shift))
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT", "Read electronic wavefunction from file failed!");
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
void ESolver_KS_LCAO_TDDFT<TR, Device>::runner(BaseCell& basecell, const int istep)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO_TDDFT", "runner");
    ModuleBase::timer::start(this->classname, "runner");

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
    if (this->inp_->td_kpoint_symmetry)
    {
        // Full-crystal averaging would remove the field response at every MD
        // block. The restored subgroup density is already the physical source.
        this->before_scf_with_density_symmetry(ucell, istep, nullptr);
    }
    else { this->before_scf(ucell, istep); }
    if (this->inp_->berry_phase)
    {
        if (this->inp_->td_kpoint_symmetry && !this->rt_full_grid_)
        {
            throw std::logic_error("Restricted Berry grid was not initialized");
        }
        const K_Vectors& berry_grid = this->inp_->td_kpoint_symmetry ? *this->rt_full_grid_ : this->kv;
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
    td_p->calculate_grad_overlap(this->pv, ucell, this->gd, this->orb_.cutoffs(), this->two_center_bundle_.overlap_orb.get());
    // Initialize the moving spatial gauge
    if (use_td_moving_gauge && this->td_mg_ == nullptr)
    {
        this->td_mg_ = new module_rt::TD_MovingGauge();
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->init_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (this->inp_->td_kpoint_symmetry)
    {
        const int density_step = std::max(this->totstep, 0);
        const int preparation_iteration = 0;
        this->restore_trial_density(ucell, density_step, preparation_iteration);
    }
    else if (this->inp_->td_stype == 2)
    {
        std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
        for (const auto* matrix : this->dmat.dm->get_dmr_vec())
        {
            append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
        }
        this->dmat.dm->cal_dmr_td(state_phase, td_field_manager_->A_state_ha(), -1);
    }
    else
    {
        this->dmat.dm->cal_dmr(-1);
    }
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "INIT SCF");

    // Initialize velocity operator for current calculation
    if (this->inp_->td_stype != 1 && TD_info::out_current == 1)
    {
        // initialize the velocity operator
        velocity_mat = new Velocity_op<TR>(&ucell, &(this->gd), &this->pv, this->orb_, this->two_center_bundle_.overlap_orb.get());
        // calculate velocity operator
        velocity_mat->calculate_grad_term();
        velocity_mat->calculate_vcomm_r();
    }
    int estep_max = (istep == 0 && !this->inp_->mdp.md_restart) ? 1 : this->inp_->estep_per_md;
    // mohan change md_nstep from 0 to 1, 2026-01-04
    if (this->inp_->mdp.md_nstep == 1)
    {
        estep_max = this->inp_->estep_per_md + 1;
    }

    // Reset laststep matrix and wfc, if any atom cross the boundary
    // Apply a phase correction to H, S, and psi to keep consistency when atoms cross periodic boundaries
    const size_t len_hs_ik = use_tensor && use_lapack ? PARAM.globalv.nlocal * PARAM.globalv.nlocal : this->pv.nloc;
    if (this->inp_->td_stype != 2)
    {
        module_rt::reset_matrix_boundary(ucell, this->kv, &(this->pv), this->Hk_laststep,
                                         this->Sk_laststep, this->psi_laststep, len_hs_ik);
    }

    for (int estep = 0; estep < estep_max; estep++)
    {
        // calculate total time step
        this->totstep++;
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
            if (this->inp_->td_kpoint_symmetry) { this->validate_unitary_field_state(ucell); }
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

        if (estep != 0)
        {
            this->CE.update_all_dis(ucell);
            const module_charge::AtomicRhoCfg atomic_rho_cfg_tddft{PARAM.inp.nelec,
                                                                   PARAM.inp.test_charge,
                                                                   PARAM.globalv.domag,
                                                                   PARAM.globalv.domag_z,
                                                                   GlobalV::ofs_warning};
            this->CE.extrapolate_charge(&this->Pgrid,
                                        ucell,
                                        &this->chr,
                                        *this->pw_rhod,
                                        &this->sf,
                                        GlobalV::ofs_running,
                                        GlobalV::ofs_warning,
                                        atomic_rho_cfg_tddft,
                                        PARAM.globalv.has_float_data);
            this->exx_nao.before_scf(ucell, this->kv, this->orb_, this->p_chgmix, totstep, *this->inp_, this->exx_info_);
            elecstate::init_scf(ucell,
                                this->Pgrid,
                                this->sf.strucFac,
                                this->locpp.numeric,
                                istep,
                                PARAM.globalv.global_out_dir,
                                *this->inp_,
                                this->pelec);

            if (totstep <= this->inp_->td_tend + 1)
            {
                TD_info::evolve_once = true;
            }
        }
        //----------------------------------------------------------------
        // 2) SCF iterations
        //----------------------------------------------------------------
        bool conv_esolver = false;
        this->niter = this->maxniter;
        this->diag_ethr = this->inp_->pw_diag_thr;
        for (int iter = 1; iter <= this->maxniter; ++iter)
        {
            ModuleIO::write_head_td(GlobalV::ofs_running, istep, totstep, iter, this->basisname);

            // 3) Initialization of SCF iterations
            this->iter_init(ucell, totstep, iter); // From ESolver_KS_LCAO

            // 4) Use Hamiltonian to obtain charge density
            this->hamilt2rho(ucell, totstep, iter, this->diag_ethr); // From ESolver_KS

            // 5) Finish SCF iterations
            this->iter_finish(ucell, totstep, estep, estep_max, iter, conv_esolver);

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
        } // end SCF iterations

        //----------------------------------------------------------------
        // 7) after_scf
        //----------------------------------------------------------------
        if (this->inp_->td_kpoint_symmetry)
        {
            // Also cover a loop that produced no accepted iteration.
            ModuleRT::require_unitary_scf_progress(conv_esolver, false, this->maxniter, this->maxniter, this->pv);
        }
        if (this->inp_->td_pt_compensation)
        {
#ifdef __MPI
            int failed = !this->pt_compensation_;
            Parallel_Reduce::reduce_max(failed);
            if (failed) { throw std::runtime_error("PT propagation has no accepted runtime owner"); }
            this->pt_compensation_->require_accepted_step(totstep);
#else
            throw std::invalid_argument("PT compensation requires the CPU MPI/BLACS backend");
#endif
        }
        this->after_scf(ucell, totstep, conv_esolver);
        if (this->inp_->out_freq_td > 0 && totstep % this->inp_->out_freq_td == 0 && GlobalV::MY_RANK == 0)
        {
            td_field_manager_->write_restart(PARAM.globalv.global_out_dir);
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

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr)
{
    std::ofstream& propagation_output = GlobalV::ofs_running;
    if (this->density_stage(istep,iter) == ESolver_KS::DensityStage::predictor)
    {
        propagation_output << "TD_ENDPOINT_PREDICTOR step=" << istep << " iter=" << iter
            << " stage=unmixed_endpoint mandatory_corrector=1\n";
    }
    if (this->output_h_probe_)
    {
        this->output_h_probe_->capture(this->pelec->pot->get_eff_v(), this->gint_info_.get(), istep, iter);
    }
    const bool compensation = this->inp_->td_quasistatic_compensation;
    const bool active_compensation = compensation && istep >= 3;
    module_rt::ShgCompensationRuntimeIteration compensation_iteration;
    if (compensation)
    {
        int failed = 0;
        try
        {
            if (!td_field_manager_ || td_field_manager_->current_step() != istep
                || use_td_moving_gauge || use_tensor || use_lapack || ucell.cell_parameter_updated
                || this->inp_->init_vecpot_file || this->inp_->init_wfc == "file" || this->inp_->mdp.md_restart
                || this->accepted_source_version_ == std::numeric_limits<unsigned long long>::max())
            {
                throw std::invalid_argument("Unsupported sHG compensation frame or electronic clock");
            }
            auto& stamp = compensation_iteration.stamp;
            stamp.electronic_step = istep;
            stamp.source_version = this->accepted_source_version_ + 1;
            stamp.frame_epoch = this->shg_compensation_frame_epoch_;
            stamp.timestep = td_field_manager_->dt_ha();
            stamp.time = istep * stamp.timestep;
            stamp.identity = {this->pv.get_global_row_size(), this->inp_->nbands, this->kv.get_nks(),
                              this->inp_->nspin, this->inp_->propagator, this->inp_->td_stype};
            compensation_iteration.scf_iteration = iter;
            compensation_iteration.timestep_fs = this->inp_->td_dt;
            compensation_iteration.endpoint_field_ha = td_field_manager_->efield_ha();
            compensation_iteration.a_left_ha = td_field_manager_->A_left_ha();
            compensation_iteration.a_right_ha = td_field_manager_->A_right_ha();
            if (active_compensation)
            {
                auto& midpoint = compensation_iteration.midpoint;
                midpoint.time_ha = stamp.time - 0.5 * stamp.timestep;
                elecstate::TDElectricFieldVectorJet field;
                const bool has_field = td_field_manager_->electric_field_jet_at_time(midpoint.time_ha, field);
                const bool has_potential = td_field_manager_->vector_potential_at_time(
                    midpoint.time_ha, midpoint.vector_potential);
                if (!has_field || !has_potential)
                {
                    throw std::invalid_argument("sHG compensation requires a smooth supported analytic field interval");
                }
                midpoint.electric_field = field.value_ha;
                midpoint.field_derivative = field.first_derivative_ha_per_au_time;
                midpoint.field_second_derivative = field.second_derivative_ha_per_au_time2;
            }
        }
        catch (...) { failed = 1; }
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Cannot prepare the physical sHG compensation iteration"); }
    }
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
    if (this->inp_->td_pt_compensation)
    {
#ifdef __MPI
        auto* actual_hamiltonian = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>,double>*>(this->p_hamilt);
        int failed = actual_hamiltonian == nullptr || !this->td_field_manager_ || !this->psi
            || !this->pelec || !this->pelec->pot || use_tensor || use_lapack || use_td_moving_gauge
            || !std::is_same<Device,base_device::DEVICE_CPU>::value
            || this->accepted_source_version_ == std::numeric_limits<unsigned long long>::max();
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Unsupported actual PT compensation caller dependencies"); }
        if (!this->pt_compensation_)
        {
            module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
            if (this->inp_->td_pt_evaluation == "model")
            {
                settings.evaluation = module_rt::PtCompensationEvaluation::AuditedModel;
            }
            else if (this->inp_->td_pt_evaluation == "single_stage")
            {
                settings.evaluation = module_rt::PtCompensationEvaluation::SingleStage;
            }
            else if (this->inp_->td_pt_evaluation == "interaction_picture")
            {
                settings.evaluation = module_rt::PtCompensationEvaluation::InteractionPicture;
            }
            else if (this->inp_->td_pt_evaluation == "interaction_lobatto")
            {
                settings.evaluation = module_rt::PtCompensationEvaluation::InteractionLobatto;
            }
            else if (this->inp_->td_pt_evaluation == "interaction_lobatto_predict")
            {
                settings.evaluation = module_rt::PtCompensationEvaluation::InteractionLobattoPredict;
            }
            settings.model_stage_tolerance = this->inp_->td_pt_model_thr;
            settings.model_max_updates = this->inp_->td_pt_model_nmax;
            settings.output_h_closure_limit = this->inp_->td_compensation_h_closure_thr;
            settings.stage.affine.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
            settings.midpoint.max_iterations = this->inp_->td_pt_inner_nmax;
            settings.midpoint.map_tolerance = this->inp_->td_pt_inner_thr;
            settings.midpoint.equation_tolerance = this->inp_->td_pt_inner_thr;
            settings.midpoint.verify_provider_repeat = this->inp_->td_pt_repeat_check;
            const unsigned long long epoch = this->accepted_source_version_ + 1;
            this->pt_compensation_ = module_rt::PtCompensationRuntime::create_collective(
                *this->inp_,ucell,this->kv,this->pv,this->gint_info_.get(),
                this->exx_info_.info_global.cal_exx,this->accepted_source_version_,epoch,settings);
            try
            {
                propagation_output << "TD_PT_COMPENSATION: explicit action_policy=GeneralAmbient; raw moments diagnostic; "
                    << "physical-generator source compatibility tolerance=1e-10 and finite/SPD/solve/horizontal/fresh checks retained; "
                    << "continuous target requires initial Gram I, equal weights and gauge-covariant closure; "
                    << "provider counts are logical replicas, not MPI-rank sums; "
                    << "evaluation=" << this->inp_->td_pt_evaluation << "; "
                    << "model stage threshold=" << settings.model_stage_tolerance << "; "
                    << "current-candidate PT geometry; "
                    << "intrinsic Gram constraint, no extra legacy Lowdin; returned-stage counts "
                    << "exclude fatal/unreturned work. H-closure diagnostics, when requested, "
                    << "perform an additional independent measurement.\n";
            }
            catch (...) { failed = 1; }
            Parallel_Reduce::reduce_max(failed);
            if (failed) { throw std::runtime_error("Cannot write PT mode diagnostics"); }
        }
        this->pt_compensation_->capture_iteration(this->chr,*this->pelec->pot,*actual_hamiltonian,
                                                  *this->td_field_manager_,this->gint_info_.get(),istep,iter);
#else
        throw std::invalid_argument("PT compensation requires the CPU MPI/BLACS backend");
#endif
    }
    if (propagate && this->inp_->td_orthonormalize && !this->inp_->td_pt_compensation)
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
    const bool common_phase = this->inp_->td_stype == 2 && propagate && !this->inp_->td_pt_compensation;
    if (common_phase && iter == 1)
    {
        int failed = 0;
        try { this->prepare_common_phase_history(ucell, istep); }
        catch (...)
        {
            if (!compensation) { throw; }
            failed = 1;
        }
        if (compensation)
        {
            // The supported CPU path stores local H/S only; no gather occurs.
            Parallel_Reduce::reduce_max(failed);
            if (failed) { throw std::runtime_error("Cannot prepare accepted common-phase H/S for compensation"); }
        }
    }
    ct::Tensor& previous_h = common_phase ? this->common_phase_h_history_ : this->Hk_laststep;
    ct::Tensor& previous_s = common_phase ? this->common_phase_s_history_ : this->Sk_laststep;
    std::vector<std::vector<std::complex<double>>> endpoint_h;
    std::vector<std::vector<std::complex<double>>> endpoint_s;
    std::vector<module_rt::EndpointMatrices> endpoints;
    if (common_phase)
    {
        auto* hamilt_lcao = static_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const int nks = this->kv.get_nks();
        int allocation_failed = 0;
        try
        {
            endpoint_h.resize(nks, std::vector<std::complex<double>>(this->pv.nloc, 0.0));
            endpoint_s.resize(nks, std::vector<std::complex<double>>(this->pv.nloc, 0.0));
            endpoints.resize(nks);
        }
        catch (...)
        {
            if (!compensation) { throw; }
            allocation_failed = 1;
        }
        if (compensation)
        {
            Parallel_Reduce::reduce_max(allocation_failed);
            if (allocation_failed) { throw std::runtime_error("Cannot allocate physical compensation endpoints"); }
        }
        const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(this->inp_->ks_solver);
        const int leading = column_major ? this->pv.nrow : this->pv.ncol;
        const auto& state_a = td_field_manager_->A_state_ha();
        for (int ik = 0; ik < nks; ++ik)
        {
            this->p_hamilt->updateHk(ik);
            if (compensation && ik == 0)
            {
                const bool missing = !this->shg_compensation_;
                int failed = missing;
                Parallel_Reduce::reduce_max(failed);
                if (failed) { throw std::runtime_error("sHG compensation is missing its accepted GS owner"); }
                this->shg_compensation_->capture_trial(*hamilt_lcao->getHR(), *hamilt_lcao->getSR(),
                                                       compensation_iteration);
            }
            module_rt::EndpointMatrices current_common_phase;
            const std::complex<double>* left_h = nullptr;
            const std::complex<double>* left_s = nullptr;
            int local_failed = 0;
            try
            {
                std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
                append_state_phase(*hamilt_lcao->getHR(), ucell, state_a, phase);
                append_state_phase(*hamilt_lcao->getSR(), ucell, state_a, phase);
                module_rt::folding_HR_td(*hamilt_lcao->getHR(), endpoint_h[ik].data(), this->kv.kvec_d[ik],
                                         state_a, phase, leading, column_major ? 1 : 0);
                module_rt::folding_HR_td(*hamilt_lcao->getSR(), endpoint_s[ik].data(), this->kv.kvec_d[ik],
                                         state_a, phase, leading, column_major ? 1 : 0);
                endpoints[ik] = {{endpoint_h[ik].data(), static_cast<std::size_t>(this->pv.nrow),
                                  static_cast<std::size_t>(this->pv.ncol), this->pv.desc},
                                 {endpoint_s[ik].data(), static_cast<std::size_t>(this->pv.nrow),
                                  static_cast<std::size_t>(this->pv.ncol), this->pv.desc}};
                if (active_compensation)
                {
                    if (this->pv.nloc <= 0 || nks > std::numeric_limits<int>::max() / this->pv.nloc
                        || previous_h.data_type() != ct::DataType::DT_COMPLEX_DOUBLE
                        || previous_s.data_type() != ct::DataType::DT_COMPLEX_DOUBLE
                        || previous_h.device_type() != ct::DeviceType::CpuDevice
                        || previous_s.device_type() != ct::DeviceType::CpuDevice
                        || previous_h.NumElements() != nks * this->pv.nloc
                        || previous_s.NumElements() != nks * this->pv.nloc)
                    {
                        throw std::invalid_argument("Invalid local accepted compensation H/S storage");
                    }
                    hamilt_lcao->matrix(current_common_phase.h, current_common_phase.s);
                    const int offset = ik * this->pv.nloc;
                    left_h = previous_h.data<std::complex<double>>() + offset;
                    left_s = previous_s.data<std::complex<double>>() + offset;
                }
            }
            catch (...)
            {
                if (!compensation) { throw; }
                local_failed = 1;
            }
            if (compensation)
            {
                Parallel_Reduce::reduce_max(local_failed);
                if (local_failed) { throw std::runtime_error("Cannot form local physical compensation matrices"); }
            }
            if (active_compensation)
            {
                this->shg_compensation_->prepare_k(ik, current_common_phase, left_h, left_s,
                                                   endpoints[ik], propagation_output);
            }
        }
    }
    // Update the moving spatial gauge
    if (use_td_moving_gauge)
    {
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->update_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (this->inp_->td_pt_compensation && propagate)
    {
#ifdef __MPI
        this->pt_compensation_->solve_arrival(this->pelec->wg);
        this->pt_compensation_->publish_trial(*this->psi,this->pelec->ekb);
        this->weight_dm_rho(ucell,istep,iter);
#else
        throw std::invalid_argument("PT compensation requires the CPU MPI/BLACS backend");
#endif
    }
    else if (active_compensation)
    {
        const auto& midpoints = this->shg_compensation_->midpoints();
        const auto& contexts = this->shg_compensation_->contexts();
        const int basis_size = this->pv.get_global_row_size();
        const int k_count = this->kv.get_nks();
        module_rt::Evolve_elec<Device>::solve_psi(istep,
                                                  this->inp_->nbands,
                                                  basis_size,
                                                  k_count,
                                                  static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                                                  this->pv,
                                                  this->psi,
                                                  this->psi_laststep,
                                                  previous_h,
                                                  previous_s,
                                                  this->pelec->ekb,
                                                  propagation_output,
                                                  this->inp_->propagator,
                                                  use_tensor,
                                                  use_lapack,
                                                  this->td_mg_,
                                                  &ucell,
                                                  this->kv.kvec_d,
                                                  use_td_moving_gauge,
                                                  this->inp_->td_orthonormalize,
                                                  this->fixed_occupied_set_.bands(),
                                                  this->fixed_occupied_set_.positive_weights(),
                                                  apply_orthonormalization,
                                                  this->inp_->td_orthonormalize_diagnostics,
                                                  iter,
                                                  diagnostics_output,
                                                  &endpoints,
                                                  &midpoints,
                                                  this->inp_->td_dt,
                                                  contexts);
        this->weight_dm_rho(ucell, istep, iter);
    }
    else if (this->inp_->init_wfc == "file")
    {
        if (istep >= TD_info::estep_shift + 1)
        {
            module_rt::Evolve_elec<Device>::solve_psi(istep,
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
                                                      propagation_output,
                                                      this->inp_->propagator,
                                                      use_tensor,
                                                      use_lapack,
                                                      this->td_mg_,
                                                      &ucell,
                                                      this->kv.kvec_d,
                                                      use_td_moving_gauge,
                                                      this->inp_->td_orthonormalize,
                                                      this->fixed_occupied_set_.bands(),
                                                      this->fixed_occupied_set_.positive_weights(),
                                                      apply_orthonormalization,
                                                      this->inp_->td_orthonormalize_diagnostics,
                                                      iter,
                                                      diagnostics_output,
                                                      common_phase ? &endpoints : nullptr);
        }
        this->weight_dm_rho(ucell, istep, iter);
    }
    else if (istep >= 1)
    {
        module_rt::Evolve_elec<Device>::solve_psi(istep,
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
                                                  propagation_output,
                                                  this->inp_->propagator,
                                                  use_tensor,
                                                  use_lapack,
                                                  this->td_mg_,
                                                  &ucell,
                                                  this->kv.kvec_d,
                                                  use_td_moving_gauge,
                                                  this->inp_->td_orthonormalize,
                                                  this->fixed_occupied_set_.bands(),
                                                  this->fixed_occupied_set_.positive_weights(),
                                                  apply_orthonormalization,
                                                  this->inp_->td_orthonormalize_diagnostics,
                                                  iter,
                                                  diagnostics_output,
                                                  common_phase ? &endpoints : nullptr);
        this->weight_dm_rho(ucell, istep, iter);
    }
    else
    {
        // For the first step, do normal SCF calculation to get initial state
        this->pelec->f_en.eband = 0.0;
        this->pelec->f_en.demet = 0.0;
        if (this->psi != nullptr)
        {
            const bool skip_charge = this->inp_->calculation == "nscf" || this->inp_->td_kpoint_symmetry;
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
            hsolver_lcao_obj.solve(hs, this->psi[0], this->pelec, *this->dmat.dm, this->chr, this->inp_->nspin, ucell.omega, skip_charge);
            if (this->inp_->td_kpoint_symmetry)
            {
                this->restore_trial_density(ucell, istep, iter);
                LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr,
                                   this->inp_->nelec, ucell.omega, false);
            }
            if (compensation)
            {
                auto* hamilt_lcao = static_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
                if (!this->shg_compensation_)
                {
                    int failed = 0;
                    try
                    {
                        const auto connection = hamilt_lcao->copy_shg_field_connection();
                        const std::array<const hamilt::HContainer<TR>*, 3> views{{
                            connection[0].get(), connection[1].get(), connection[2].get()}};
                        module_rt::ShgCompensationRuntimeSettings settings;
                        settings.output_h_closure_limit = this->inp_->td_compensation_h_closure_thr;
                        settings.preparation.solve.inner_solver =
                            module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
                        settings.preparation.solve.solver = module_rt::ActualMapDefectSolver::DenseReference;
                        settings.preparation.solve.adaptive_correction = this->inp_->td_compensation_adaptive;
                        const int basis_size = this->pv.get_global_row_size();
                        this->shg_compensation_.reset(new module_rt::ShgCompensationRuntime<TR>(
                            views, *hamilt_lcao->getSR(), this->pv, this->inp_->nbands, basis_size,
                            this->kv.kvec_d, ucell.latvec, ucell.lat0, settings));
                    }
                    catch (...) { failed = 1; }
                    // Constructor is local: agree before its first collective capture.
                    Parallel_Reduce::reduce_max(failed);
                    if (failed) { throw std::runtime_error("Cannot construct the fixed sHG compensation owner"); }
                }
                this->shg_compensation_->capture_trial(*hamilt_lcao->getHR(), *hamilt_lcao->getSR(),
                                                       compensation_iteration);
            }
        }
    }

    // The stage-evaluated moving-basis ODE returns arriving coefficients.
    // Their density source frame is the endpoint, not the generator stage.
    current_density_frame_.source_A_ha = this->inp_->td_stype == 2
        ? this->td_field_manager_->A_state_ha() : this->td_field_manager_->A_prop_ha();
    current_density_frame_.electronic_step = istep;

    // Symmetrize the charge density only for ground state
    if (istep <= 1 && !this->inp_->td_kpoint_symmetry
        && (!this->inp_->td_pt_compensation || istep == 0))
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
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::iter_finish(UnitCell& ucell,
                                                    const int istep,
                                                    const int estep,
                                                    const int estep_max,
                                                    int& iter,
                                                    bool& conv_esolver)
{
    std::ofstream& propagation_output = GlobalV::ofs_running;
    // Print occupation of each band
    if (iter == 1 && istep <= 2)
    {
        propagation_output << " k-point  State   Occupations" << std::endl;
        propagation_output << std::setiosflags(std::ios::showpoint);
        propagation_output << std::left;
        std::setprecision(6);
        for (int ik = 0; ik < this->kv.get_nks(); ik++)
        {
            for (int ib = 0; ib < this->inp_->nbands; ib++)
            {
                propagation_output << " " << std::setw(9) << ik + 1 << std::setw(8) << ib + 1 << std::setw(12) << this->pelec->wg(ik, ib)
                                     << std::endl;
            }
        }
        propagation_output << std::endl;
    }

    ESolver_KS_LCAO<std::complex<double>, TR>::iter_finish(ucell, istep, iter, conv_esolver);

    if (this->inp_->td_quasistatic_compensation)
    {
        int failed = !this->shg_compensation_ || !this->output_h_probe_;
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Missing sHG compensation iteration owner or measurement"); }
        int inner_iterations = 0;
        double inner_closure = std::numeric_limits<double>::quiet_NaN();
        double endpoint_gram = std::numeric_limits<double>::quiet_NaN();
        double cn_backward_error = std::numeric_limits<double>::quiet_NaN();
        module_rt::ActualMapDefectWorkSummary inner_work;
        if (istep >= 3)
        {
            const auto& contexts = this->shg_compensation_->contexts();
            try
            {
                const std::size_t k_count = this->kv.get_nks();
                if (contexts.size() != k_count)
                {
                    throw std::runtime_error("Compensation work reports have incomplete k-point coverage");
                }
                for (const auto& context : contexts)
                {
                    if (!context.report) { throw std::runtime_error("Missing compensation work report"); }
                    module_rt::accumulate_actual_map_defect_report(inner_work, *context.report);
                }
            }
            catch (...) { failed = 1; }
            Parallel_Reduce::reduce_max(failed);
            if (failed) { throw std::runtime_error("Cannot aggregate completed compensation work reports"); }
            inner_iterations = inner_work.max_iterations;
            inner_closure = inner_work.max_closure_residual;
            endpoint_gram = inner_work.max_endpoint_gram_error;
            cn_backward_error = inner_work.max_cn_backward_error;
        }
        const bool density_converged = conv_esolver;
        conv_esolver = this->shg_compensation_->finish_iteration(
            *this->output_h_probe_, this->pelec->pot->get_eff_v(),
            this->gint_info_.get(), istep, iter, density_converged);
        if (density_converged && !conv_esolver)
        {
            // The base finish has built Vout, but its density-only candidate
            // did not pass the independent H closure. Continue from Vout and
            // reserve the force correction for a genuinely accepted iterate.
            this->pelec->vnew_exist = false;
        }
        module_rt::MeasuredCurvatureAcceptance evidence;
        if (conv_esolver) { evidence = this->shg_compensation_->accepted_evidence(); }
        try
        {
            if (shg_compensation_output_.is_open())
            {
                const char* mode = "active_measured";
                if (istep == 0) { mode = "gs_seed"; }
                else if (istep < 3) { mode = "warmup_raw"; }
                const unsigned long long source_version = this->accepted_source_version_ + 1;
                shg_compensation_output_ << std::setprecision(17) << istep << '\t' << iter << '\t' << mode
                    << '\t' << conv_esolver << '\t' << this->shg_compensation_->history_size()
                    << '\t' << source_version << '\t' << this->shg_compensation_frame_epoch_
                    << '\t' << evidence.h_closure_residual << '\t' << this->inp_->td_compensation_h_closure_thr
                    << "\t0\t" << inner_iterations << '\t' << inner_closure << '\t' << endpoint_gram
                    << '\t' << cn_backward_error << '\t' << inner_work.report_count
                    << '\t' << inner_work.map_evaluations << '\t' << inner_work.svd_factorizations
                    << '\t' << inner_work.full_cn_factorizations << '\t' << inner_work.small_factorizations
                    << '\t' << inner_work.root_cholesky_checks << '\t' << inner_work.anderson_attempts
                    << '\t' << inner_work.anderson_accepted << '\t' << inner_work.anderson_rejected
                    << '\t' << inner_work.history_resets << '\t' << inner_work.damping_backtracks
                    << '\t' << inner_work.fallback_steps << '\t' << inner_work.fresh_closure_failures
                    << '\t' << inner_work.min_correction_scale_used << '\t' << inner_work.max_correction_retries
                    << '\n';
                shg_compensation_output_.flush();
                failed = !shg_compensation_output_;
            }
        }
        catch (...) { failed = 1; }
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Cannot write td_compensation.tsv"); }
        if (!conv_esolver && (this->oscillate_esolver || iter >= this->maxniter))
        {
            throw std::runtime_error("sHG compensated SCF did not converge; endpoint/history will not be force-saved");
        }
    }
    else if (this->inp_->td_pt_compensation)
    {
#ifdef __MPI
        int failed = !this->pt_compensation_ || !this->psi;
        std::unique_ptr<ModuleBase::matrix> initial_weights;
        const ModuleBase::matrix* rt_weights = &this->pelec->wg;
        if (istep == 0)
        {
            try
            {
                initial_weights.reset(new ModuleBase::matrix(elecstate::initial_rt_weights(
                    this->pelec->wg,this->inp_->ocp,this->inp_->ocp_kb,this->inp_->nbands,
                    this->inp_->nelec,this->pelec->klist)));
                rt_weights = initial_weights.get();
            }
            catch (...) { failed = 1; }
        }
        Parallel_Reduce::reduce_max(failed);
        if (failed) { throw std::runtime_error("Missing PT iteration owner or initial RT occupations"); }
        if (istep == 0 && conv_esolver && this->inp_->berry_phase)
        {
            // Berry consumes leading full bands, not the arbitrary propagated column list.
            const double occupation_tolerance = 1e-12;
            const bool valid_ground_state = ModuleRT::valid_insulating_berry_weights(
                this->pelec->wg,this->kv.wk,this->inp_->nelec,this->inp_->nspin,occupation_tolerance);
            const bool valid_future_rt = ModuleRT::valid_insulating_berry_weights(
                *rt_weights,this->kv.wk,this->inp_->nelec,this->inp_->nspin,occupation_tolerance);
            int invalid_berry = !valid_ground_state || !valid_future_rt;
            Parallel_Reduce::reduce_max(invalid_berry);
            if (invalid_berry)
            {
                throw std::invalid_argument("PT Berry output requires fully occupied leading GS and future RT bands with exactly empty remaining columns");
            }
        }
        const bool density_converged = conv_esolver;
        conv_esolver = this->pt_compensation_->finish_output(this->chr,*this->pelec->pot,*this->psi,
            *rt_weights,density_converged,this->oscillate_esolver,this->maxniter);
        if (density_converged && !conv_esolver) { this->pelec->vnew_exist = false; }
        const auto& report = this->pt_compensation_->report();
        int logging_failed = 0;
        try
        {
            std::ostringstream line;
            const char* evaluation = "full";
            if (report.evaluation == module_rt::PtCompensationEvaluation::AuditedModel)
            {
                evaluation = "model";
            }
            else if (report.evaluation == module_rt::PtCompensationEvaluation::SingleStage)
            {
                evaluation = "single_stage";
            }
            else if (report.evaluation == module_rt::PtCompensationEvaluation::InteractionPicture)
            {
                evaluation = "interaction_picture";
            }
            const bool predicted = report.evaluation == module_rt::PtCompensationEvaluation::InteractionLobattoPredict;
            const bool lobatto = predicted || report.evaluation == module_rt::PtCompensationEvaluation::InteractionLobatto;
            if (lobatto) evaluation = predicted ? "interaction_lobatto_predict" : "interaction_lobatto";
            const bool orbital = lobatto || report.evaluation == module_rt::PtCompensationEvaluation::InteractionPicture;
            line << std::setprecision(17) << "TD_PT_COMPENSATION step=" << istep << " iter=" << iter
                 << " seed=" << report.seed << " accepted_ticket=" << conv_esolver
                 << " source_hxc=" << report.source_hxc_residual
                 << " h_available=" << report.output_h_available << " h_closure=" << report.output_h_residual
                 << " inner_solved=" << report.inner_solved << " fresh=" << report.inner.fresh_verified
                 << " inner_acceptance=equation_only"
                 << " inner_inverse=" << (orbital ? "interaction_cayley" : "geometry_split")
                 << " initial_guess_used=" << report.initial_guess_used
                 << " initial_guess_iteration=" << report.initial_guess_iteration
                 << " stage_evaluations=" << report.inner.stage_evaluations
                 << " map=" << report.inner.map.max_scaled << " equation=" << report.inner.equation.max_scaled
                 << " gram=" << report.inner.gram.max_scaled
                 << " orth_measured=" << report.occupied_gram_measured
                 << " orth_diag_max=" << report.occupied_gram_diagonal_max
                 << " orth_offdiag_max=" << report.occupied_gram_offdiagonal_max
                 << " orth_frob_max=" << report.occupied_gram_frobenius_max
                 << " map_limit=" << report.inner_map_tolerance
                 << " equation_limit=" << report.inner_equation_tolerance
                 << " gram_limit=" << report.inner_gram_tolerance
                 << " preconditioned=" << report.inner.preconditioner_enabled
                 << " preconditioner_evaluations=" << report.inner.preconditioner_evaluations
                 << " frozen_gap_maximum_phase=" << report.frozen_gap_maximum_phase
                 << " repeat_measured=" << report.inner.provider_repeat_measured
                 << " repeat_map_max=" << report.inner.provider_repeat_map.max_scaled
                 << " repeat_equation_max=" << report.inner.provider_repeat_equation.max_scaled
                 << " action_policy=" << (report.action_policy == module_rt::PtAffineActionPolicy::GeneralAmbient
                     ? "GeneralAmbient" : "StrictRawCompatible")
                 << " provider_calls=" << report.provider_calls
                 << " provider_clock_report_calls=" << report.provider_clock_report_calls
                 << " evaluation=" << evaluation
                 << " full_stage_evaluations=" << report.full_stage_evaluations
                 << " model_updates=" << report.model_updates
                 << " model_svd_factorizations=" << report.model_svd_factorizations
                 << " model_seed_step=" << report.model_seed_step
                 << " model_seed_iteration=" << report.model_seed_iteration
                 << " model_full_checked=" << report.model_full_checked
                 << " model_stage_limit=" << report.model_stage_tolerance
                 << " model_stage_max=" << report.model_stage_max_scaled
                 << " model_stage_joint=" << report.model_stage_joint_scaled;
            if (report.evaluation == module_rt::PtCompensationEvaluation::SingleStage)
            {
                line << " predictor_stage_evaluations=" << report.predictor_stage_evaluations;
            }
            if (orbital)
            {
                line << " orbital_startup_evaluations=" << report.interaction_startup_evaluations
                     << " orbital_left_sources=" << report.interaction_left_sources
                     << " orbital_reference_step=" << report.interaction_reference_step
                     << " orbital_output_checked=" << report.interaction_output_checked
                     << " orbital_output_joint=" << report.inner.equation.joint_scaled;
            }
            if (lobatto)
            {
                if (predicted) line << " orbital_predictor_nodes=" << report.orbital_predictor_nodes;
                line << " midpoint_pbe_evaluations=" << report.midpoint_pbe_evaluations
                     << " midpoint_input_equation=" << report.midpoint_input_residual
                     << " midpoint_output_equation=" << report.midpoint_output_residual.max_scaled
                     << " midpoint_output_joint=" << report.midpoint_output_residual.joint_scaled
                     << " orbital_projection_step_bound=" << report.orbital_projection_step_bound;
            }
            for (int order = 0; order < 3; ++order)
            {
                line << " clock_raw_abs_" << order << '=' << report.clock_action_absolute_max[order]
                     << " clock_raw_scaled_" << order << '=' << report.clock_action_scaled_max[order]
                     << " clock_strict_exceeded_calls_" << order << '=' << report.clock_strict_exceeded_calls[order];
            }
            line << '\n';
            propagation_output << line.str();
        }
        catch (...) { logging_failed = 1; }
        Parallel_Reduce::reduce_max(logging_failed);
        if (logging_failed) { throw std::runtime_error("Cannot write PT iteration diagnostics"); }
        if (!conv_esolver && (this->oscillate_esolver || iter >= this->maxniter))
        {
            throw std::runtime_error("PT compensated SCF did not converge; endpoint will not be force-saved");
        }
#else
        throw std::invalid_argument("PT compensation requires the CPU MPI/BLACS backend");
#endif
    }
    else if (this->output_h_probe_)
    {
        const auto* hamilt_lcao = static_cast<const hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        this->output_h_probe_->record(this->pelec->pot->get_eff_v(), *hamilt_lcao->getHR(),
                                     this->gint_info_.get(), istep, iter, conv_esolver);
    }

    // The opt-in diagnostic retains its own file/owner and does not decide PT acceptance.
    if (this->inp_->td_pt_compensation && this->output_h_probe_)
    {
        const auto* hamilt_lcao = static_cast<const hamilt::HamiltLCAO<std::complex<double>,TR>*>(this->p_hamilt);
        this->output_h_probe_->record(this->pelec->pot->get_eff_v(),*hamilt_lcao->getHR(),
                                     this->gint_info_.get(),istep,iter,conv_esolver);
    }

    if (this->inp_->td_h_closure_diagnostics)
    {
        this->record_h_closure_diagnostic(istep, iter, conv_esolver);
    }

    if (this->inp_->td_kpoint_symmetry)
    {
        // Reject before force_save overwrites last-step Psi/H/S and before
        // accepted history capture or the runner's observable/restart output.
        ModuleRT::require_unitary_scf_progress(conv_esolver, this->oscillate_esolver, iter, this->maxniter, this->pv);
    }

    if (conv_esolver && this->inp_->td_orthonormalize && !this->inp_->td_pt_compensation
        && !this->fixed_occupied_set_.ready())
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
    // Capture only true SCF acceptance, not max-iteration force_save.
    if (conv_esolver && this->inp_->td_stype == 2 && this->exx_info_.info_global.cal_exx)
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

    // Store wave function, Hamiltonian and Overlap matrix, to be used in next time step
    // Store when converged or reach max iteration
    const bool force_save = conv_esolver || (!this->inp_->td_pt_compensation && iter == this->maxniter);
    if (this->inp_->td_pt_compensation && conv_esolver)
    {
        // Generic caches must describe Cright, never the legacy A endpoint average.
        td_p->set_A_prop(istep,td_field_manager_->A_state_ha());
        this->p_hamilt->refresh(true);
    }
    this->store_h_s_psi(ucell, istep, iter, force_save);

#ifdef __MPI
    if (conv_esolver && this->inp_->td_pt_compensation)
    {
        // Store/backend exceptions are fatal; only successful stores authorize the owned swap.
        this->accepted_source_version_ = this->pt_compensation_->commit_accepted(istep,iter);
    }
#endif

    if (conv_esolver && this->inp_->td_stype == 2 && !this->inp_->td_pt_compensation)
    {
        // store_h_s_psi updated every k/spin before the buffers are copied.
        // Do not record max-iteration force-save as accepted chronological HR.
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
        if (this->inp_->td_kpoint_symmetry) { this->capture_accepted_state(ucell, istep, iter); }
    }

    // Calculate energy-density matrix for RT-TDDFT
    if (conv_esolver && estep == estep_max - 1 && istep >= (this->inp_->init_wfc == "file" ? 0 : 1) && this->inp_->td_edm == 0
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
void ESolver_KS_LCAO_TDDFT<TR, Device>::record_h_closure_diagnostic(
    const int istep, const int iter, const bool conv_esolver)
{
    if (h_closure_iteration_version_ == std::numeric_limits<unsigned long long>::max())
    {
        throw std::overflow_error("RT H-closure diagnostic iteration version exhausted");
    }
    ++h_closure_iteration_version_;
    int failed = 0;
    int measured = 0;
    module_rt::HContainerL2Terms measured_terms;
    std::string error;
    try
    {
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        if (hamilt_lcao == nullptr)
        {
            throw std::runtime_error("H-closure diagnostics require an LCAO Hamiltonian");
        }
        const auto spin_hr = hamilt_lcao->getHR_vector();
        std::vector<const hamilt::HContainer<TR>*> current;
        current.reserve(spin_hr.size());
        for (const auto* h : spin_hr) { current.push_back(h); }
        if (scf_trial_h_.ready()
            && scf_trial_h_.electronic_step() == istep)
        {
            measured_terms = scf_trial_h_.compare(current, istep, h_closure_iteration_version_);
            measured = 1;
        }
        scf_trial_h_.capture(current, istep, h_closure_iteration_version_);
    }
    catch (const std::exception& exception)
    {
        failed = 1;
        error = exception.what();
    }
    Parallel_Reduce::reduce_max(failed);
    if (failed != 0)
    {
        throw std::runtime_error(error.empty() ? "H-closure diagnostics failed on another rank" : error);
    }
    int measured_min = measured;
    int measured_max = measured;
    Parallel_Reduce::reduce_min(measured_min);
    Parallel_Reduce::reduce_max(measured_max);
    if (measured_min != measured_max)
    {
        throw std::runtime_error("H-closure diagnostic chronology differs across MPI ranks");
    }
    if (measured != 0)
    {
        Parallel_Reduce::reduce_all(measured_terms.squared_difference);
        Parallel_Reduce::reduce_all(measured_terms.squared_reference);
        const double residual = std::sqrt(measured_terms.squared_difference)
            / std::max(1.0, std::sqrt(measured_terms.squared_reference));
        if (!std::isfinite(residual))
        {
            throw std::runtime_error("Nonfinite global H-closure diagnostic");
        }
        if (GlobalV::MY_RANK == 0 && h_closure_diagnostics_.is_open())
        {
            h_closure_diagnostics_ << istep << '\t' << iter << '\t' << conv_esolver << '\t'
                << h_closure_iteration_version_ << '\t' << measured_terms.squared_difference << '\t'
                << measured_terms.squared_reference << '\t' << residual << '\n';
            h_closure_diagnostics_.flush();
        }
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::store_h_s_psi(UnitCell& ucell, const int istep, const int iter, const bool conv_esolver)
{
    const int nbands = this->inp_->nbands;
    const int nlocal = PARAM.globalv.nlocal;

    // Store wave function, Hamiltonian and Overlap matrix
    if (conv_esolver)
    {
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
        if (this->Hk_laststep.NumElements() != len_HS_all)
        {
            this->Hk_laststep
                = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
            this->Hk_laststep.zero();
        }

        // Allocate memory for Sk_laststep, if (use_tensor && use_lapack), should be global
        if (this->Sk_laststep.NumElements() != len_HS_all)
        {
            this->Sk_laststep
                = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type_hs, ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
            this->Sk_laststep.zero();
        }

        // Put information into psi_laststep, Hk_laststep and Sk_laststep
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

            // Get H and S matrices at k-point ik
            this->p_hamilt->updateHk(ik);
            hamilt::MatrixBlock<std::complex<double>> h_mat;
            hamilt::MatrixBlock<std::complex<double>> s_mat;
            static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)->matrix(h_mat, s_mat);

            const bool gather_global = use_tensor && use_lapack;
            auto* stored_h = this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik;
            auto* stored_s = this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik;
            module_rt::store_hs_matrix(h_mat, gather_global, len_HS_ik, stored_h);
            module_rt::store_hs_matrix(s_mat, gather_global, len_HS_ik, stored_s);
        } // end ik
    } // conv_esolver
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::setup_k_points(UnitCell& ucell, const Input_para& inp,
                                                    const std::string& global_out_dir)
{
    this->rt_unitary_map_ = K_Vectors::UnitaryStarMap();
    if (!inp.td_kpoint_symmetry)
    {
        ESolver_FP::setup_k_points(ucell, inp, global_out_dir);
        return;
    }
    std::vector<int> operations;
    int invalid = ModuleSymmetry::Symmetry::symm_flag != 1 || ucell.symm.nrotk <= 0
        || inp.td_vext_dire.empty();
    if (!invalid)
    {
        try
        {
            std::vector<ModuleBase::Vector3<double>> positions;
            for (int type = 0; type < ucell.ntype; ++type)
            {
                for (int atom = 0; atom < ucell.atoms[type].na; ++atom)
                {
                    positions.push_back(ucell.atoms[type].taud[atom]);
                }
            }
            if (positions.size() != static_cast<std::size_t>(ucell.nat))
            {
                throw std::invalid_argument("Invalid RT atom-position count");
            }
            std::vector<std::vector<int>> atom_maps;
            for (int operation = 0; operation < ucell.symm.nrotk; ++operation)
            {
                std::vector<int> rotated(positions.size());
                for (int atom = 0; atom < ucell.nat; ++atom)
                {
                    rotated[atom] = ucell.symm.get_rotated_atom(operation, atom);
                }
                atom_maps.push_back(rotated);
            }
            const std::vector<ModuleBase::Matrix3> direct(ucell.symm.gmatrix, ucell.symm.gmatrix + ucell.symm.nrotk);
            std::vector<ModuleBase::Vector3<double>> fields;
            for (const int direction : inp.td_vext_dire)
            {
                if (direction < 1 || direction > 3) { throw std::invalid_argument("Invalid RT field direction"); }
                ModuleBase::Vector3<double> field;
                field[direction - 1] = 1.0;
                fields.push_back(field);
            }
            operations = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
                direct, ucell.latvec, positions, atom_maps, fields, inp.symmetry_prec);
        }
        catch (const std::exception&) { invalid = 1; }
    }
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("RT field/atom-center selection does not define a valid static unitary subgroup"); }
    this->configure_k_points(ucell, inp, global_out_dir, &operations, &this->rt_unitary_map_);
    this->rt_full_grid_.reset(new K_Vectors());
    this->rt_full_grid_->set_full_unitary_view(this->kv, this->rt_unitary_map_, inp.nspin, ucell.G);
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

    ESolver_KS_LCAO<std::complex<double>, TR>::after_scf(ucell, istep, conv_esolver);

    // Output energy for sub-loop (electronic step)
    std::cout << " Potential (Ry): " << std::setprecision(15) << this->pelec->f_en.etot << std::endl;

    // Output dipole, current, etc.
    auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    if (this->inp_->td_kpoint_symmetry)
    {
        if (conv_esolver && TD_info::out_current != 0)
        {
            if (TD_info::out_current != 1 && TD_info::out_current != 2)
            {
                throw std::logic_error("Unknown restricted current consumer");
            }
            if (!this->rt_accepted_state_ || !this->rt_full_psi_ || !this->rt_full_grid_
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
            const auto* full_psi = this->rt_full_psi_.get();
            const auto* overlap = this->two_center_bundle_.overlap_orb.get();
            if (TD_info::out_current == 2)
            {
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
                    this->td_p, *sr, spin_hr);
            }
            else if (TD_info::out_current_k)
            {
                ModuleIO::write_current_eachk_with_weights<TR>(ucell, istep, full_psi, weights,
                    *this->rt_full_grid_, overlap, &this->pv, this->orb_, this->velocity_mat,
                    this->td_p, this->RA);
            }
            else
            {
                const bool sum_spin_channels = true;
                ModuleIO::write_current_with_weights<TR>(ucell, istep, full_psi, weights,
                    *this->rt_full_grid_, overlap, &this->pv, this->orb_, this->velocity_mat,
                    this->td_p, this->RA, sum_spin_channels);
            }
        }
    }
    else
    {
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
                                 this->exx_info_);
    }

    if (this->rt_berry_ && conv_esolver)
    {
        if (GlobalV::MY_RANK == 0)
        {
            if (!rt_berry_output_.is_open())
            {
                rt_berry_output_.open(PARAM.globalv.global_out_dir + "berry_pol.log");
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
        this->rt_berry_->lcao_method.set_endpoint_vector_potential(berry_a_ha);
        if (this->inp_->td_kpoint_symmetry)
        {
            if (!this->rt_accepted_state_ || !this->rt_full_psi_ || !this->rt_full_grid_
                || this->rt_accepted_state_->identity().electronic_step != istep
                || this->rt_accepted_state_->identity().source_version != this->accepted_source_version_)
            {
                throw std::logic_error("Berry consumer requires the current accepted full-grid snapshot");
            }
            this->rt_accepted_state_->require_accepted();
            const auto& accepted_a = this->rt_accepted_state_->identity().a_ha;
            const double occupation_tolerance = 1e-12;
            int invalid_berry = !ModuleRT::valid_insulating_berry_weights(
                this->rt_accepted_state_->weights(), this->rt_full_grid_->wk,
                this->inp_->nelec, this->inp_->nspin, occupation_tolerance);
            Parallel_Reduce::reduce_max(invalid_berry);
            if (invalid_berry)
            {
                throw std::invalid_argument("Restricted insulating Berry output requires identical fully occupied leading bands and exactly empty remaining bands at every k/spin");
            }
            this->rt_berry_->lcao_method.set_endpoint_vector_potential(accepted_a);
            this->rt_berry_->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max,
                this->rt_full_psi_.get(), this->pw_rho, this->pw_wfc, *this->rt_full_grid_, rt_berry_output_);
        }
        else
        {
            this->rt_berry_->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max,
                this->psi, this->pw_rho, this->pw_wfc, this->kv, rt_berry_output_);
        }
    }

    ModuleBase::timer::end(this->classname, "after_scf");
}

template <typename TR, typename Device>
ExxDensityFrame ESolver_KS_LCAO_TDDFT<TR, Device>::exx_density_frame() const
{
    auto frame = current_density_frame_;
    frame.hybrid = this->inp_->td_stype == 2;
    return frame;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::weight_dm_rho(const UnitCell& ucell,
                                                const int electronic_step, const int iteration)
{
    // Calculate Eband energy
    elecstate::calEBand(this->pelec->ekb, this->pelec->wg, this->pelec->f_en);

    module_dm::dm_from_psi(&this->pv, this->pelec->wg, this->psi[0], *this->dmat.dm);
    if (this->inp_->td_kpoint_symmetry)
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
    }
    else
    {
        this->dmat.dm->cal_dmr(-1);
    }

    // get the real-space charge density, mohan add 2025-10-24
    LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr, this->inp_->nelec, ucell.omega, false);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::restore_trial_density(const UnitCell& ucell,
                                                         const int electronic_step, const int iteration)
{
    if (!this->rt_sewing_ || !this->rt_trial_density_ || this->inp_->td_stype != 2)
    {
        throw std::logic_error("Restricted RT density owners/gauge were not initialized");
    }
    // MD-block preparation restores density before the first interval is prepared.
    // Check the current crystal map before any return-lattice rounding/cache rebuild.
    this->validate_unitary_field_state(ucell);
    std::map<ModuleBase::Vector3<int>, std::complex<double>> state_phase;
    for (const auto* matrix : this->dmat.dm->get_dmr_vec())
    {
        append_state_phase(*matrix, ucell, td_field_manager_->A_state_ha(), state_phase);
    }
    this->rt_sewing_->cal_Ms_for_operations(this->kv, ucell, this->pv, this->inp_->nspin,
                                          this->rt_unitary_map_.permitted_operations);
    Parallel_2D coefficients;
    const int rows = this->pv.get_global_row_size();
    const int bands = this->inp_->nbands;
#ifdef __MPI
    const int block = this->pv.get_block_size();
    coefficients.set(rows, bands, block, this->pv.blacs_ctxt);
#else
    coefficients.set_serial(rows, bands);
#endif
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
    const std::vector<std::vector<std::complex<double>>> no_coefficients;
    const auto state = ModuleRT::restore_static_unitary_state(
        *this->rt_sewing_, this->kv, this->rt_unitary_map_, this->pelec->wg,
        no_coefficients, this->dmat.dm->get_dmk_vec(), identity, this->pv, coefficients);
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    const auto& restored = this->rt_trial_density_->refresh(state, this->pv, shape, state_phase);
    this->dmat.dm->import_dmr_values(restored, this->pv);
    this->trial_source_version_ = identity.source_version;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::capture_accepted_state(const UnitCell& ucell,
                                                          const int electronic_step, const int iteration)
{
    if (!this->rt_sewing_ || !this->rt_full_grid_ || !this->psi || !this->rt_accepted_density_)
    {
        throw std::logic_error("Restricted accepted-state owners were not initialized");
    }
    this->validate_unitary_field_state(ucell);
    this->rt_sewing_->cal_Ms_for_operations(this->kv, ucell, this->pv, this->inp_->nspin,
                                          this->rt_unitary_map_.permitted_operations);
    Parallel_2D coefficients;
    const int rows = this->pv.get_global_row_size();
    const int bands = this->inp_->nbands;
#ifdef __MPI
    const int block = this->pv.get_block_size();
    coefficients.set(rows, bands, block, this->pv.blacs_ctxt);
#else
    coefficients.set_serial(rows, bands);
#endif
    const std::size_t local_size = coefficients.get_local_size();
    const int nks = this->kv.get_nks();
    const std::size_t actual_size = static_cast<std::size_t>(this->psi->get_nbasis()) * this->psi->get_nbands();
    int invalid = local_size != actual_size || nks != this->psi->get_nk();
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, this->pv.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Accepted Psi does not match the representative coefficient layout"); }
    std::vector<std::vector<std::complex<double>>> representative_coefficients(nks);
    const int original_k = this->psi->get_current_k();
    struct RestoreK
    {
        psi::Psi<std::complex<double>>* source;
        int index;
        ~RestoreK() { source->fix_k(index); }
    } restore_k = {this->psi, original_k};
    for (int k = 0; k < nks; ++k)
    {
        this->psi->fix_k(k);
        if (local_size > 0)
        {
            const auto* data = this->psi->get_pointer();
            representative_coefficients[k].assign(data, data + local_size);
        }
    }
    ModuleRT::UnitaryStateIdentity identity;
    identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    identity.electronic_step = electronic_step;
    identity.scf_iteration = iteration;
    identity.source_version = this->accepted_source_version_;
    identity.sewing_generation = this->rt_sewing_->get_sewing_generation();
    identity.time = electronic_step * this->inp_->td_dt;
    identity.a_ha = this->td_field_manager_->A_state_ha();
    auto state = ModuleRT::restore_static_unitary_state(
        *this->rt_sewing_, this->kv, this->rt_unitary_map_, this->pelec->wg,
        representative_coefficients, this->dmat.dm->get_dmk_vec(), identity, this->pv, coefficients);
    auto full_psi = ModuleRT::make_unitary_psi(state, this->pv, coefficients);
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
    for (const auto* matrix : this->dmat.dm->get_dmr_vec())
    {
        append_state_phase(*matrix, ucell, identity.a_ha, phase);
    }
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    this->rt_accepted_density_->refresh(state, this->pv, shape, phase);
    auto endpoint = ModuleRT::fold_unitary_endpoint(state, *this->rt_full_grid_, this->pv,
                                                   ucell, this->real_space_hs_history_);
    std::unique_ptr<ModuleRT::UnitaryFullState> snapshot(new ModuleRT::UnitaryFullState(std::move(state)));
    this->rt_full_psi_ = std::move(full_psi);
    this->rt_accepted_state_ = std::move(snapshot);
    this->rt_endpoint_hamilt_ = std::move(endpoint);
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
    int invalid = positions.size() != static_cast<std::size_t>(ucell.nat)
        || !ModuleSymmetry::FieldSymmetry::valid_unitary_geometry(operations, translations,
            this->rt_unitary_map_.permitted_operations, ucell.latvec, positions,
            atom_types, atom_maps, this->inp_->symmetry_prec)
        || !ModuleSymmetry::FieldSymmetry::valid_static_unitary_fields(operations,
            this->rt_unitary_map_.permitted_operations, ucell.latvec, positions, atom_maps,
            fields, this->inp_->symmetry_prec);
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("Actual RT geometry or A/E is incompatible with the selected static unitary subgroup"); }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::cal_force(BaseCell& basecell, ModuleBase::matrix& force)
{
    if (!this->inp_->td_kpoint_symmetry)
    {
        ESolver_KS_LCAO<std::complex<double>, TR>::cal_force(basecell, force);
        return;
    }
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& ucell = static_cast<UnitCell&>(basecell);
    if (this->inp_->cal_stress || this->exx_info_.info_global.cal_exx)
    {
        throw std::logic_error("Restricted stress/HSE force consumers have not been validated");
    }
    if (!this->rt_accepted_state_ || !this->rt_full_grid_ || !this->rt_full_psi_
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
    const int channels = this->inp_->nspin;
    const int nk = this->rt_accepted_state_->full_points().size();
    module_dm::Setup_DM<std::complex<double>> full_density;
    full_density.dm = new module_dm::DensityMatrix<std::complex<double>, double>(
        &this->pv, channels, this->rt_accepted_state_->full_points(), nk, channels);
    full_density.dm->get_dmk_vec() = this->rt_accepted_state_->dmk();
    const auto& shape = *this->dmat.dm->get_dmr_ptr(1);
    full_density.dm->init_dmr(shape);
    // refresh is an accepted-owner allocation hit, but always folds current values.
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
    for (const auto* matrix : this->dmat.dm->get_dmr_vec())
    {
        append_state_phase(*matrix, ucell, accepted_a, phase);
    }
    const auto& accepted_density = this->rt_accepted_density_->refresh(
        *this->rt_accepted_state_, this->pv, shape, phase);
    full_density.dm->import_dmr_values(accepted_density, this->pv);
    module_dm::edm_tddft(this->pv, full_density, *this->rt_full_grid_, this->rt_endpoint_hamilt_.get());
    ModuleSymmetry::Symmetry* no_crystal_averaging = nullptr;
    this->cal_force_with_views(basecell, force, full_density, this->rt_full_psi_.get(),
        *this->rt_full_grid_, this->rt_endpoint_hamilt_.get(), no_crystal_averaging);
}

template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_GPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace ModuleESolver
