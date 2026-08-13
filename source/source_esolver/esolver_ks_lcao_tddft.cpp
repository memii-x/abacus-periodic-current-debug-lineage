#include "esolver_ks_lcao_tddft.h"
#include "source_lcao/module_rt/boundary_fix.h"
#include "source_lcao/module_rt/td_folding.h"

//----------------IO-----------------
#include "source_base/global_variable.h"
#include "source_io/module_ctrl/ctrl_output_td.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_wf/read_wfc_nao.h"
//------LCAO HSolver ElecState-------
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/symmetry_rho.h"
#include "source_estate/module_dm/cal_dm_psi.h"
#include "source_estate/module_dm/cal_edm_tddft.h"
#include "source_estate/module_pot/H_TDDFT_pw.h"
#include "source_hsolver/hsolver_lcao.h"
#include "source_lcao/module_rt/evolve_elec.h"
#include "source_lcao/module_rt/norm_psi.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_base/constants.h"
#ifdef __EXX
#include "source_lcao/module_ri/Exx_LRI_interface.h"
#endif

#include <cmath>
#include <fstream>
#include <iomanip>
#include <vector>

namespace ModuleESolver
{

template <typename TR, typename Device>
ESolver_KS_LCAO_TDDFT<TR, Device>::ESolver_KS_LCAO_TDDFT()
{
    this->classname = "ESolver_rtTDDFT";
    this->basisname = "LCAO";

    // If the device is GPU, we must open use_tensor and use_lapack
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        use_tensor = true;
        if (PARAM.inp.ks_solver != "cusolvermp")
        {
            use_lapack = true;
        }
    }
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
void ESolver_KS_LCAO_TDDFT<TR, Device>::before_all_runners(UnitCell& ucell, const Input_para& inp)
{
    // Run before_all_runners in ESolver_KS_LCAO
    ESolver_KS_LCAO<std::complex<double>, TR>::before_all_runners(ucell, inp);

    td_p = new TD_info(&ucell, this->pv, this->orb_);
    TD_info::td_vel_op = td_p;
    totstep += TD_info::estep_shift;

    if (PARAM.inp.init_wfc == "file")
    {
        if (!ModuleIO::read_wfc_nao(PARAM.globalv.global_readin_dir,
                                    this->pv,
                                    *(this->psi),
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    PARAM.inp.nspin,
                                    0,
                                    TD_info::estep_shift))
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT", "Read electronic wavefunction from file failed!");
        }
    }

    if (berryphase::berry_phase_flag)
    {
        bp.reset(new berryphase(&(this->pv)));
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::runner(UnitCell& ucell, const int istep)
{
    ModuleBase::TITLE("ESolver_KS_LCAO_TDDFT", "runner");
    ModuleBase::timer::start(this->classname, "runner");

    //----------------------------------------------------------------
    // 1) before_scf (electronic iteration loops)
    //----------------------------------------------------------------
    this->before_scf(ucell, istep); // From ESolver_KS_LCAO
    auto* hamilt_lcao
        = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    td_p->initialize_phase_hybrid(ucell, hamilt_lcao->getHR());
    td_p->calculate_grad_overlap(this->pv, ucell, this->gd, this->orb_.cutoffs(), this->two_center_bundle_.overlap_orb.get());
    // Initialize the moving spatial gauge
    if (use_td_moving_gauge && this->td_mg_ == nullptr)
    {
        this->td_mg_ = new module_rt::TD_MovingGauge();
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->init_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (PARAM.inp.td_stype == 2)
    {
        this->dmat.dm->cal_DMR_td(td_p->get_phase_hybrid_end(),
                                  TD_info::cart_At_end);
    }
    else
    {
        this->dmat.dm->cal_DMR();
    }
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "INIT SCF");

    if (bp && totstep == TD_info::estep_shift - 1)
    {
        bp->lcao_init(ucell, this->gd, this->kv, this->orb_);
    }

    // Initialize velocity operator for current calculation
    if (PARAM.inp.td_stype != 1 && TD_info::out_current == 1)
    {
        // initialize the velocity operator
        velocity_mat = new Velocity_op<TR>(&ucell,
                                           &(this->gd),
                                           &this->pv,
                                           this->orb_,
                                           this->two_center_bundle_.overlap_orb.get());
        // calculate velocity operator
        velocity_mat->calculate_grad_term();
        velocity_mat->calculate_vcomm_r();
    }
    int estep_max = (istep == 0 && !PARAM.inp.mdp.md_restart) ? 1 : PARAM.inp.estep_per_md;
    // mohan change md_nstep from 0 to 1, 2026-01-04
    if (PARAM.inp.mdp.md_nstep == 1)
    {
        estep_max = PARAM.inp.estep_per_md + 1;
    }

    // Reset laststep matrix and wfc, if any atom cross the boundary
    // Apply a phase correction to H, S, and psi to keep consistency when atoms cross periodic boundaries
    const size_t len_hs_ik = use_tensor && use_lapack ? PARAM.globalv.nlocal * PARAM.globalv.nlocal : this->pv.nloc;
    module_rt::reset_matrix_boundary(ucell,
                                     this->kv,
                                     &(this->pv),
                                     this->Hk_laststep,
                                     this->Sk_laststep,
                                     this->psi_laststep,
                                     len_hs_ik);

    for (int estep = 0; estep < estep_max; estep++)
    {
        // calculate total time step
        this->totstep++;
        this->print_step();
        // update At
        if (PARAM.inp.td_stype > 0)
        {
            elecstate::H_TDDFT_pw::update_At(this->totstep);
            td_p->cal_cart_At(elecstate::H_TDDFT_pw::At, elecstate::H_TDDFT_pw::At_end);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ax(t)", TD_info::cart_At[0]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ay(t)", TD_info::cart_At[1]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Az(t)", TD_info::cart_At[2]);
        }

        this->prepare_previous_endpoint_at_midpoint(hamilt_lcao);

        if (estep != 0)
        {
            this->CE.update_all_dis(ucell);
            this->CE.extrapolate_charge(&this->Pgrid,
                                        ucell,
                                        &this->chr,
                                        &this->sf,
                                        GlobalV::ofs_running,
                                        GlobalV::ofs_warning);
            this->exx_nao.before_scf(ucell, this->kv, this->orb_, this->p_chgmix, totstep, PARAM.inp);
            elecstate::init_scf(ucell, this->Pgrid, this->sf.strucFac, this->locpp.numeric, istep, 
			    PARAM.globalv.global_out_dir, PARAM.inp, this->pelec);

            if (totstep <= PARAM.inp.td_tend + 1)
            {
                TD_info::evolve_once = true;
            }
        }
        //----------------------------------------------------------------
        // 2) SCF iterations
        //----------------------------------------------------------------
        bool conv_esolver = false;
        this->niter = this->maxniter;
        this->diag_ethr = PARAM.inp.pw_diag_thr;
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
        this->after_scf(ucell, totstep, conv_esolver);
        if (!restart_done && PARAM.inp.mdp.md_restart)
        {
            restart_done = true;
            estep += TD_info::estep_shift % PARAM.inp.estep_per_md;
            if (estep == 0)
            {
                break;
            }
            // mohan add 2026-01-04, change md_nstep!=0 to md_nstep!=1
            if (PARAM.inp.mdp.md_nstep != 1)
            {
                estep -= 1;
            }
        }
    }

    if (PARAM.inp.td_stype != 1 && TD_info::out_current == 1)
    {
        delete velocity_mat;
    }

    ModuleBase::timer::end(this->classname, "runner");
    return;
}

// Output electronic step information
template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::print_step()
{
    std::cout << " -------------------------------------------" << std::endl;
    std::cout << " STEP OF ELECTRON EVOLVE : " << unsigned(totstep)+1 << std::endl;
    std::cout << " -------------------------------------------" << std::endl;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::hamilt2rho_single(UnitCell& ucell,
                                                          const int istep,
                                                          const int iter,
                                                          const double ethr)
{
    module_rt::LowdinStats lowdin_stats;

    const auto merge_lowdin_stats = [](module_rt::LowdinStats& aggregate,
                                       const module_rt::LowdinStats& current,
                                       const int ik) {
        if (!current.valid)
        {
            return;
        }
        const bool aggregate_was_valid = aggregate.valid;
        if (!aggregate_was_valid || current.pre_max_offdiag > aggregate.pre_max_offdiag)
        {
            aggregate.worst_k = ik;
        }
        aggregate.pre_max_diag_deviation
            = std::max(aggregate.pre_max_diag_deviation, current.pre_max_diag_deviation);
        aggregate.pre_max_offdiag
            = std::max(aggregate.pre_max_offdiag, current.pre_max_offdiag);
        if (!aggregate_was_valid)
        {
            aggregate.full_post_verified = current.full_post_verified;
            if (current.full_post_verified)
            {
                aggregate.post_max_diag_deviation = current.post_max_diag_deviation;
                aggregate.post_max_offdiag = current.post_max_offdiag;
            }
        }
        else if (aggregate.full_post_verified != current.full_post_verified)
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::hamilt2rho_single",
                                     "inconsistent post-Lowdin verification state across k points");
        }
        else if (current.full_post_verified)
        {
            aggregate.post_max_diag_deviation
                = std::max(aggregate.post_max_diag_deviation, current.post_max_diag_deviation);
            aggregate.post_max_offdiag
                = std::max(aggregate.post_max_offdiag, current.post_max_offdiag);
        }
        aggregate.lambda_min = std::min(aggregate.lambda_min, current.lambda_min);
        aggregate.lambda_max = std::max(aggregate.lambda_max, current.lambda_max);
        aggregate.max_transform_deviation
            = std::max(aggregate.max_transform_deviation,
                       current.max_transform_deviation);
        aggregate.active_bands_min
            = std::min(aggregate.active_bands_min, current.active_bands_min);
        aggregate.active_bands_max
            = std::max(aggregate.active_bands_max, current.active_bands_max);
        aggregate.total_bands = std::max(aggregate.total_bands, current.total_bands);
        aggregate.elapsed_seconds += current.elapsed_seconds;
        aggregate.valid = true;
    };

    const auto& input = PARAM.inp;
    const bool verify_full_post
        = module_rt::should_verify_lowdin_post(istep, input.td_lowdin_verify_freq);

    // Update the moving spatial gauge
    if (use_td_moving_gauge)
    {
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->update_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (PARAM.inp.init_wfc == "file")
    {
        if (istep >= TD_info::estep_shift + 1)
        {
            lowdin_stats = module_rt::Evolve_elec<Device>::solve_psi(
                istep,
                PARAM.inp.nbands,
                PARAM.globalv.nlocal,
                this->kv.get_nks(),
                static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                this->pv,
                this->psi,
                this->psi_laststep,
                (this->previous_midphase_ready ? this->hk_previous_midphase
                                               : this->Hk_laststep),
                (this->previous_midphase_ready ? this->sk_previous_midphase
                                               : this->Sk_laststep),
                this->pelec->ekb,
                this->pelec->wg,
                input.td_occupation_threshold,
                GlobalV::ofs_running,
                PARAM.inp.propagator,
                use_tensor,
                use_lapack,
                this->td_mg_,
                &ucell,
                this->kv.kvec_d,
                use_td_moving_gauge,
                verify_full_post);
        }
        this->weight_dm_rho(ucell);
    }
    else if (istep >= 1)
    {
        lowdin_stats = module_rt::Evolve_elec<Device>::solve_psi(
            istep,
            PARAM.inp.nbands,
            PARAM.globalv.nlocal,
            this->kv.get_nks(),
            static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
            this->pv,
            this->psi,
            this->psi_laststep,
            (this->previous_midphase_ready ? this->hk_previous_midphase
                                           : this->Hk_laststep),
            (this->previous_midphase_ready ? this->sk_previous_midphase
                                           : this->Sk_laststep),
            this->pelec->ekb,
            this->pelec->wg,
            input.td_occupation_threshold,
            GlobalV::ofs_running,
            PARAM.inp.propagator,
            use_tensor,
            use_lapack,
            this->td_mg_,
            &ucell,
            this->kv.kvec_d,
            use_td_moving_gauge,
            verify_full_post);
        this->weight_dm_rho(ucell);
    }
    else
    {
        // For the first step, do normal SCF calculation to get initial state
        this->pelec->f_en.eband = 0.0;
        this->pelec->f_en.demet = 0.0;
        if (this->psi != nullptr)
        {
            bool skip_charge = PARAM.inp.calculation == "nscf" ? true : false;
            hsolver::HSolverLCAO<std::complex<double>> hsolver_lcao_obj(&this->pv, PARAM.inp.ks_solver);
            hsolver_lcao_obj.solve(static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                                   this->psi[0],
                                   this->pelec,
                                   *this->dmat.dm,
                                   this->chr,
                                   PARAM.inp.nspin,
                                   skip_charge);

            // The ground-state eigensolver should already produce an
            // S-orthonormal subspace. Apply the same occupied-subspace
            // projector here so the initial density and RT propagation obey
            // the same active-space M=I invariant. Empty columns remain as
            // initialized by the eigensolver and are not evolved later.
            if (!use_tensor)
            {
#ifdef __MPI
                for (int ik = 0; ik < this->kv.get_nks(); ++ik)
                {
                    this->psi->fix_k(ik);
                    this->p_hamilt->updateHk(ik);
                    hamilt::MatrixBlock<std::complex<double>> h_mat;
                    hamilt::MatrixBlock<std::complex<double>> s_mat;
                    static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)
                        ->matrix(h_mat, s_mat);
                    const int active_bands
                        = module_rt::active_band_count(this->pelec->wg,
                                                       ik,
                                                       PARAM.inp.nbands,
                                                       input.td_occupation_threshold);
                    if (active_bands <= 0)
                    {
                        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::hamilt2rho_single",
                                                 "no occupied band is available after initial SCF");
                    }
                    module_rt::LowdinStats k_stats
                        = module_rt::norm_psi(&this->pv,
                                              active_bands,
                                              PARAM.globalv.nlocal,
                                              s_mat.p,
                                              this->psi->get_pointer(),
                                              GlobalV::ofs_running,
                                              0,
                                              true);
                    k_stats.active_bands_min = active_bands;
                    k_stats.active_bands_max = active_bands;
                    k_stats.total_bands = PARAM.inp.nbands;
                    merge_lowdin_stats(lowdin_stats, k_stats, ik);
                }
                this->weight_dm_rho(ucell);
#endif
            }
        }
    }

    if (lowdin_stats.valid && GlobalV::MY_RANK == 0)
    {
        const std::string filename
            = PARAM.globalv.global_out_dir + "lowdin_orthonormalization.txt";
        std::ofstream fout(filename, std::ios::app);
        if (!fout)
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::hamilt2rho_single",
                                     "cannot open lowdin_orthonormalization.txt");
        }
        fout << std::setprecision(16) << std::scientific;
        if (fout.tellp() == std::streampos(0))
        {
            fout << "# step scf_iter worst_pre_offdiag_k"
                 << " active_bands_min active_bands_max total_bands"
                 << " pre_max_diag_deviation pre_max_offdiag"
                 << " post_max_diag_deviation post_max_offdiag"
                 << " full_post_verified"
                 << " lambda_min lambda_max max_transform_deviation"
                 << " elapsed_seconds"
                 << std::endl;
        }
        fout << istep + 1
             << " " << iter
             << " " << lowdin_stats.worst_k
             << " " << lowdin_stats.active_bands_min
             << " " << lowdin_stats.active_bands_max
             << " " << lowdin_stats.total_bands
             << " " << lowdin_stats.pre_max_diag_deviation
             << " " << lowdin_stats.pre_max_offdiag
             << " " << lowdin_stats.post_max_diag_deviation
             << " " << lowdin_stats.post_max_offdiag
             << " " << static_cast<int>(lowdin_stats.full_post_verified)
             << " " << lowdin_stats.lambda_min
             << " " << lowdin_stats.lambda_max
             << " " << lowdin_stats.max_transform_deviation
             << " " << lowdin_stats.elapsed_seconds
             << std::endl;
    }

    // Symmetrize the charge density only for ground state
    if (istep <= 1)
    {
        Symmetry_rho::symmetrize_rho(PARAM.inp.nspin, this->chr, this->pw_rho, ucell.symm);
    }
#ifdef __EXX
    if (GlobalC::exx_info.info_ri.real_number)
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
    // Print occupation of each band
    if (iter == 1 && istep <= 2)
    {
        GlobalV::ofs_running << " k-point  State   Occupations" << std::endl;
        GlobalV::ofs_running << std::setiosflags(std::ios::showpoint);
        GlobalV::ofs_running << std::left;
        std::setprecision(6);
        for (int ik = 0; ik < this->kv.get_nks(); ik++)
        {
            for (int ib = 0; ib < PARAM.inp.nbands; ib++)
            {
                GlobalV::ofs_running << " " << std::setw(9) << ik + 1 << std::setw(8) << ib + 1 << std::setw(12)
                                     << this->pelec->wg(ik, ib) << std::endl;
            }
        }
        GlobalV::ofs_running << std::endl;
    }

    ESolver_KS_LCAO<std::complex<double>, TR>::iter_finish(ucell, istep, iter, conv_esolver);

    // Store wave function, Hamiltonian and Overlap matrix, to be used in next time step
    // Store when converged or reach max iteration
    bool force_save = conv_esolver || (iter == this->maxniter);
    this->store_h_s_psi(ucell, istep, iter, force_save);

    // Calculate energy-density matrix for RT-TDDFT
    if (conv_esolver && estep == estep_max - 1 && istep >= (PARAM.inp.init_wfc == "file" ? 0 : 1)
        && PARAM.inp.td_edm == 0 && PARAM.inp.td_stype != 2)
    {
        if (use_tensor && use_lapack)
        {
            elecstate::cal_edm_tddft_tensor_lapack<Device>(
                this->pv,
                this->dmat,
                this->kv,
                static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
        else
        {
            elecstate::cal_edm_tddft(this->pv,
                                     this->dmat,
                                     this->kv,
                                     static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::store_h_s_psi(UnitCell& ucell,
                                                      const int istep,
                                                      const int iter,
                                                      const bool conv_esolver)
{
    const int nbands = PARAM.inp.nbands;
    const int nlocal = PARAM.globalv.nlocal;

    // Store wave function, Hamiltonian and Overlap matrix
    if (conv_esolver)
    {
        if (PARAM.inp.td_stype == 2)
        {
            auto* hamilt_lcao
                = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(
                    this->p_hamilt);
            this->cache_bare_endpoint_matrices(hamilt_lcao);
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
        if (this->Hk_laststep.NumElements() != len_HS_all)
        {
            this->Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                           ct_device_type_hs,
                                           ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
            this->Hk_laststep.zero();
        }

        // Allocate memory for Sk_laststep, if (use_tensor && use_lapack), should be global
        if (this->Sk_laststep.NumElements() != len_HS_all)
        {
            this->Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                           ct_device_type_hs,
                                           ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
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

            // Store H and S matrices to Hk_laststep and Sk_laststep
            if (use_tensor && use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                std::complex<double>* h_ptr = nullptr;
                std::complex<double>* s_ptr = nullptr;

                // Define containers for gathered data (only needed for multi-process)
                module_rt::Matrix_g<std::complex<double>> h_mat_g;
                module_rt::Matrix_g<std::complex<double>> s_mat_g;

                if (num_procs == 1)
                {
                    // Single process: directly point to local data without gather
                    h_ptr = h_mat.p;
                    s_ptr = s_mat.p;
                }
                else
                {
                    // Multiple processes: gather data to the root process (myid == 0) and point to the gathered data
                    module_rt::gatherMatrix(myid, 0, h_mat, h_mat_g);
                    module_rt::gatherMatrix(myid, 0, s_mat, s_mat_g);
                    if (myid == 0)
                    {
                        h_ptr = h_mat_g.p.get();
                        s_ptr = s_mat_g.p.get();
                    }
                }

                // Only the root process (myid == 0) performs the copy
                if (myid == 0 && h_ptr != nullptr && s_ptr != nullptr)
                {
                    BlasConnector::copy(len_HS_ik,
                                        h_ptr,
                                        1,
                                        this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                        1);
                    BlasConnector::copy(len_HS_ik,
                                        s_ptr,
                                        1,
                                        this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                        1);
                }
#endif
            }
            else
            {
                BlasConnector::copy(len_HS_ik,
                                    h_mat.p,
                                    1,
                                    this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                    1);
                BlasConnector::copy(len_HS_ik,
                                    s_mat.p,
                                    1,
                                    this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                    1);
            } // end use_tensor
        } // end ik
    } // conv_esolver
}

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::same_hcontainer_structure(
    const hamilt::HContainer<TR>* lhs,
    const hamilt::HContainer<TR>* rhs) const
{
    if (lhs == nullptr || rhs == nullptr
        || lhs->size_atom_pairs() != rhs->size_atom_pairs())
    {
        return false;
    }

    for (std::size_t iap = 0; iap < lhs->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<TR>& lhs_pair = lhs->get_atom_pair(iap);
        const hamilt::AtomPair<TR>& rhs_pair = rhs->get_atom_pair(iap);
        if (lhs_pair.get_atom_i() != rhs_pair.get_atom_i()
            || lhs_pair.get_atom_j() != rhs_pair.get_atom_j()
            || lhs_pair.get_R_size() != rhs_pair.get_R_size()
            || lhs_pair.get_size() != rhs_pair.get_size())
        {
            return false;
        }
        for (std::size_t ir = 0; ir < lhs_pair.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> lhs_r = lhs_pair.get_R_index(ir);
            const ModuleBase::Vector3<int> rhs_r = rhs_pair.get_R_index(ir);
            if (lhs_r.x != rhs_r.x || lhs_r.y != rhs_r.y
                || lhs_r.z != rhs_r.z)
            {
                return false;
            }
        }
    }
    return true;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::cache_bare_endpoint_matrices(
    hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao)
{
    if (hamilt_lcao == nullptr)
    {
        return;
    }

    hamilt::HContainer<TR>* current_hr = hamilt_lcao->getHR();
    const hamilt::HContainer<TR>* current_sr = hamilt_lcao->getSR();
    if (current_hr == nullptr || current_sr == nullptr)
    {
        return;
    }

    const bool reuse = this->same_hcontainer_structure(this->hr_previous.get(),
                                                       current_hr)
                       && this->same_hcontainer_structure(
                           this->sr_previous.get(),
                           current_sr);
    if (!reuse)
    {
        this->hr_previous
            = std::make_unique<hamilt::HContainer<TR>>(*current_hr);
        this->sr_previous
            = std::make_unique<hamilt::HContainer<TR>>(*current_sr);
    }

    // HContainer's copy operation is used only to reproduce its distributed
    // structure. Clearing before add() makes the value-copy semantics
    // irrelevant and lets the same allocation be reused on every later step.
    this->hr_previous->set_zero();
    this->sr_previous->set_zero();
    this->hr_previous->add(*current_hr);
    this->sr_previous->add(*current_sr);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_previous_endpoint_at_midpoint(
    hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao)
{
    this->previous_midphase_ready = false;
    if (PARAM.inp.td_stype != 2 || hamilt_lcao == nullptr
        || this->hr_previous == nullptr || this->sr_previous == nullptr)
    {
        return;
    }

    const int nks = this->kv.get_nks();
    const int nlocal = PARAM.globalv.nlocal;
    const int local_matrix_size = this->pv.nloc;
    const int stored_matrix_size
        = use_tensor && use_lapack ? nlocal * nlocal : local_matrix_size;
    const int stored_total_size = nks * stored_matrix_size;

    if (this->hk_previous_midphase.NumElements() != stored_total_size)
    {
        this->hk_previous_midphase
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                         ct_device_type_hs,
                         ct::TensorShape({nks, stored_matrix_size}));
        this->hk_previous_midphase.zero();
    }
    if (this->sk_previous_midphase.NumElements() != stored_total_size)
    {
        this->sk_previous_midphase
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                         ct_device_type_hs,
                         ct::TensorShape({nks, stored_matrix_size}));
        this->sk_previous_midphase.zero();
    }

    const bool column_major
        = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(PARAM.inp.ks_solver);
    const int local_leading_dimension
        = column_major ? this->pv.get_row_size() : this->pv.get_col_size();
    const int matrix_layout = column_major ? 1 : 0;
    const auto& midpoint_phase = this->td_p->get_phase_hybrid();
    std::vector<std::complex<double>> local_h(local_matrix_size,
                                               {0.0, 0.0});
    std::vector<std::complex<double>> local_s(local_matrix_size,
                                               {0.0, 0.0});

#ifdef __MPI
    std::vector<std::complex<double>> global_h;
    std::vector<std::complex<double>> global_s;
    int global_descriptor[9] = {};
    int rank = 0;
    if (use_tensor && use_lapack)
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        global_h.resize(stored_matrix_size);
        global_s.resize(stored_matrix_size);
        global_descriptor[0] = 1;
        global_descriptor[1] = this->pv.desc[1];
        global_descriptor[2] = nlocal;
        global_descriptor[3] = nlocal;
        global_descriptor[4] = nlocal;
        global_descriptor[5] = nlocal;
        global_descriptor[6] = 0;
        global_descriptor[7] = 0;
        global_descriptor[8] = nlocal;
    }
#endif

    for (int ik = 0; ik < nks; ++ik)
    {
        std::fill(local_h.begin(), local_h.end(),
                  std::complex<double>(0.0, 0.0));
        std::fill(local_s.begin(), local_s.end(),
                  std::complex<double>(0.0, 0.0));
        module_rt::folding_HR_td(*this->hr_previous,
                                 local_h.data(),
                                 this->kv.kvec_d[ik],
                                 TD_info::cart_At,
                                 midpoint_phase,
                                 local_leading_dimension,
                                 matrix_layout);
        module_rt::folding_HR_td(*this->sr_previous,
                                 local_s.data(),
                                 this->kv.kvec_d[ik],
                                 TD_info::cart_At,
                                 midpoint_phase,
                                 local_leading_dimension,
                                 matrix_layout);

        std::complex<double>* stored_h
            = this->hk_previous_midphase.template data<std::complex<double>>()
              + ik * stored_matrix_size;
        std::complex<double>* stored_s
            = this->sk_previous_midphase.template data<std::complex<double>>()
              + ik * stored_matrix_size;

        if (use_tensor && use_lapack)
        {
#ifdef __MPI
            Cpxgemr2d(nlocal,
                      nlocal,
                      local_h.data(),
                      1,
                      1,
                      this->pv.desc,
                      global_h.data(),
                      1,
                      1,
                      global_descriptor,
                      this->pv.desc[1]);
            Cpxgemr2d(nlocal,
                      nlocal,
                      local_s.data(),
                      1,
                      1,
                      this->pv.desc,
                      global_s.data(),
                      1,
                      1,
                      global_descriptor,
                      this->pv.desc[1]);
            if (rank == 0)
            {
                BlasConnector::copy(stored_matrix_size,
                                    global_h.data(),
                                    1,
                                    stored_h,
                                    1);
                BlasConnector::copy(stored_matrix_size,
                                    global_s.data(),
                                    1,
                                    stored_s,
                                    1);
            }
#else
            BlasConnector::copy(stored_matrix_size,
                                local_h.data(),
                                1,
                                stored_h,
                                1);
            BlasConnector::copy(stored_matrix_size,
                                local_s.data(),
                                1,
                                stored_s,
                                1);
#endif
        }
        else
        {
            BlasConnector::copy(stored_matrix_size,
                                local_h.data(),
                                1,
                                stored_h,
                                1);
            BlasConnector::copy(stored_matrix_size,
                                local_s.data(),
                                1,
                                stored_s,
                                1);
        }
    }

    this->previous_midphase_ready = true;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::after_scf(UnitCell& ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_LCAO_TDDFT", "after_scf");
    ModuleBase::timer::start(this->classname, "after_scf");

    ESolver_KS_LCAO<std::complex<double>, TR>::after_scf(ucell, istep, conv_esolver);

    // Output energy for sub-loop (electronic step)
    std::cout << " Potential (Ry): " << std::setprecision(15) << this->pelec->f_en.etot << std::endl;

    // Diagnose the propagated coefficients with the actual endpoint overlap.
    // This is intentionally outside evolve_psi: it runs once per electronic
    // step and does not modify either the coefficients or the Hamiltonian.
    if (PARAM.inp.out_current_components && !use_tensor)
    {
#ifdef __MPI
        int worst_diag_k = -1;
        int worst_offdiag_k = -1;
        int worst_initial_occ_oo_k = -1;
        int worst_initial_occ_ou_k = -1;
        int worst_zero_weight_uu_k = -1;
        int worst_trace_real_k = -1;
        int worst_trace_imag_k = -1;
        module_rt::PsiMetric endpoint_metric;

        for (int ik = 0; ik < this->kv.get_nks(); ++ik)
        {
            this->psi->fix_k(ik);
            this->p_hamilt->updateHk(ik);
            hamilt::MatrixBlock<std::complex<double>> h_mat;
            hamilt::MatrixBlock<std::complex<double>> s_mat;
            static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)->matrix(h_mat, s_mat);

            // RT-TDDFT retains the initial orbital occupation weights. Physical
            // excitation is carried by the evolved orbitals, not by reassigned
            // wg values, so this mask labels the fixed initial-occupation
            // sectors throughout the trajectory.
            std::vector<bool> initial_occupied(PARAM.inp.nbands, false);
            for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
            {
                initial_occupied[ib] = this->pelec->wg(ik, ib) > ModuleBase::threshold_wg;
            }

            const module_rt::PsiMetric k_metric
                = module_rt::measure_psi_metric(&this->pv,
                                                PARAM.inp.nbands,
                                                PARAM.globalv.nlocal,
                                                s_mat.p,
                                                this->psi->get_pointer(),
                                                initial_occupied);
            if (k_metric.max_diag_deviation > endpoint_metric.max_diag_deviation)
            {
                endpoint_metric.max_diag_deviation = k_metric.max_diag_deviation;
                worst_diag_k = ik;
            }
            if (k_metric.max_offdiag > endpoint_metric.max_offdiag)
            {
                endpoint_metric.max_offdiag = k_metric.max_offdiag;
                worst_offdiag_k = ik;
            }
            if (k_metric.max_offdiag_initial_occ_oo
                > endpoint_metric.max_offdiag_initial_occ_oo)
            {
                endpoint_metric.max_offdiag_initial_occ_oo
                    = k_metric.max_offdiag_initial_occ_oo;
                worst_initial_occ_oo_k = ik;
            }
            if (k_metric.max_offdiag_initial_occ_ou
                > endpoint_metric.max_offdiag_initial_occ_ou)
            {
                endpoint_metric.max_offdiag_initial_occ_ou
                    = k_metric.max_offdiag_initial_occ_ou;
                worst_initial_occ_ou_k = ik;
            }
            if (k_metric.max_offdiag_zero_weight_uu
                > endpoint_metric.max_offdiag_zero_weight_uu)
            {
                endpoint_metric.max_offdiag_zero_weight_uu
                    = k_metric.max_offdiag_zero_weight_uu;
                worst_zero_weight_uu_k = ik;
            }
            if (std::abs(k_metric.trace_real_deviation)
                > std::abs(endpoint_metric.trace_real_deviation))
            {
                endpoint_metric.trace_real_deviation = k_metric.trace_real_deviation;
                worst_trace_real_k = ik;
            }
            if (std::abs(k_metric.trace_imag) > std::abs(endpoint_metric.trace_imag))
            {
                endpoint_metric.trace_imag = k_metric.trace_imag;
                worst_trace_imag_k = ik;
            }
        }

        if (GlobalV::MY_RANK == 0)
        {
            const std::string filename = PARAM.globalv.global_out_dir + "overlap_metric_endpoint.txt";
            std::ofstream fout(filename, std::ios::app);
            if (!fout)
            {
                ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::after_scf",
                                         "cannot open overlap_metric_endpoint.txt");
            }
            fout << std::setprecision(16) << std::scientific;
            if (fout.tellp() == std::streampos(0))
            {
                fout << "# step"
                     << " worst_diag_k max_diag_deviation"
                     << " worst_offdiag_k max_offdiag"
                     << " worst_trace_real_k trace_real_deviation"
                     << " worst_trace_imag_k trace_imag"
                     << " worst_initial_occ_oo_k max_offdiag_initial_occ_oo"
                     << " worst_initial_occ_ou_k max_offdiag_initial_occ_ou"
                     << " worst_zero_weight_uu_k max_offdiag_zero_weight_uu"
                     << std::endl;
            }
            fout << istep + 1
                 << " " << worst_diag_k << " " << endpoint_metric.max_diag_deviation
                 << " " << worst_offdiag_k << " " << endpoint_metric.max_offdiag
                 << " " << worst_trace_real_k << " " << endpoint_metric.trace_real_deviation
                 << " " << worst_trace_imag_k << " " << endpoint_metric.trace_imag
                 << " " << worst_initial_occ_oo_k
                 << " " << endpoint_metric.max_offdiag_initial_occ_oo
                 << " " << worst_initial_occ_ou_k
                 << " " << endpoint_metric.max_offdiag_initial_occ_ou
                 << " " << worst_zero_weight_uu_k
                 << " " << endpoint_metric.max_offdiag_zero_weight_uu
                 << std::endl;
        }
#endif
    }

    // Output dipole, current, etc.
    auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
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
                                 this->exx_nao);

    if (bp)
    {
        //std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Berry phase calculation");
        // additional step before calling macroscopic_polarization
        bp->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max, this->psi, this->pw_rho, this->pw_wfc, this->kv);
        //std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Berry phase calculation");
    }

    ModuleBase::timer::end(this->classname, "after_scf");
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::weight_dm_rho(const UnitCell& ucell)
{
    if (PARAM.inp.ocp == 1)
    {
        elecstate::fixed_weights(PARAM.inp.ocp_kb,
                                 PARAM.inp.nbands,
                                 PARAM.inp.nelec,
                                 this->pelec->klist,
                                 this->pelec->wg,
                                 this->pelec->skip_weights);
    }

    // Calculate Eband energy
    elecstate::calEBand(this->pelec->ekb, this->pelec->wg, this->pelec->f_en);

    elecstate::cal_dm_psi(this->dmat.dm->get_paraV_pointer(), this->pelec->wg, this->psi[0], *this->dmat.dm);
    if (PARAM.inp.td_stype == 2)
    {
        this->dmat.dm->cal_DMR_td(td_p->get_phase_hybrid_end(),
                                  TD_info::cart_At_end);
    }
    else
    {
        this->dmat.dm->cal_DMR();
    }

    // get the real-space charge density, mohan add 2025-10-24
    LCAO_domain::dm2rho(this->dmat.dm->get_DMR_vector(), PARAM.inp.nspin, &this->chr);
}

template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_GPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace ModuleESolver
