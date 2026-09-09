#include "esolver_ks_lcao_tddft.h"
#include "source_lcao/module_rt/boundary_fix.h"
#include "source_lcao/module_rt/td_folding.h"

//----------------IO-----------------
#include "source_base/global_variable.h"
#include "source_io/module_ctrl/ctrl_output_td.h"
#include "source_io/module_current/td_current_io.h"
#include "source_io/module_hs/write_HS_R.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_wf/write_wfc_nao.h"
//------LCAO HSolver ElecState-------
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/symmetry_rho.h"
#include "source_estate/module_dm/cal_dm_psi.h"
#include "source_estate/module_dm/cal_edm_tddft.h"
#include "source_estate/module_pot/H_TDDFT_pw.h"
#include "source_hsolver/hsolver_lcao.h"
#include "source_lcao/module_rt/evolve_elec.h"
#include "source_lcao/module_rt/norm_psi.h"
#include "source_lcao/module_rt/td_observable_sampling.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_base/constants.h"
#ifdef __EXX
#include "source_lcao/module_ri/Exx_LRI_interface.h"
#include "source_lcao/module_ri/RI_2D_Comm.h"
#endif

#include <iomanip>
#include <fstream>
#include <functional>
#include <sstream>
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

    // The initial MD call contains the common zero-field setup and its first
    // self-consistent solve. Keep that one-off cost visible for restart/reuse
    // studies, separately from the aggregate propagation timer.
    const bool is_step0 = (istep == 0);
    if (is_step0)
    {
        ModuleBase::timer::start(this->classname, "td_step0_total");
    }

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
        const bool is_first_electronic_step = is_step0 && (estep == 0);
        if (is_first_electronic_step)
        {
            ModuleBase::timer::start(this->classname, "td_step0_propagation");
        }
        // This excludes output-only work in after_scf, so the timer table can
        // distinguish electronic propagation/SCF cost from observables.
        ModuleBase::timer::start(this->classname, "td_propagation");
        // calculate total time step
        this->totstep++;
        this->print_step();
        // update At
        if (PARAM.inp.td_stype > 0)
        {
            elecstate::H_TDDFT_pw::update_At(this->totstep);
            td_p->cal_cart_At(elecstate::H_TDDFT_pw::At_left,
                              elecstate::H_TDDFT_pw::At,
                              elecstate::H_TDDFT_pw::At_end);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ax(t)", TD_info::cart_At[0]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ay(t)", TD_info::cart_At[1]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Az(t)", TD_info::cart_At[2]);
        }

        this->prepare_previous_endpoint_at_midpoint(ucell, hamilt_lcao);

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

        ModuleBase::timer::end(this->classname, "td_propagation");
        if (is_first_electronic_step)
        {
            ModuleBase::timer::end(this->classname, "td_step0_propagation");
        }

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

    if (is_step0)
    {
        ModuleBase::timer::end(this->classname, "td_step0_total");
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
    const auto& input = PARAM.inp;
    std::function<void(int, std::complex<double>*)> endpoint_h_augmenter;
#ifdef __EXX
    if (PARAM.inp.td_stype == 2
        && this->exx_nao.exc != nullptr && this->exx_nao.exc->is_exx_enabled()
        && !this->exx_nao.exc->get_Hexxs().empty())
    {
        endpoint_h_augmenter = [this, &ucell](const int ik, std::complex<double>* hk)
        {
            RI_2D_Comm::add_Hexx_td(ucell,
                                    this->kv,
                                    ik,
                                    this->exx_nao.exc->get_hybrid_alpha(),
                                    this->exx_nao.exc->get_Hexxs(),
                                    this->pv,
                                    TD_info::cart_At_end,
                                    TD_info::td_vel_op->get_phase_hybrid_end(),
                                    hk);
        };
    }
#endif
    const std::function<void(int, std::complex<double>*)>* endpoint_h_augmenter_ptr
        = endpoint_h_augmenter ? &endpoint_h_augmenter : nullptr;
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
            module_rt::Evolve_elec<Device>::solve_psi(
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
                endpoint_h_augmenter_ptr);
        }
        this->weight_dm_rho(ucell);
    }
    else if (istep >= 1)
    {
        module_rt::Evolve_elec<Device>::solve_psi(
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
            endpoint_h_augmenter_ptr);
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
                    const std::vector<bool> active_mask
                        = module_rt::active_band_mask(this->pelec->wg,
                                                      ik,
                                                      PARAM.inp.nbands,
                                                      input.td_occupation_threshold);
                    if (active_bands <= 0)
                    {
                        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::hamilt2rho_single",
                                                 "no occupied band is available after initial SCF");
                    }
                    module_rt::norm_psi(&this->pv,
                                        active_bands,
                                        PARAM.globalv.nlocal,
                                        s_mat.p,
                                        this->psi->get_pointer(),
                                        GlobalV::ofs_running,
                                        0,
                                        &active_mask);
                }
                this->weight_dm_rho(ucell);
#endif
            }
        }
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
        this->hr_previous.reset(new hamilt::HContainer<TR>(*current_hr));
        this->sr_previous.reset(new hamilt::HContainer<TR>(*current_sr));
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
    const UnitCell& ucell,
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

#ifdef __EXX
        // hr_previous stores the local/semi-local real-space Hamiltonian.
        // TD EXX is normally attached later at H(k), so add the accepted
        // left-endpoint EXX here before this cached endpoint enters the
        // midpoint average.
        if (this->exx_nao.exc != nullptr && this->exx_nao.exc->is_exx_enabled()
            && !this->exx_nao.exc->get_Hexxs().empty())
        {
            RI_2D_Comm::add_Hexx_td(ucell,
                                    this->kv,
                                    ik,
                                    this->exx_nao.exc->get_hybrid_alpha(),
                                    this->exx_nao.exc->get_Hexxs(),
                                    this->pv,
                                    TD_info::cart_At,
                                    midpoint_phase,
                                    local_h.data());
        }
#endif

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

    // Output dipole, current, etc.
    auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);

    if (PARAM.inp.out_td_projection_data)
    {
        ModuleBase::timer::start(this->classname, "td_projection_output");
        if (PARAM.inp.nspin != 1)
        {
            ModuleBase::WARNING_QUIT("ESolver_LCAO_TDDFT::after_scf",
                                     "out_td_projection_data currently supports nspin=1 only");
        }

        if (istep == 0)
        {
            const double reference_tolerance = 1.0e-12;
            if (TD_info::cart_At_end.norm() > reference_tolerance
                || elecstate::H_TDDFT_pw::Et.norm() > reference_tolerance)
            {
                ModuleBase::WARNING_QUIT(
                    "ESolver_LCAO_TDDFT::after_scf",
                    "TD projection reference at electronic step 0 is not a zero-A, zero-E ground state");
            }

            hamilt::HContainer<std::complex<double>> full_hR(&this->pv);
            ModuleIO::sum_HR(ucell,
                             this->pv,
                             this->kv,
                             hamilt_lcao->getHR(),
                             &full_hR,
                             this->exx_nao);
            std::vector<hamilt::HContainer<std::complex<double>>*> full_hR_vec
                = {&full_hR};
            ModuleIO::write_matrix_r("td_projection_ref_h",
                                     "Complete zero-field reference H(R)",
                                     full_hR_vec,
                                     &ucell,
                                     17,
                                     this->pv,
                                     false,
                                     ucell.get_iat2iwt(),
                                     ucell.nat,
                                     0);

            std::vector<hamilt::HContainer<TR>*> sR_vec
                = {const_cast<hamilt::HContainer<TR>*>(hamilt_lcao->getSR())};
            ModuleIO::write_matrix_r("td_projection_ref_s",
                                     "Zero-field reference S(R)",
                                     sR_vec,
                                     &ucell,
                                     17,
                                     this->pv,
                                     false,
                                     ucell.get_iat2iwt(),
                                     ucell.nat,
                                     0);
        }

        const bool in_snapshot_window
            = istep >= PARAM.inp.out_td_projection_start
              && (PARAM.inp.out_td_projection_end < 0
                  || istep <= PARAM.inp.out_td_projection_end);
        const bool at_snapshot_frequency
            = (istep - PARAM.inp.out_td_projection_start)
                  % PARAM.inp.out_td_projection_freq
              == 0;
        if (in_snapshot_window && at_snapshot_frequency)
        {
            ModuleIO::write_wfc_nao(2,
                                    false,
                                    this->psi[0],
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.kvec_c,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    this->pv,
                                    PARAM.inp.nspin,
                                    istep);

            if (GlobalV::MY_RANK == 0)
            {
                const std::string metadata_file
                    = PARAM.globalv.global_out_dir + "td_projection_snapshots.dat";
                std::ofstream metadata;
                metadata.open(metadata_file,
                              istep == PARAM.inp.out_td_projection_start
                                  ? std::ios::out
                                  : std::ios::app);
                if (istep == PARAM.inp.out_td_projection_start)
                {
                    metadata << "# step time_fs Aend_x_au Aend_y_au Aend_z_au "
                                "Eend_x_Ry_per_bohr Eend_y_Ry_per_bohr Eend_z_Ry_per_bohr "
                                "occupation_threshold\n";
                }
                metadata << std::scientific << std::setprecision(17)
                         << istep << " " << istep * PARAM.inp.td_dt << " "
                         << TD_info::cart_At_end[0] << " "
                         << TD_info::cart_At_end[1] << " "
                         << TD_info::cart_At_end[2] << " "
                         << elecstate::H_TDDFT_pw::Et[0] << " "
                         << elecstate::H_TDDFT_pw::Et[1] << " "
                         << elecstate::H_TDDFT_pw::Et[2] << " "
                         << PARAM.inp.td_occupation_threshold << "\n";
            }
        }
        ModuleBase::timer::end(this->classname, "td_projection_output");
    }

    const bool sample_td_observables
        = module_rt::should_sample_td_observable(istep,
                                                 PARAM.inp.td_dt,
                                                 PARAM.inp.td_observable_interval,
                                                 PARAM.inp.td_observable_dense_interval,
                                                 PARAM.inp.td_observable_dense_start,
                                                 PARAM.inp.td_observable_dense_end);

    if (sample_td_observables)
    {
        if (GlobalV::MY_RANK == 0)
        {
            std::ostringstream sample_marker;
            sample_marker << std::scientific << std::setprecision(17)
                          << "TD_OBSERVABLE_SAMPLE step " << istep
                          << " time_fs " << static_cast<double>(istep) * PARAM.inp.td_dt
                          << '\n';
            GlobalV::ofs_running << sample_marker.str();
        }
        ModuleBase::timer::start(this->classname, "td_observable_output");
    }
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
                                 sample_td_observables);
    if (sample_td_observables)
    {
        ModuleBase::timer::end(this->classname, "td_observable_output");
    }

    if (bp && sample_td_observables)
    {
        ModuleBase::timer::start(this->classname, "td_berry_phase_output");
        //std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Berry phase calculation");
        // additional step before calling macroscopic_polarization
        bp->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max, this->psi, this->pw_rho, this->pw_wfc, this->kv);
        //std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Berry phase calculation");
        ModuleBase::timer::end(this->classname, "td_berry_phase_output");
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
