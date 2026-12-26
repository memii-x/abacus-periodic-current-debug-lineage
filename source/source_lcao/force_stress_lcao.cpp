#include "force_stress_lcao.h"
#include "source_lcao/module_rt/zone_policy.h"

#include <cstdlib>
#include <cstring>
#include <new>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <chrono>
#include <cmath>
#include <sstream>
#include <iostream>
#include "source_pw/module_pwdft/force_phases.h"
#include <memory>
#include <string>

#include "force_stress_assemble.h"
#include "force_stress_terms.h"

#include "source_basis/module_nao/two_center_bundle.h"
#include "source_base/parallel_reduce.h"
#include "source_pw/module_pwdft/dftu_base.h" //Quxin add for DFT+U on 20201029
#include "source_lcao/module_dftu/dftu_nao_fs_k.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_parameter/parameter.h"
// new
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_pot/h_tddft_pw.h"       // Taoni add 2025-02-20
#include "source_estate/module_pot/efield.h"           // liuyu add 2022-05-18
#include "source_estate/module_pot/gatefield.h"        // liuyu add 2022-09-13
#include "source_hamilt/module_surchem/surchem.h" //sunml add 2022-08-10
#include "source_hamilt/module_vdw/vdw.h"
#ifdef __MLALGO
#include "source_lcao/module_deepks/lcao_deepks.h"    //caoyu add for deepks 2021-06-03
#include "source_lcao/module_deepks/lcao_deepks_io.h" // mohan add 2024-07-22
#include "source_lcao/module_deepks/deepks_force.h"
#endif
#include "source_lcao/module_dftu/dftu_nao_adj.h"
#include "source_lcao/module_dftu/dftu_nao_fs_r.h"
#include "source_lcao/module_operator_lcao/dspin_lcao.h"
#include "source_lcao/module_operator_lcao/nonlocal.h"
#include "source_lcao/module_operator_lcao/ekinetic.h"
#include "source_lcao/module_operator_lcao/overlap.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_lcao/pulay_fs.h"
#include "source_lcao/module_rt/force_rt_overlap.h"
#include "source_lcao/module_rt/td_info.h"

#if defined(__MPI) && defined(__MKL)
#include "module_rt/link_gradient.h"
namespace
{
using Complex = std::complex<double>;
std::vector<int> static_hg_occupied(const elecstate::ElecState* pelec, const K_Vectors& kv, const int nspin)
{
    const int channels = nspin == 2 ? 2 : 1;
    const int spatial_points = kv.get_nks() / channels;
    std::vector<int> occupied(channels, 0);
    for (int spin = 0; spin < channels; ++spin)
    {
        const int first = spin * spatial_points;
        int o = 0;
        while (o < pelec->wg.nc && pelec->wg(first, o) > 0.5 * kv.wk[first])
        {
            ++o;
        }
        occupied[spin] = o;
    }
    return occupied;
}

void stationary_links(UnitCell& cell,
                      const Grid_Driver& gd,
                      Parallel_Orbitals& pv,
                      const LCAO_Orbitals& orb,
                      const K_Vectors& kv,
                      const psi::Psi<Complex>& psi,
                      TD_info& td,
                      hamilt::Hamilt<Complex>& ham,
                      const ModuleBase::Vector3<double>& e,
                      const std::vector<int>& occupied,
                      ModuleBase::matrix& out)
{
    hg_fft::FieldMesh mesh(cell, kv, e / e.norm());
    hg_link::Links links(occupied, cell, gd, orb, kv, pv, mesh, e.norm());
    const int n = pv.get_global_row_size();
    const int channels = static_cast<int>(occupied.size());
    const int spatial_points = kv.get_nks() / channels;
    int my_rank = 0;
    int nproc = 1;
    MPI_Comm_rank(pv.comm(), &my_rank);
    MPI_Comm_size(pv.comm(), &nproc);
    links.load([&](int k, Complex* c, int count) {
        for (int j = 0; j < pv.ncol_bands; ++j)
        {
            const int gcol = pv.local2global_col(j);
            if (gcol < count)
            {
                for (int i = 0; i < pv.nrow; ++i)
                {
                    c[pv.local2global_row(i) + static_cast<size_t>(n) * gcol] = psi(k, j, i);
                }
            }
        }
    });
    std::vector<hg_link::Mat> h0(kv.get_nks());
    for (int k = 0; k < kv.get_nks(); ++k)
    {
        ham.updateHk(k);
        hamilt::MatrixBlock<Complex> h;
        hamilt::MatrixBlock<Complex> s;
        ham.matrix(h, s);
        hg_link::Mat v(static_cast<size_t>(pv.nloc));
        td.fold_dipole(kv.kvec_d[k], v.data(), pv.nrow);
        h0[k].resize(static_cast<size_t>(n) * n);
        for (int j = 0; j < pv.ncol; ++j)
        {
            const int gcol = pv.local2global_col(j);
            for (int i = 0; i < pv.nrow; ++i)
            {
                const size_t at = i + static_cast<size_t>(j) * pv.nrow;
                h0[k][pv.local2global_row(i) + static_cast<size_t>(n) * gcol] = h.p[at] - v[at];
            }
        }
        hg_link::sum(h0[k]);
        if ((k % spatial_points) % nproc != my_rank)
        {
            hg_link::Mat().swap(h0[k]);
        }
    }
    links.forces(h0, out);
}

void stationary_links(UnitCell&,
                      const Grid_Driver&,
                      Parallel_Orbitals&,
                      const LCAO_Orbitals&,
                      const K_Vectors&,
                      const psi::Psi<double>&,
                      TD_info&,
                      hamilt::Hamilt<double>&,
                      const ModuleBase::Vector3<double>&,
                      const std::vector<int>&,
                      ModuleBase::matrix&)
{
    hg_link::ensure(false);
}
} // namespace
#endif


// mohan add 2025-11-04
template <>
void assign_dmk_ptr<double>(
    module_dm::DensityMatrix<double,double>* dm,
    std::vector<std::vector<double>>*& dmk_d,
    std::vector<std::vector<std::complex<double>>>*& dmk_c
) {
    std::vector<std::vector<double>>& dmk_tmp = dm->get_dmk_vec();
    dmk_d = &dmk_tmp;
    dmk_c = nullptr;
}

template <>
void assign_dmk_ptr<std::complex<double>>(
    module_dm::DensityMatrix<std::complex<double>,double>* dm,
    std::vector<std::vector<double>>*& dmk_d,
    std::vector<std::vector<std::complex<double>>>*& dmk_c
) {
    std::vector<std::vector<std::complex<double>>>& dmk_tmp = dm->get_dmk_vec();
    dmk_c = &dmk_tmp;
    dmk_d = nullptr;
}



template <typename T>
Force_Stress_LCAO<T>::Force_Stress_LCAO(Record_adj& ra, const int nat_in) : RA(&ra), nat(nat_in)
{
}
template <typename T>
Force_Stress_LCAO<T>::~Force_Stress_LCAO()
{
}
template <typename T>
void Force_Stress_LCAO<T>::getForceStress(UnitCell& ucell,
                                          const vdw::VdwResult* vdw_result,
                                          const bool isforce,
                                          const bool isstress,
                                          const bool istestf,
                                          const bool istests,
                                          const Grid_Driver& gd,
                                          Parallel_Orbitals& pv,
                                          const elecstate::ElecState* pelec,
                                          module_dm::Setup_DM<T> &dmat, // mohan add 2025-11-03
                                          const psi::Psi<T>* psi,
                                          const TwoCenterBundle& two_center_bundle,
                                          const LCAO_Orbitals& orb,
                                          ModuleBase::matrix& fcs,
                                          ModuleBase::matrix& scs,
                                          const pseudopot_cell_vl& locpp,
                                          const Structure_Factor& sf,
                                          const K_Vectors& kv,
                                          ModulePW::PW_Basis* rhopw,
                                          surchem& solvent,
                                          Plus_U_Base &dftu, // mohan add 2025-11-07
                                          Setup_DeePKS<T>& deepks,
                                          Exx_NAO<T> &exx_nao,
                                          ModuleSymmetry::Symmetry* symm,
                                          const Exx_Info& exx_info,
                                          const FSCalcConfig& cfg,
                                          const int td_stype,
                                          hamilt::Hamilt<T>* p_hamilt)
{
    ModuleBase::TITLE("Force_Stress_LCAO", "getForceStress");
    ModuleBase::timer::start("Force_Stress_LCAO", "getForceStress");
    const auto force_start = std::chrono::steady_clock::now();

    if (!isforce && !isstress)
    {
        ModuleBase::timer::end("Force_Stress_LCAO", "getForceStress");
        return;
    }

    const int nat = ucell.nat;

    // NOTE: ForceStressArrays is no longer needed as we use operator-based force calculation
    // ForceStressArrays fsr; // removed - no longer needed

    // total force : ModuleBase::matrix fcs;

    // part of total force / stress, grouped so the assembly helpers can take a
    // single container reference.
    LCAOForceParts parts;
    LCAOStressParts sparts;

    parts.fvl_dphi.create(nat, 3); // must do it now, update it later, noted by zhengdy

    if (isforce)
    {
        fcs.create(nat, 3);
        parts.foverlap.create(nat, 3); // overlap force
        parts.ftvnl_dphi.create(nat, 3); // pulay force of NAO
        parts.fvnl_dbeta.create(nat, 3); // pulay force of non-local projectors
        parts.fvl_dvl.create(nat, 3); // force from local potentials
        parts.fewalds.create(nat, 3); // Ewald force
        parts.fcc.create(nat, 3); // force due to core correction
        parts.fscc.create(nat, 3); // force due to self-consistent field
        parts.fvnl_dalpha.create(nat, 3); // deepks
        parts.fpothybrid.create(nat, 3); // pulay force for hybrid gauge rt-tddft

        // calculate basic terms in Force, same method with PW base
        this->calForcePwPart(ucell, parts.fvl_dvl, parts.fewalds, parts.fcc, parts.fscc,
                             pelec->f_en.etxc, pelec->vnew, pelec->vnew_exist, pelec->charge, rhopw,
                             locpp, sf, cfg);
    }

    // total stress : ModuleBase::matrix scs

    //! stress
    if (isstress)
    {
        scs.create(3, 3);
        sparts.sigmacc.create(3, 3);
        sparts.sigmadvl.create(3, 3);
        sparts.sigmaewa.create(3, 3);
        sparts.sigmaxc.create(3, 3);
        sparts.sigmahar.create(3, 3);

        sparts.soverlap.create(3, 3);
        sparts.stvnl_dphi.create(3, 3);
        sparts.svnl_dbeta.create(3, 3);
        sparts.svl_dphi.create(3, 3);
        sparts.svnl_dalpha.create(3, 3);

        // calculate basic terms in Stress, similar method with PW base
        this->sc_pw.stress_pw_terms(ucell, sparts.sigmadvl, sparts.sigmahar, sparts.sigmaewa,
                                    sparts.sigmacc, sparts.sigmaxc, pelec->f_en.etxc, pelec->charge,
                                    rhopw, locpp, sf, cfg.nspin, cfg.domag, cfg.domag_z, cfg.gga_grad, cfg.gamma_only_pw);
    }
    // Calculate operator-based force/stress terms (kinetic, overlap,
    // nonlocal, rt-TDDFT hybrid gauge, local Pulay term and DeltaSpin).
    this->cal_operator_fs(ucell, gd, pv, pelec, dmat, psi, two_center_bundle,
                          orb, kv, isforce, isstress, cfg, td_stype, p_hamilt, parts, sparts);

    // MPI reduction for forces
    if (isforce)
    {
        Parallel_Reduce::reduce_pool(parts.fvl_dphi.c, parts.fvl_dphi.nr * parts.fvl_dphi.nc);
    }

    // MPI reduction for stresses
    if (isstress)
    {
        Parallel_Reduce::reduce_pool(sparts.svl_dphi.c, sparts.svl_dphi.nr * sparts.svl_dphi.nc);
    }

    // Handle DeePKS forces if enabled
    LCAO_domain::cal_deepks_fs(ucell, gd, pv, orb, kv, isforce, isstress, deepks, parts, sparts);

    // vdW force/stress and external-field forces
    LCAO_domain::cal_vdw_fields_fs(vdw_result, ucell, solvent, rhopw, locpp,
                                   isforce, isstress, parts, sparts);

    // DFT+U force/stress
    LCAO_domain::cal_dftu_fs(ucell, gd, pv, orb, kv, dmat, two_center_bundle, dftu, isforce, isstress, parts, sparts);


    // NOTE: finish_ftable is no longer needed as we don't use ForceStressArrays for overlap/kinetic
    // if (!PARAM.globalv.gamma_only_local)
    // {
    //     this->edm_cal.finish_ftable(fsr);
    // }

    // EXX force/stress
    const bool is_rt = cfg.rt_tddft;
    LCAO_domain::cal_exx_fs(ucell, isforce, isstress, is_rt, exx_info, exx_nao, parts, sparts);
    //--------------------------------
    // begin calculate and output force
    //--------------------------------
    if (isforce)
    {
        LCAO_domain::assemble_print_force(ucell, istestf, vdw_result, exx_info, symm, deepks.dpks_out_type, parts,
                                          force_invalid_threshold_ev, fcs, cfg.force_observer);
    } // end of force calculation
    //---------------------------------
    // begin calculate and output stress
    //---------------------------------
    if (isstress)
    {
        LCAO_domain::assemble_print_stress(ucell, istests, vdw_result, exx_info, symm, deepks.dpks_out_type, sparts, scs);
    } // end of stress calculation

    if (std::getenv("ABACUS_RT_DIPOLE_PAIRS"))
    {
        std::ostringstream line;
        line << "RT_FORCE_WINDOW total_s="
             << std::chrono::duration<double>(std::chrono::steady_clock::now() - force_start).count() << '\n';
        std::cout << line.str();
    }
    ModuleBase::timer::end("Force_Stress_LCAO", "getForceStress");
    return;
}

// Operator-based force/stress terms: kinetic, overlap, nonlocal,
// rt-TDDFT hybrid gauge, local-potential Pulay term, and DeltaSpin.
template <typename T>
void Force_Stress_LCAO<T>::cal_operator_fs(UnitCell& ucell,
                                             const Grid_Driver& gd,
                                             Parallel_Orbitals& pv,
                                             const elecstate::ElecState* pelec,
                                             module_dm::Setup_DM<T>& dmat,
                                             const psi::Psi<T>* psi,
                                             const TwoCenterBundle& two_center_bundle,
                                             const LCAO_Orbitals& orb,
                                             const K_Vectors& kv,
                                             const bool isforce,
                                             const bool isstress,
                                             const FSCalcConfig& cfg,
                                             const int td_stype,
                                             hamilt::Hamilt<T>* p_hamilt,
                                             LCAOForceParts& parts,
                                             LCAOStressParts& sparts)
{

    // Hybrid-gauge overlap uses the physical DMK. On a restored full grid the
    // host weights can still be representative-only, so never rebuild EDM from them.
    int skip_edm = 0;
    if (cfg.rt_tddft && td_stype == 2)
    {
        const char* option = std::getenv("ABACUS_RT_SKIP_EDM");
        const bool unused = module_rt::zone_policy::unused_edm(cfg.nspin, isstress);
        skip_edm = module_rt::zone_policy::selected(option, "1", unused && module_rt::zone_policy::automatic())
            && !cfg.overlap_observer && dmat.dm->edmk.empty();
        Parallel_Reduce::reduce_min(skip_edm);
    }
    using EnergyDensity = module_dm::DensityMatrix<T, double>;
    std::unique_ptr<EnergyDensity> edm;
    if (!skip_edm)
    {
        edm.reset(new EnergyDensity(edm_cal.cal_edm(pelec, *psi, *dmat.dm, kv, pv,
                                                   cfg.nspin, cfg.nbands, ucell, *this->RA)));
    }

    // Step 2: Handle different spin cases
    if (cfg.nspin == 1 || cfg.nspin == 2)
    {
        // For nspin=1 or nspin=2, use double precision
        // Switch to spin channel 1 for DMR access
        if (cfg.nspin == 2)
        {
            dmat.dm->switch_dmr(1);
            if (edm)
            {
                edm->switch_dmr(1);
            }
        }

        const hamilt::HContainer<double>* dmR = dmat.dm->get_dmr_ptr(1);

        // Calculate kinetic force/stress (uses DM)
        if (cfg.t_in_h)
        {
            hamilt::EKinetic<hamilt::OperatorLCAO<T, double>> tmp_ekinetic(
                nullptr, kv.kvec_d, nullptr, &ucell, orb.cutoffs(), &gd,
                two_center_bundle.kinetic_orb.get());
            tmp_ekinetic.cal_force_stress(isforce, isstress, dmR, parts.ftvnl_dphi, sparts.stvnl_dphi);
        }

        // Calculate overlap force/stress (uses EDM)
        hamilt::Overlap<hamilt::OperatorLCAO<T, double>> tmp_overlap(
            nullptr, kv.kvec_d, nullptr, nullptr, &ucell, orb.cutoffs(), &gd,
            two_center_bundle.overlap_orb.get());
        if (td_stype != 2)
        {
            const auto* edmR = edm->get_dmr_ptr(1);
            tmp_overlap.cal_force_stress(isforce, isstress, edmR, parts.foverlap, sparts.soverlap);
        }

        // Calculate nonlocal force/stress (uses DM)
        hamilt::Nonlocal<hamilt::OperatorLCAO<T, double>> tmp_nonlocal(
            nullptr, kv.kvec_d, nullptr, &ucell, orb.cutoffs(), &gd,
            two_center_bundle.overlap_orb_beta.get());
        tmp_nonlocal.cal_force_stress(isforce, isstress, dmR, parts.fvnl_dbeta, sparts.svnl_dbeta);
        
#if defined(__MPI) && defined(__MKL)
        if (isforce && td_stype == 2 && cfg.static_hg && cfg.hg_field_ry_bohr.norm() > 0.0)
        {
            const std::vector<int> occupied = static_hg_occupied(pelec, kv, cfg.nspin);
            stationary_links(ucell, gd, pv, orb, kv, *psi, *TD_info::td_vel_op, *p_hamilt,
                             cfg.hg_field_ry_bohr, occupied, parts.foverlap);
        }
        else
#endif
        if(td_stype == 2)
        {
            hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<T, double>> tmp_hybrid(
                nullptr, &kv, nullptr, nullptr, orb, &ucell, orb.cutoffs(), &gd, nullptr);
            const auto start = std::chrono::steady_clock::now();
            tmp_hybrid.cal_force_stress(isforce, dmR, parts.fpothybrid);
            if (std::getenv("ABACUS_RT_DIPOLE_PAIRS"))
            {
                std::ostringstream line;
                line << "RT_FORCE_DIPOLE elapsed_s="
                     << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
                std::cout << line.str();
            }

            const bool occupied = isforce && cfg.rt_tddft && cfg.device == "cpu" && !cfg.overlap_observer
                && try_occupied_overlap(parts.foverlap, dmat, p_hamilt, kv, pv, ucell, *psi, pelec->wg,
                                        cfg.allow_zone_readout);
            if (!occupied)
            {
                cal_foverlap_rt(parts.foverlap, dmat, p_hamilt, kv, pv, ucell, cfg.overlap_observer);
            }
        }

        // Switch back to spin channel 0
        if (cfg.nspin == 2)
        {
            dmat.dm->switch_dmr(0);
            if (edm)
            {
                edm->switch_dmr(0);
            }
        }

        // Calculate local potential force/stress (vl_dphi)
        // This uses grid integration, not operator-based method
        edm_cal.ParaV = &pv;
        PulayForceStress::cal_pulay_fs(parts.fvl_dphi, sparts.svl_dphi, *dmat.dm, ucell, pelec->pot,
                                       isforce, isstress, false /*reset dm to gint*/);
    }
    else if (cfg.nspin == 4)
    {

        // Kinetic force/stress from the complex DMR (nspin=4)
        if (cfg.t_in_h)
        {
            hamilt::EKinetic<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> tmp_ekinetic(
                nullptr, kv.kvec_d, nullptr, &ucell, orb.cutoffs(), &gd,
                two_center_bundle.kinetic_orb.get());
            tmp_ekinetic.cal_force_stress(isforce, isstress, dmat.dm->get_dmr_ptr(1), parts.ftvnl_dphi,
                                          sparts.stvnl_dphi);
        }

        // Overlap force/stress from the complex EDM (nspin=4)
        hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> tmp_overlap(
            nullptr, kv.kvec_d, nullptr, nullptr, &ucell, orb.cutoffs(), &gd,
            two_center_bundle.overlap_orb.get());
        if (td_stype != 2)
        {
            tmp_overlap.cal_force_stress(isforce, isstress, edm->get_dmr_ptr(1), parts.foverlap, sparts.soverlap);
        }

        // For nspin=4 (non-collinear), need complex DMR
        // Create temporary complex DMR for DM
        hamilt::HContainer<std::complex<double>> tmp_dmr(dmat.dm->get_dmr_ptr(1)->get_paraV());
        std::vector<int> ijrs = dmat.dm->get_dmr_ptr(1)->get_ijr_info();
        tmp_dmr.insert_ijrs(&ijrs);
        tmp_dmr.allocate();
        if (td_stype == 2)
        {
            // Both nonlocal SOC and dipole forces contract full spin blocks.
            // Dress once, using the same endpoint phase as the Pauli DMR.
            const auto& phase = TD_info::td_vel_op->get_phase_hybrid();
            dmat.dm->cal_dmr_full(&tmp_dmr, -1, phase);
#if defined(__MPI) && defined(__MKL)
            if (isforce && cfg.static_hg && cfg.hg_field_ry_bohr.norm() > 0.0)
            {
                const std::vector<int> occupied = static_hg_occupied(pelec, kv, cfg.nspin);
                stationary_links(ucell, gd, pv, orb, kv, *psi, *TD_info::td_vel_op, *p_hamilt,
                                 cfg.hg_field_ry_bohr, occupied, parts.foverlap);
            }
            else
#endif
            if (isforce)
            {
                hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> tmp_hybrid(
                    nullptr, &kv, nullptr, nullptr, orb, &ucell, orb.cutoffs(), &gd, nullptr);
                tmp_hybrid.cal_force_stress(isforce, &tmp_dmr, parts.fpothybrid);
                const bool occupied = cfg.rt_tddft && cfg.device == "cpu" && !cfg.overlap_observer
                    && try_occupied_overlap(parts.foverlap, dmat, p_hamilt, kv, pv, ucell, *psi, pelec->wg,
                                            cfg.allow_zone_readout);
                if (!occupied)
                {
                    cal_foverlap_rt(parts.foverlap, dmat, p_hamilt, kv, pv, ucell, cfg.overlap_observer);
                }
            }
        }
        else
        {
            dmat.dm->cal_dmr_full(&tmp_dmr, -1);
        }
        // Nonlocal force/stress from the temporary complex DMR
        hamilt::Nonlocal<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> tmp_nonlocal(
            nullptr, kv.kvec_d, nullptr, &ucell, orb.cutoffs(), &gd,
            two_center_bundle.overlap_orb_beta.get());
        tmp_nonlocal.cal_force_stress(isforce, isstress, &tmp_dmr, parts.fvnl_dbeta, sparts.svnl_dbeta);

        // Local-potential (vl_dphi) Pulay term via grid integration
        edm_cal.ParaV = &pv;
        PulayForceStress::cal_pulay_fs(parts.fvl_dphi, sparts.svl_dphi, *dmat.dm, ucell, pelec->pot,
                                       isforce, isstress, false);
    }

    // atomic force and stress for DeltaSpin
    if (cfg.sc_mag_switch)
    {
        if (isforce)
        {
            parts.force_dspin.create(ucell.nat, 3);
        }
        if (isstress)
        {
            sparts.stress_dspin.create(3, 3);
        }

        hamilt::DeltaSpin<hamilt::OperatorLCAO<T, double>> tmp_dspin(nullptr,
                                                                     kv.kvec_d,
                                                                     nullptr,
                                                                     ucell,
                                                                     &gd,
                                                                     two_center_bundle.overlap_orb_onsite.get(),
                                                                     orb.cutoffs());

        if (cfg.nspin == 2)
        {
            dmat.dm->switch_dmr(2);
        }
        const hamilt::HContainer<double>* dmr = dmat.dm->get_dmr_ptr(1);
        tmp_dspin.cal_force_stress(isforce, isstress, dmr, parts.force_dspin, sparts.stress_dspin);
        if (cfg.nspin == 2)
        {
            dmat.dm->switch_dmr(0);
        }
    }
}


#include "source_base/mathzone.h"

namespace
{
bool bind_force_phases(const UnitCell& cell, const ModulePW::PW_Basis& basis, const Structure_Factor& sf,
                       ModulePW::ForcePhases& result)
{
    const ModuleBase::ComplexMatrix* axes[] = {&sf.eigts1, &sf.eigts2, &sf.eigts3};
    const int n[] = {basis.nx, basis.ny, basis.nz};
    if (!basis.gdirect || !basis.gcar || basis.npw <= 0 || cell.nat <= 0
        || !(cell.lat0 > 0.) || !std::isfinite(cell.lat0) || basis.lat0 != cell.lat0) { return false; }
    // The lattice is copied at grid setup. Check the complete cell, even if
    // a sparse local G list does not span all three reciprocal directions.
    const auto& a = basis.latvec;
    const auto& b = cell.latvec;
    if (a.e11 != b.e11 || a.e12 != b.e12 || a.e13 != b.e13
        || a.e21 != b.e21 || a.e22 != b.e22 || a.e23 != b.e23
        || a.e31 != b.e31 || a.e32 != b.e32 || a.e33 != b.e33) { return false; }
    for (int d = 0; d < 3; ++d)
    {
        if (n[d] < 1 || !axes[d]->c || axes[d]->nr != cell.nat || axes[d]->nc != 2LL*n[d] + 1)
        {
            return false;
        }
        result.axes[d] = axes[d]->c;
        result.stride[d] = axes[d]->nc;
    }
    // Check the unit harmonics at the current ionic positions, including
    // non-orthogonal cells. Never keep a pointer across a geometry update.
    for (int i = 0; i < cell.nat; ++i)
    {
        const auto u = cell.G * cell.atoms[cell.iat2it[i]].tau[cell.iat2ia[i]];
        for (int d = 0; d < 3; ++d)
        {
            const auto* row = result.axes[d] + static_cast<std::size_t>(i) * result.stride[d];
            const double arg = ModuleBase::TWO_PI * u[d];
            if (!ModulePW::ForcePhases::matches_axis(row, n[d], arg)) { return false; }
        }
    }

    try
    {
        result.indices.resize(basis.npw);
    }
    catch (const std::bad_alloc&)
    {
        return false;
    }
    int bad = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(|:bad) schedule(static) if(!omp_in_parallel())
#endif
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const auto h = basis.gdirect[ig];
        const auto& g = basis.gcar[ig];
        const auto& m = cell.G;
        using Check = ModulePW::ForcePhases;
        const double x1 = h.x * m.e11;
        const double x2 = h.y * m.e21;
        const double x3 = h.z * m.e31;
        const double y1 = h.x * m.e12;
        const double y2 = h.y * m.e22;
        const double y3 = h.z * m.e32;
        const double z1 = h.x * m.e13;
        const double z2 = h.y * m.e23;
        const double z3 = h.z * m.e33;
        if (!Check::valid_index(h.x, n[0]) || !Check::valid_index(h.y, n[1]) || !Check::valid_index(h.z, n[2])
            || !Check::matches_component(x1, x2, x3, g.x)
            || !Check::matches_component(y1, y2, y3, g.y)
            || !Check::matches_component(z1, z2, z3, g.z))
        {
            bad = 1;
            continue;
        }
        result.indices[ig] = {int(h.x) + n[0], int(h.y) + n[1], int(h.z) + n[2]};
    }
    return !bad;
}
} // namespace

// local pseudopotential, ewald, core correction, scc terms in force
template <typename T>
void Force_Stress_LCAO<T>::calForcePwPart(UnitCell& ucell,
                                          ModuleBase::matrix& fvl_dvl,
                                          ModuleBase::matrix& fewalds,
                                          ModuleBase::matrix& fcc,
                                          ModuleBase::matrix& fscc,
                                          const double& etxc,
                                          const ModuleBase::matrix& vnew,
                                          const bool vnew_exist,
                                          const Charge* const chr,
                                          ModulePW::PW_Basis* rhopw,
                                          const pseudopot_cell_vl& locpp,
                                          const Structure_Factor& sf,
                                          const FSCalcConfig& cfg)
{
    ModuleBase::TITLE("Force_Stress_LCAO", "calForcePwPart");
#ifdef __CUDA
    if (cfg.device == "gpu")
    {
        Forces<double, base_device::DEVICE_GPU> f_pw(nat);
        f_pw.cal_force_loc(ucell, fvl_dvl, rhopw, locpp.vloc, chr);
        f_pw.cal_force_ew(ucell, fewalds, rhopw, &sf);
        f_pw.cal_force_cc(fcc, rhopw, chr, locpp.numeric, ucell,
                          cfg.nspin, cfg.domag, cfg.domag_z, cfg.gga_grad);
        f_pw.cal_force_scc(fscc, rhopw, vnew, vnew_exist, locpp.numeric, ucell);
    }
    else
#endif
    {
        Forces<double, base_device::DEVICE_CPU> f_pw(nat);
        const char* mode = std::getenv("ABACUS_RT_CC");
        const bool automatic = module_rt::zone_policy::automatic();
        const bool requested = cfg.rt_tddft && module_rt::zone_policy::selected(mode, "phases", automatic);
        // The phase depends only on G and the ions. The four force kernels
        // still perform their own spin sums and checks for missing terms.
        bool try_table = requested;
        if (requested && !mode)
        {
            int core_atoms = 0;
            for (int it = 0; it < ucell.ntype; ++it)
            {
                if (ucell.atoms[it].ncpp.nlcc) { core_atoms += ucell.atoms[it].na; }
            }
            try_table = ModulePW::ForcePhases::worthwhile(ucell.nat, core_atoms, vnew_exist,
                                                          rhopw->npw, rhopw->nx, rhopw->ny, rhopw->nz);
        }
        const bool split_atoms = requested || (mode && std::strcmp(mode, "atoms") == 0);
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        ModulePW::ForcePhases view;
        const auto* phases = try_table && bind_force_phases(ucell, *rhopw, sf, view) ? &view : nullptr;
        const auto bound = Clock::now();
        f_pw.cal_force_loc_phased(ucell, fvl_dvl, rhopw, locpp.vloc, chr, phases);
        const auto loc = Clock::now();
        f_pw.cal_force_ew_phased(ucell, fewalds, rhopw, &sf, phases);
        const auto ew = Clock::now();
        f_pw.cal_force_cc_phased(fcc, rhopw, chr, locpp.numeric, ucell,
                                  cfg.nspin, cfg.domag, cfg.domag_z, cfg.gga_grad, phases, split_atoms);
        const auto cc = Clock::now();
        f_pw.cal_force_scc_phased(fscc, rhopw, vnew, vnew_exist, locpp.numeric, ucell, phases);
        if (requested)
        {
            const auto end = Clock::now();
            const char* reason = phases ? "bound" : (try_table ? "incompatible" : "direct_cost");
            std::ostringstream line;
            line << "RT_PW_PHASE active=" << bool(phases) << " npw=" << rhopw->npw
                 << " bind=" << std::chrono::duration<double>(bound - start).count()
                 << " loc=" << std::chrono::duration<double>(loc - bound).count()
                 << " ew=" << std::chrono::duration<double>(ew - loc).count()
                 << " cc=" << std::chrono::duration<double>(cc - ew).count()
                 << " scc=" << std::chrono::duration<double>(end - cc).count()
                 << " reason=" << reason << '\n';
            std::cout << line.str();
        }
    }

    return;
}


template class Force_Stress_LCAO<double>;
template class Force_Stress_LCAO<std::complex<double>>;
