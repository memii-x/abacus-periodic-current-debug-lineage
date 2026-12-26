#ifndef ESOLVER_KS_LCAO_H
#define ESOLVER_KS_LCAO_H

#include "esolver_ks.h"
#include "source_hamilt/module_xc/exx_info.h" // LCAO owns full Exx_Info
#include "source_cell/record_adj.h" // adjacent atoms
#include "source_basis/module_nao/two_center_bundle.h" // nao basis
#include "source_hamilt/module_gint/gint_info.h"
#include "source_hamilt/module_gint/gint_prec_ctrl.h"
#include "source_lcao/setup_deepks.h" // for deepks, mohan add 20251008
#include "source_lcao/setup_exx.h" // for exx, mohan add 20251008
#include "source_lcao/module_rdmft/rdmft.h" // rdmft
#include "source_lcao/allocate_dm.h" // mohan add 2025-10-30

#include <memory>
#include <complex>
#include <functional>

struct ExxDensityFrame;
struct LCAOForceParts;
class TD_info;
namespace elecstate { class TDFieldManager; }
namespace module_rt { struct OverlapForceView; }
namespace ModuleSymmetry { class Symmetry_rotation_k; }

//-----------------------------------
// ESolver for LCAO
//-----------------------------------
namespace ModuleESolver
{
struct HgRtHandoffContext
{
    const K_Vectors* full_grid = nullptr;
    const K_Vectors::UnitaryStarMap* unitary_map = nullptr;
    ModuleSymmetry::Symmetry_rotation_k* sewing = nullptr;
    bool identity_full_bz = true;
    std::function<void()> restore_trial_dmr;
};

//Forward declaration for the linear-response solver.
template <typename T, typename TR>
class ESolver_LR;

template <typename TK, typename TR>
class ESolver_KS_LCAO : public ESolver_KS
{
  public:
    ESolver_KS_LCAO();
    ~ESolver_KS_LCAO();

    void before_all_runners(BaseCell& basecell, const Input_para& inp) override;

    void runner(BaseCell& basecell, const int istep) override;

    void finish_ionic_trial(UnitCell& ucell, int istep, bool accepted) override;

    double cal_energy() override;

    void cal_force(BaseCell& basecell, ModuleBase::matrix& force) override;

    void cal_stress(BaseCell& basecell, ModuleBase::matrix& stress) override;

    void after_all_runners(BaseCell& basecell) override;

  protected:
    void solve_hg(UnitCell& cell, int istep);
    void solve_hg_handoff(UnitCell& cell, int istep, const HgRtHandoffContext* rt_ctx);
    void solve_hg_material(UnitCell& cell, int istep, const HgRtHandoffContext* rt_ctx);

    // Static A=0 hybrid-gauge field and AO geometry state for scf_algorithm=imag_time.
    std::shared_ptr<elecstate::TDFieldManager> hg_field_;
    std::unique_ptr<TD_info> hg_geometry_;
    ModuleBase::Vector3<double> hg_ionic_phase_;
    ModuleBase::Vector3<double> hg_electronic_phase_;
    std::vector<ModuleBase::Vector3<double>> hg_previous_positions_;
    std::vector<double> hg_berry_strings_[3];
    bool hg_has_accepted_ionic_ = false;
    std::vector<TK> hg_accepted_psi_;
    ModuleBase::matrix hg_accepted_ekb_;
    ModuleBase::matrix hg_accepted_wg_;
    ModuleBase::Vector3<double> hg_accepted_ionic_phase_;
    ModuleBase::Vector3<double> hg_accepted_electronic_phase_;
    std::vector<ModuleBase::Vector3<double>> hg_accepted_positions_;
    std::vector<double> hg_accepted_berry_strings_[3];

    void cal_force_with_views(BaseCell& basecell, ModuleBase::matrix& force,
        module_dm::Setup_DM<TK>& density, const psi::Psi<TK>* states,
        const K_Vectors& points, hamilt::Hamilt<TK>* hamiltonian,
        ModuleSymmetry::Symmetry* force_symmetry,
        const std::function<void(const LCAOForceParts&, const ModuleBase::matrix&)>& force_observer,
        const std::function<void(const module_rt::OverlapForceView&)>& overlap_observer);
    virtual ExxDensityFrame exx_density_frame() const;
    virtual void before_scf(UnitCell& ucell, const int istep) override;
    void before_scf_with_density_symmetry(UnitCell& ucell, const int istep,
        ModuleSymmetry::Symmetry* density_symmetry);

    virtual void iter_init(UnitCell& ucell, const int istep, const int iter) override;

    virtual void hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr) override;

    virtual void iter_finish(UnitCell& ucell, const int istep, int& iter, bool& conv_esolver) override;
    void finish_lcao_trial(UnitCell& ucell, int istep, int& iter, bool& conv_esolver,
                           module_charge::DirectDensity* direct);

    virtual void after_scf(UnitCell& ucell, const int istep, const bool conv_esolver) override;

    virtual void others(BaseCell& basecell, const int istep) override;

    //! Electronic wave functions (moved from base class)
    psi::Psi<TK>* psi = nullptr;

    //! Store information about Adjacent Atoms 
    Record_adj RA;

    //! Store information about Adjacent Atoms 
    Grid_Driver gd;

    //! NAO orbitals: 2d block-cyclic distribution info
    Parallel_Orbitals pv;

    //! GintInfo: used to store some basic infomation about module_gint
    std::unique_ptr<ModuleGint::GintInfo> gint_info_;

    //! NAO: store related information 
    LCAO_Orbitals orb_;

    //! NAO orbitals: two-center integrations
    TwoCenterBundle two_center_bundle_;

    //! Add density matrix class, mohan add 2025-10-30
    module_dm::Setup_DM<TK> dmat;


    // For deepks method, mohan add 2025-10-08
    Setup_DeePKS<TK> deepks;

    /// Full EXX info for LCAO (includes info_ri, info_opt_abfs, info_lip)
    Exx_Info exx_info_;

    // For exact-exchange energy, mohan add 2025-10-08
    Exx_NAO<TK> exx_nao;

    //! For RDMFT calculations, added by jghan, 2024-03-16 
    rdmft::RDMFT<TK, TR> rdmft_solver;

    //! For linear-response TDDFT
    friend class ESolver_LR<double, double>;
    friend class ESolver_LR<std::complex<double>, double>;

    // Temporarily store the stress to unify the interface with PW,
    // because it's hard to seperate force and stress calculation in LCAO.
    ModuleBase::matrix scs;
    bool have_force = false;
    
    GintPrecisionController gint_precision_controller_;
};
#if defined(__MPI) && defined(__MKL)
template <>
void ESolver_KS_LCAO<std::complex<double>, double>::solve_hg(UnitCell&, int);
template <>
void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::solve_hg(UnitCell&, int);
template <>
void ESolver_KS_LCAO<std::complex<double>, double>::solve_hg_handoff(UnitCell&, int, const HgRtHandoffContext*);
template <>
void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::solve_hg_handoff(
    UnitCell&, int, const HgRtHandoffContext*);
#endif
} // namespace ModuleESolver
#endif
