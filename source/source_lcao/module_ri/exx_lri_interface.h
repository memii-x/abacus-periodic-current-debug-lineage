#ifndef EXX_LRI_INTERFACE_H
#define EXX_LRI_INTERFACE_H

#include "exx_lri.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_lcao/module_ri/mix_dmk_2d.h"
#include "source_lcao/module_ri/exx_density_state.h"
#include "source_lcao/module_ri/hybrid_gauge_phase.h"
#include "source_lcao/module_ri/module_exx_symmetry/symm_rotation.h"
#include "source_estate/module_dm/density_matrix.h" // mohan add 2025-11-04
#include "source_hamilt/hamilt.h"
#include "source_hamilt/module_xc/exx_info_global.h"
#include <memory>
#include <utility>

class LCAO_Matrix;
class Charge_Mixing;
namespace elecstate
{
    class ElecState;
}
namespace module_dm
{
    template <typename TK, typename TR>
    class DensityMatrix;
}
namespace elecstate
{
    /// for symmetry, multi-k, nspin<4: restore DM(k) form DM(k_ibz)
    std::vector<std::vector<std::complex<double>>> restore_dm(const K_Vectors& kv,
        const std::vector<std::vector<std::complex<double>>>& dm_k_ibz,
        const ModuleSymmetry::Symmetry_rotation& symrot,
        const Parallel_2D& pv);
    /// do nothing if gamma_only
    std::vector<std::vector<double>> restore_dm(const K_Vectors& kv,
        const std::vector<std::vector<double>>& dm_k_ibz,
        const ModuleSymmetry::Symmetry_rotation& symrot,
        const Parallel_2D& pv);

}

template<typename T, typename Tdata>
class Exx_LRI_Interface
{
public:
    using TA = int;
    using TC = std::array<int, 3>;
    using TAC = std::pair<TA, TC>;

    /// @brief  Constructor for Exx_LRI_Interface
    Exx_LRI_Interface(const Exx_Info_RI& info_ri, const Exx_Info_Global& info_global)
    {
        this->exx_ptr = std::make_shared<Exx_LRI<Tdata>>(info_ri);
        this->info_global = info_global;
        this->hybrid_step_ = info_global.hybrid_step;
    }
    Exx_LRI_Interface() = delete;

    ///// read and write Hexxs using cereal
    //void write_Hexxs_cereal(const std::string& file_name) const;
    //void read_Hexxs_cereal(const std::string& file_name);

    std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& get_Hexxs() const { return this->exx_ptr->Hexxs; }
    double &get_Eexx() const { return this->exx_ptr->Eexx; }
    ModuleBase::matrix &get_force() const { return this->exx_ptr->force_exx; }
    ModuleBase::matrix &get_stress() const { return this->exx_ptr->stress_exx; }
    auto& get_dHexxs() const { return this->exx_ptr->dHexxs; }
    int get_two_level_step() const
    {
        return this->two_level_step;
    }

    // Processes in ESolver_KS_LCAO
    /// @brief in init: Exx_LRI::init()
    void init(const MPI_Comm &mpi_comm,
              const UnitCell &ucell,
              const K_Vectors &kv,
              const LCAO_Orbitals& orb);

    /// @brief: in cal_exx_ions: Exx_LRI::cal_exx_ions()
    void cal_exx_ions(const UnitCell& ucell, const bool write_cv = false);

    /// @brief: in cal_exx_elec: Exx_LRI::cal_exx_elec()
    void cal_exx_elec(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
                      const UnitCell& ucell,
                      const Parallel_Orbitals& pv,
                      const ModuleSymmetry::Symmetry_rotation* p_symrot = nullptr);

    /// @brief Evaluate exchange on the supplied density without updating SCF mixing history.
    void cal_exx_fixed_density(const module_dm::DensityMatrix<T, double>& dm,
                               const UnitCell& ucell,
                               const K_Vectors& kv,
                               const Parallel_Orbitals& pv,
                               const int nspin);

    /// @brief Restrict static finite-field real-space RI contractions to a validated unitary subgroup.
    void set_static_unitary_sector(const UnitCell& ucell,
                                   const K_Vectors& kv,
                                   const std::vector<int>& permitted_operations);
    void clear_static_unitary_sector();

    /// @brief: in cal_exx_force: Exx_LRI::cal_exx_force()
    void cal_exx_force(const int& nat);

    /// @brief: in cal_exx_stress: Exx_LRI::cal_exx_stress()
    void cal_exx_stress(const double& omega, const double& lat0);

    /// @brief: in cal_exx_dHs: Exx_LRI::cal_exx_dHs()
    void cal_exx_dHs(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
        const UnitCell& ucell,
        const Parallel_Orbitals& pv);

    /// @brief build the exx-form dH (dHexxs) from the current mixed DM (for dH/dR output)
    void cal_exx_dHs(const UnitCell& ucell, const Parallel_Orbitals& pv, const int nspin);

    // Processes in ESolver_KS_LCAO
    /// @brief in before_all_runners: set symmetry according to irreducible k-points
    /// since k-points are not reduced again after the variation of the cell and exx-symmetry must be consistent with k-points.
    /// In the future, we will reduce k-points again during cell-relax, then this setting can be moved to `exx_beforescf`.
    void exx_before_all_runners(const K_Vectors& kv, const UnitCell& ucell, const Parallel_2D& pv,
                               const bool use_spacegroup_symmetry);

    // One initialization-time binding; geometry, map and full-grid owner outlive RI.
    void connect_rt_full_density(const K_Vectors& full_grid, const ExxDensityRestorer<T>& restore,
                                 const std::vector<int>& permitted_operations)
    {
        if (this->rt_density_restoration_ || !restore || this->exx_spacegroup_symmetry
            || full_grid.get_nks() <= 0 || !this->exx_ptr->info.unfold_hybrid_images
            || permitted_operations.empty())
        {
            throw std::invalid_argument("Invalid RT full-density RI binding");
        }
        this->rt_density_restoration_.reset(new RtDensityRestoration(full_grid, restore, permitted_operations));
    }

    /// @brief in beforescf: set xc type, opt_orb, do DM mixing
    void exx_beforescf(const int istep, const K_Vectors& kv, const Charge_Mixing& chgmix, const UnitCell& ucell, const LCAO_Orbitals& orb);

    /// @brief in eachiterinit:  do DM mixing and calculate Hexx when entering 2nd SCF
    void exx_eachiterinit(const int istep,
                          const UnitCell& ucell,
                          const module_dm::DensityMatrix<T, double>& dm/**< double should be Tdata if complex-PBE-DM is supported*/,
                          const K_Vectors& kv,
                          const Parallel_Orbitals& pv,
                          const int& iter,
                          const ExxDensityFrame& density_frame);

    /// @brief in hamilt2rho: calculate Hexx and Eexx
    void exx_hamilt2rho(elecstate::ElecState& elec, const Parallel_Orbitals& pv, const int iter);

    /// @brief in iter_finish: write Hexx, do something according to whether SCF is converged
    void exx_iter_finish(const K_Vectors& kv,
                         const UnitCell& ucell,
                         hamilt::Hamilt<T>& hamilt,
                         elecstate::ElecState& elec,
                         module_dm::DensityMatrix<T,double>* dm, // mohan add 2025-11-04
                         const Parallel_Orbitals& pv,
                         Charge_Mixing& chgmix,
                         const double& scf_ene_thr,
                         int& iter,
                         const int istep,
                         bool& conv_esolver,
                         const ExxDensityFrame& density_frame);
    /// @brief: in do_after_converge: add exx operators; do DM mixing if seperate loop
    bool exx_after_converge(const UnitCell& ucell,
                            hamilt::Hamilt<T>& hamilt,
                            const module_dm::DensityMatrix<T, double>& dm/**< double should be Tdata if complex-PBE-DM is supported*/,
                            const K_Vectors& kv,
                            const Parallel_Orbitals& pv,
                            const int& nspin,
                            int& iter,
                            const int& istep,
                            const double& etot,
                            const double& scf_ene_thr,
                            const ExxDensityFrame& density_frame);

    void capture_rt_density(const std::vector<std::vector<T>>& dmk, const ExxDensityFrame& frame)
    {
        this->accepted_rt_density_.capture(dmk, frame);
    }
    const ExxDensitySnapshot<T>& accepted_rt_density() const { return accepted_rt_density_; }
    void write_native_endpoint(const std::string& directory, const UnitCell& cell,
                               const K_Vectors& grid, const Parallel_Orbitals& layout,
                               const ExxDensityFrame& frame, double exchange_energy) const;
    void read_native_endpoint(const std::string& directory, const UnitCell& cell,
                              const K_Vectors& grid, const Parallel_Orbitals& layout,
                              const ExxDensityFrame& frame);
    // The caller prepares and validates the complete image transaction first.
    void commit_rt_density(ExxDensitySnapshot<T>&& prepared) noexcept
    {
        accepted_rt_density_ = std::move(prepared);
    }

    /// @brief  the step of the outer loop.
    /// nullptr: no dependence on the number of two_level_step, contributeHk will do enerything normally.
    /// 0: the first outer loop. If restart, contributeHk will directly add Hexx to Hloc. else, do nothing.
    /// >0: not the first outer loop. contributeHk will do enerything normally.
    int two_level_step = 0;
    double etot_last_outer_loop = 0.0;
    module_dm::DensityMatrix<T, double>* dm_last_step = nullptr;

    size_t hybrid_step() const { return hybrid_step_; }
    void set_hybrid_step(size_t s) { hybrid_step_ = s; }

    std::shared_ptr<Exx_LRI<Tdata>> exx_ptr;

private:

    struct RtDensityRestoration
    {
        RtDensityRestoration(const K_Vectors& grid, const ExxDensityRestorer<T>& adapter,
                             const std::vector<int>& operations)
            : full_grid(grid), restore(adapter), permitted_operations(operations) {}
        const K_Vectors& full_grid;
        const ExxDensityRestorer<T> restore;
        const std::vector<int> permitted_operations;
    };
    std::unique_ptr<const RtDensityRestoration> rt_density_restoration_;
    // Geometry and subgroup are immutable in the fixed-ion RT binding. The
    // actual RI image period is the remaining key for the real-space cache.
    std::array<int, 3> rt_sector_period_{{0, 0, 0}};

    Mix_DMk_2D<T> mix_DMk_2D;
    ExxDensitySnapshot<T> accepted_rt_density_;
    // Label of the restored physical endpoint; subsequent steps build fresh EXX.
    ExxDensityFrame native_endpoint_frame_;
    double native_endpoint_energy_ = 0.0;
    Mix_DMk_2D<std::complex<double>> mix_common_density_;
    RI_2D_Comm::HybridDensityLayout common_density_layout_;
    std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> latest_common_density_;
    bool latest_density_is_common_ = false;

    std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> prepare_exx_density(
        const std::vector<std::vector<T>>& dmk,
        const ExxDensityFrame& frame,
        const UnitCell& ucell,
        const K_Vectors& kv,
        const Parallel_Orbitals& pv,
        const int nspin,
        const bool restart);
    void mix_common_density(RI_2D_Comm::HybridGaugeComplexDensity& density,
                            const ExxDensityFrame& frame,
                            const UnitCell& ucell,
                            const bool restart);
    void mix_common_density(std::vector<std::map<TA, std::map<TAC, RI::Tensor<double>>>>& density,
                            const ExxDensityFrame& frame,
                            const UnitCell& ucell,
                            const bool restart);

    Exx_Info_Global info_global;
    size_t hybrid_step_ = 1;
    // non-owning ptr to Charge_Mixing captured in exx_beforescf, used to refresh the
    // borrowed mixing pointer in exx_eachiterinit (mixing_restart reallocates it via init_mixing)
    const Charge_Mixing* p_chgmix_ = nullptr;
    // identity of the last borrowed mixing engine; a change means init_mixing() reallocated it
    // (mixing_restart fired), so the DM mixer must also restart to keep engine+history consistent
    const void* last_borrowed_mixing_ = nullptr;

    bool exx_spacegroup_symmetry = false;
    bool static_unitary_sector_active_ = false;
    std::vector<std::vector<T>> fixed_density_cache_dmk_;
    std::vector<double> fixed_density_cache_geometry_;
    double fixed_density_cache_energy_ = 0.0;
    bool fixed_density_cache_valid_ = false;
    ModuleSymmetry::Symmetry_rotation symrot_;

    struct Flag_Finish
    {
        bool init = false;
        bool ions = false;
        bool elec = false;
        bool force = false;
        bool stress = false;
        bool dHs = false;
    };
    Flag_Finish flag_finish;
};

#include "exx_lri_interface.hpp"

#endif
