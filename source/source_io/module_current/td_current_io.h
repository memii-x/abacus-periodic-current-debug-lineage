#ifndef TD_CURRENT_IO_H
#define TD_CURRENT_IO_H

#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_psi/psi.h"
#include "source_lcao/module_rt/velocity_op.h"
#include "source_lcao/setup_exx.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_hamilt/module_xc/exx_info.h" // for Exx_Info
#ifdef __EXX
#include <RI/global/Tensor.h>
#endif

#include <string>

namespace ModuleRT { class UnitaryFullState; struct UnitaryStateIdentity; }
namespace ac { struct Result; }
namespace ModuleIO
{
class AcceptedCurrentDensity;
#ifdef __LCAO
template <typename TR>
void write_current_accepted(const UnitCell& cell, int electronic_step,
    const ModuleRT::UnitaryFullState& state, const ModuleRT::UnitaryStateIdentity& expected,
    const ModuleBase::matrix& weights, const K_Vectors& grid, int channels,
    const Parallel_Orbitals& layout, const Velocity_op<TR>& current, Record_adj& adjacency,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    AcceptedCurrentDensity& cache);
// Borrowed for one synchronous, accepted full-grid output only.
struct CurrentDmkProbe
{
    enum class Mode { Off, Check, Dmk, Zone, ZoneCheck, Unsupported };
    Mode mode = Mode::Off;
    ac::Result* handoff = nullptr;
    unsigned long long source = 0;
    const std::vector<std::vector<std::complex<double>>>* density = nullptr;
    const std::complex<double>* h = nullptr;
    const std::complex<double>* s = nullptr;
    double h_error = 0.0;
    double s_error = 0.0;
    double phase_error = 0.0;
    double dmk_error = 0.0;
    std::string comparison;
};

/// @brief func to output current, only used in tddft
template <typename TR>
void write_current_comm_with_weights(const UnitCell& ucell, const Grid_Driver& GridD,
    const int istep, const psi::Psi<std::complex<double>>* psi,
    const ModuleBase::matrix& weights, const K_Vectors& kv, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, TD_info* td_p, const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const std::vector<std::vector<std::complex<double>>>* accepted_dmk,
    CurrentDmkProbe* probe);
template <typename TR>
void write_current_with_weights(const UnitCell& ucell, const int istep,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    const K_Vectors& kv, const TwoCenterIntegrator* intor, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, const Velocity_op<TR>* cal_current, TD_info* td_p,
    Record_adj& ra, const bool sum_spin_channels);
template <typename TR>
void write_current_eachk_with_weights(const UnitCell& ucell, const int istep,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    const K_Vectors& kv, const TwoCenterIntegrator* intor, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, const Velocity_op<TR>* cal_current, TD_info* td_p,
    Record_adj& ra, const std::vector<std::vector<std::complex<double>>>* accepted_dmk);
template <typename TR>
void write_current_eachk(const UnitCell& ucell,
                        const int istep,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        const K_Vectors& kv,
                        const TwoCenterIntegrator* intor,
                        const Parallel_Orbitals* pv,
                        const LCAO_Orbitals& orb,
                        const Velocity_op<TR>* cal_current,
                        TD_info* td_p,
                        Record_adj& ra);
template <typename TR>
void write_current(const UnitCell& ucell,
                const int istep,
                const psi::Psi<std::complex<double>>* psi,
                const elecstate::ElecState* pelec,
                const K_Vectors& kv,
                const TwoCenterIntegrator* intor,
                const Parallel_Orbitals* pv,
                const LCAO_Orbitals& orb,
                const Velocity_op<TR>* cal_current,
                TD_info* td_p,
                Record_adj& ra);
/// @brief func to output current calculated using i[r,H] directly
template <typename TR>
void write_current(
    const UnitCell& ucell,
    const Grid_Driver& GridD,
    const int istep,
    const psi::Psi<std::complex<double>>* psi,
    const elecstate::ElecState* pelec,
    const K_Vectors& kv,
    const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb,
    TD_info* td_p,
    const hamilt::HContainer<TR>* sR,
    const std::vector<hamilt::HContainer<TR>*>& spin_hR,
    const Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info,
    CurrentDmkProbe* probe
);
void set_rR_from_hR(const UnitCell& ucell,
                    const Grid_Driver& GridD,
                    const LCAO_Orbitals& orb,
                    const Parallel_Orbitals* pv,
                    Position_op& r_calculator,
                    const hamilt::HContainer<std::complex<double>>* hR,
                    ModuleBase::Vector3<hamilt::HContainer<double>*>& rR);
template <typename TR>
void sum_HR(
    const UnitCell& ucell,
    const Parallel_Orbitals& pv,
    const K_Vectors& kv,
    const hamilt::HContainer<TR>* hR,
    hamilt::HContainer<std::complex<double>>* full_hR,
    const Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info
);

template <typename Tadd, typename Tfull>
void add_HR(const hamilt::HContainer<Tadd>* hR, hamilt::HContainer<Tfull>* full_hR);

template <typename TR>
void strip_hybrid_potential_hr(const UnitCell& ucell,
                               const hamilt::HContainer<TR>& sR,
                               const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                               const ModuleBase::Vector3<double>& electric_field_ry,
                               hamilt::HContainer<std::complex<double>>& hR);

void init_from_adj(const UnitCell& ucell,
                   const Grid_Driver& GridD,
                   const LCAO_Orbitals& orb,
                   const Parallel_Orbitals* pv,
                   std::vector<AdjacentAtomInfo>& adjs_all,
                   ModuleBase::Vector3<hamilt::HContainer<double>*>& rR);
template <typename TR, typename TA>
void init_from_hR(const hamilt::HContainer<TR>* hR, hamilt::HContainer<TA>* aimR);
template <typename TR>
void cal_velocity_basis_k(const UnitCell& ucell,
                          TD_info* td_p,
                          const LCAO_Orbitals& orb,
                          const Parallel_Orbitals* pv,
                          const K_Vectors& kv,
                          const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                          const hamilt::HContainer<TR>& sR,
                          const hamilt::HContainer<std::complex<double>>& hR,
                          std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k);

template <typename TR>
void cal_velocity_basis_k(const UnitCell& ucell, TD_info* td_p,
    const LCAO_Orbitals& orb, const Parallel_Orbitals* pv, const K_Vectors& kv,
    const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k);

void cal_velocity_matrix(const psi::Psi<std::complex<double>>* psi,
                         const Parallel_Orbitals* pv,
                         const K_Vectors& kv,
                         const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
                         std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k);
void contract_current_comm_weights(const ModuleBase::matrix& weights,
    const std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k,
    std::vector<ModuleBase::Vector3<double>>& current_k);
void contract_current_comm_density(
    const std::vector<std::vector<std::complex<double>>>& dmk,
    const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
    std::vector<ModuleBase::Vector3<double>>& current_k);
void write_current_comm_values(const std::string& output_dir, const int writer_rank,
    const int electronic_step, const double volume, const K_Vectors& kv,
    const std::vector<ModuleBase::Vector3<double>>& current_k,
    const int spin_channels, const bool output_each_k);
template <typename TR>
void cal_velocity_basis_k_with_phase(const UnitCell& ucell, const Parallel_Orbitals* pv,
    const K_Vectors& kv, const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const bool hybrid, const ModuleBase::Vector3<double>& a_ha,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k);
template <typename TR>
void cal_current_comm_k_with_weights(const UnitCell& ucell,
                        const Grid_Driver& GridD,
                        const LCAO_Orbitals& orb,
                        const Parallel_Orbitals* pv,
                        const K_Vectors& kv,
                        TD_info* td_p,
                        const hamilt::HContainer<TR>& sR,
                        const hamilt::HContainer<std::complex<double>>& hR,
                        const psi::Psi<std::complex<double>>* psi,
                        const ModuleBase::matrix& weights,
                        std::vector<ModuleBase::Vector3<double>>& current_k);
template <typename TR>
void cal_current_comm_k_with_weights(const UnitCell& ucell,
    const Grid_Driver& GridD, const LCAO_Orbitals& orb,
    const Parallel_Orbitals* pv, const K_Vectors& kv, TD_info* td_p,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    std::vector<ModuleBase::Vector3<double>>& current_k,
    const std::vector<std::vector<std::complex<double>>>* accepted_dmk,
    CurrentDmkProbe* probe);
template <typename TR>
void cal_current_comm_k(const UnitCell& ucell,
                        const Grid_Driver& GridD,
                        const LCAO_Orbitals& orb,
                        const Parallel_Orbitals* pv,
                        const K_Vectors& kv,
                        TD_info* td_p,
                        const hamilt::HContainer<TR>& sR,
                        const hamilt::HContainer<std::complex<double>>& hR,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        std::vector<ModuleBase::Vector3<double>>& current_k);
#endif // __LCAO
} // namespace ModuleIO
#endif 
