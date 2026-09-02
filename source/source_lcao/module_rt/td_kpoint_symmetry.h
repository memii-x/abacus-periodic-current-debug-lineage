#ifndef TD_KPOINT_SYMMETRY_H
#define TD_KPOINT_SYMMETRY_H

#include "source_estate/module_dm/density_matrix.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_rt/td_info.h"

#include <algorithm>
#include <complex>
#include <map>
#include <vector>

#ifdef __EXX
#include "source_lcao/module_ri/module_exx_symmetry/symmetry_rotation.h"
#endif

namespace module_rt
{

/**
 * @brief Restore full-BZ density data for the field-preserving sHG k-point path.
 *
 * Only representative k points are propagated.  For sHG the spatial sewing
 * matrix is the ordinary AO sewing matrix evaluated at q = k + A(t); the
 * overall translation phase of the sHG basis cancels in DMK/EDMK similarity
 * transformations.  The restored full-BZ DMK is then sent through the existing
 * cal_DMR_td() path so the real-space exp(i A.R) phase remains owned by the
 * established sHG DMR implementation.
 */
class TD_KPointSymmetry
{
  public:
    TD_KPointSymmetry() = default;
    ~TD_KPointSymmetry() = default;

    void initialize(const UnitCell& ucell, K_Vectors& kv, const Parallel_2D& pv);

    bool enabled() const { return enabled_; }

    template <typename TR>
    void restore_dmr(elecstate::DensityMatrix<std::complex<double>, TR>& dm,
                     const UnitCell& ucell,
                     const K_Vectors& kv) const
    {
#ifdef __EXX
        if (!enabled_)
        {
            return;
        }
        if (TD_info::td_vel_op == nullptr)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_dmr",
                                     "TD_info is unavailable for sHG restoration");
        }

        const auto restored = restore_sgh_ordered(kv,
                                                   dm.get_DMK_vector(),
                                                   *dm.get_paraV_pointer(),
                                                   ucell,
                                                   TD_info::cart_At_end);
        dm.DMK_full = restored;
        if (dm.get_DMR_vector().empty() || dm.get_DMR_pointer(1) == nullptr)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_dmr", "DMR must be initialized before restoration");
        }

        const int nspin_dm = PARAM.inp.nspin == 2 ? 2 : 1;
        elecstate::DensityMatrix<std::complex<double>, TR> full_dm(dm.get_paraV_pointer(),
                                                                    nspin_dm,
                                                                    kv.kvec_d_full,
                                                                    kv.get_nkstot_full());
        full_dm.get_DMK_vector() = restored;
        full_dm.init_DMR(*dm.get_DMR_pointer(1));
        full_dm.cal_DMR_td(TD_info::td_vel_op->get_phase_hybrid_end(),
                           TD_info::cart_At_end);

        auto& target_dmr = dm.get_DMR_vector();
        const auto& source_dmr = full_dm.get_DMR_vector();
        if (target_dmr.size() != source_dmr.size())
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_dmr", "Spin-resolved DMR layout mismatch");
        }
        for (std::size_t is = 0; is < target_dmr.size(); ++is)
        {
            if (target_dmr[is] == nullptr || source_dmr[is] == nullptr
                || target_dmr[is]->get_nnr() != source_dmr[is]->get_nnr())
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_dmr", "Full and reduced DMR shapes differ");
            }
            std::copy(source_dmr[is]->get_wrapper(),
                      source_dmr[is]->get_wrapper() + source_dmr[is]->get_nnr(),
                      target_dmr[is]->get_wrapper());
        }
#else
        (void)dm;
        (void)ucell;
        (void)kv;
#endif
    }

    template <typename TR>
    void restore_edmk(elecstate::DensityMatrix<std::complex<double>, TR>& dm,
                      const K_Vectors& kv) const
    {
#ifdef __EXX
        if (!enabled_)
        {
            return;
        }
        dm.EDMK_full.clear();
        if (dm.EDMK.empty())
        {
            return;
        }
        if (ucell_ == nullptr || pv_ == nullptr)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_edmk",
                                     "sHG symmetry service is not initialized");
        }

        const int nspin_dm = PARAM.inp.nspin == 2 ? 2 : 1;
        const int nk_ibz = kv.get_nkstot() / nspin_dm;
        if (dm.EDMK.size() != static_cast<std::size_t>(nk_ibz * nspin_dm))
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_edmk", "EDMK representative layout mismatch");
        }
        std::vector<std::vector<std::complex<double>>> active(dm.EDMK.size());
        for (std::size_t ik = 0; ik < dm.EDMK.size(); ++ik)
        {
            active[ik].assign(dm.EDMK[ik].c, dm.EDMK[ik].c + dm.EDMK[ik].size);
        }
        const auto restored = restore_sgh_ordered(kv,
                                                   active,
                                                   *pv_,
                                                   *ucell_,
                                                   TD_info::cart_At_end);
        dm.EDMK_full.resize(restored.size());
        for (std::size_t ik = 0; ik < restored.size(); ++ik)
        {
            const std::size_t rep = static_cast<std::size_t>(kv.ibz_index[ik % kv.get_nkstot_full()]);
            const std::size_t spin_offset = ik / kv.get_nkstot_full();
            const std::size_t active_index = spin_offset * static_cast<std::size_t>(nk_ibz) + rep;
            dm.EDMK_full[ik].create(dm.EDMK[active_index].nr, dm.EDMK[active_index].nc, false);
            std::copy(restored[ik].begin(), restored[ik].end(), dm.EDMK_full[ik].c);
        }
#else
        (void)dm;
        (void)kv;
#endif
    }

#ifdef __EXX
    const ModuleSymmetry::Symmetry_rotation& symmetry_rotation() const { return symrot_; }
#endif

  private:
    bool enabled_ = false;
#ifdef __EXX
    std::vector<std::vector<std::complex<double>>> restore_sgh_ordered(
        const K_Vectors& kv,
        const std::vector<std::vector<std::complex<double>>>& dm_k_ibz,
        const Parallel_2D& pv,
        const UnitCell& ucell,
        const ModuleBase::Vector3<double>& A_cart) const;

    ModuleSymmetry::Symmetry_rotation symrot_;
    const UnitCell* ucell_ = nullptr;
    const Parallel_2D* pv_ = nullptr;
#endif
};

} // namespace module_rt

#endif // TD_KPOINT_SYMMETRY_H
