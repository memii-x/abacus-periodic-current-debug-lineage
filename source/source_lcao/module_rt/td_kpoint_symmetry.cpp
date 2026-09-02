#include "td_kpoint_symmetry.h"

#include "source_base/global_variable.h"

#ifdef __EXX
#include "source_lcao/module_ri/RI_Util.h"
#endif

namespace module_rt
{

void TD_KPointSymmetry::initialize(const UnitCell& ucell, const K_Vectors& kv, const Parallel_2D& pv)
{
    enabled_ = false;
    if (!kv.field_symmetry_active)
    {
        return;
    }

#ifdef __EXX
    // The ordered restoration distributes a representative's aggregated
    // Monkhorst-Pack weight uniformly over its star.  Explicit KPT lists may
    // carry unequal custom weights, so accepting them here would silently
    // change the density/force/current normalization.
    if (!kv.get_is_mp() || kv.nmp[0] <= 0 || kv.nmp[1] <= 0 || kv.nmp[2] <= 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently requires a regular Monkhorst-Pack k-point mesh");
    }

    // restore_dm_ordered currently consumes a complete representative set on
    // every rank.  Keep the first closure deliberately single-process until a
    // collective DMK gather/scatter contract is added.
    if (GlobalV::NPROC != 1)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently requires one MPI process");
    }

    const auto period = RI_Util::get_Born_vonKarmen_period(kv);
    symrot_.find_irreducible_sector(ucell.symm,
                                    ucell.atoms,
                                    ucell.st,
                                    RI_Util::get_Born_von_Karmen_cells(period),
                                    period,
                                    ucell.lat);
    // The field restoration acts on ordinary AO matrices; no RI auxiliary
    // basis rotation is needed for this first route.
    symrot_.set_abfs_Lmax(0);
    symrot_.cal_Ms(kv, ucell, pv);
    enabled_ = true;
#else
    (void)ucell;
    (void)pv;
    ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize", "td_field_symmetry requires LibRI");
#endif
}

} // namespace module_rt
