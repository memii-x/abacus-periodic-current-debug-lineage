#include "td_kpoint_symmetry.h"

#include "source_base/global_variable.h"

#include <cmath>

#ifdef __EXX
#include "source_lcao/module_ri/RI_Util.h"
#endif

namespace module_rt
{

namespace
{

bool equivalent_k(const ModuleBase::Vector3<double>& lhs,
                  const ModuleBase::Vector3<double>& rhs,
                  const double tolerance)
{
    ModuleBase::Vector3<double> delta = lhs - rhs;
    delta.x -= std::round(delta.x);
    delta.y -= std::round(delta.y);
    delta.z -= std::round(delta.z);
    return delta.norm() <= tolerance;
}

bool length_gauge_translation_is_safe(const UnitCell& ucell, const int isym, const int field_axis)
{
    // td_stype=0 uses a periodicized, piecewise linear potential.  A
    // nonsymmorphic translation along the Cartesian field direction can move
    // its reset plane, so R E = E alone is not sufficient.  For this first
    // closure retain only operations whose fractional translation has no
    // component along the field direction.
    const ModuleBase::Vector3<double> translation_cart = ucell.symm.gtrans[isym] * ucell.latvec;
    return std::abs(translation_cart[field_axis]) <= ucell.symm.epsilon;
}

} // namespace

void TD_KPointSymmetry::initialize(const UnitCell& ucell, K_Vectors& kv, const Parallel_2D& pv)
{
    enabled_ = false;
    if (!kv.field_symmetry_active)
    {
        return;
    }

    // This closure has only been derived and validated for the existing
    // length-gauge PBE route.  Do not silently admit velocity/hybrid gauges;
    // their k-space sewing and DMR phases require a separate implementation.
    if (PARAM.inp.td_stype != 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently supports td_stype=0 only");
    }
    if (PARAM.inp.td_vext_dire.size() != 1)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry requires exactly one Cartesian field direction");
    }
    const int field_axis = PARAM.inp.td_vext_dire.front() - 1;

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

    // kvec_ibz_kpoint() retains a legacy max-|k| representative replacement.
    // The first-pass kstar_operation metadata can therefore refer to the old
    // representative.  Rebuild the map only after the final representative
    // list is frozen, and rebuild kstars from the same authoritative mapping.
    const int nspin_dm = PARAM.inp.nspin == 2 ? 2 : 1;
    const int nk_ibz = kv.get_nkstot() / nspin_dm;
    const int nk_full = kv.get_nkstot_full();
    if (nk_ibz <= 0 || nk_full <= 0
        || kv.ibz_index.size() != static_cast<std::size_t>(nk_full)
        || kv.kvec_d_full.size() != static_cast<std::size_t>(nk_full))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "field-symmetry k-point metadata is incomplete");
    }

    kv.kstar_operation.assign(static_cast<std::size_t>(nk_full), -1);
    kv.kstars.clear();
    kv.kstars.resize(static_cast<std::size_t>(nk_ibz));

    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = kv.ibz_index[ik];
        if (rep < 0 || rep >= nk_ibz)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                     "field-symmetry representative index is out of range");
        }

        int matched_operation = -1;
        for (const int isym : kv.field_symmetry_operations)
        {
            if (isym < 0 || isym >= ucell.symm.nrotk)
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                         "field-symmetry operation index is out of range");
            }
            if (!length_gauge_translation_is_safe(ucell, isym, field_axis))
            {
                continue;
            }
            const ModuleBase::Vector3<double> rotated_k = kv.kvec_d_full[ik] * ucell.symm.kgmatrix[isym];
            if (equivalent_k(rotated_k, kv.kvec_d[rep], ucell.symm.epsilon))
            {
                matched_operation = isym;
                break;
            }
        }
        if (matched_operation < 0)
        {
            ModuleBase::WARNING_QUIT(
                "TD_KPointSymmetry::initialize",
                "field-reduced star requires an operation incompatible with the td_stype=0 periodic length-gauge potential");
        }

        kv.kstar_operation[ik] = matched_operation;
        kv.kstars[rep].insert(std::make_pair(matched_operation, kv.kvec_d_full[ik]));
    }

    // Enforce the post-build invariant explicitly.  This catches any future
    // change in representative selection or reciprocal-space conventions
    // before a wrong density matrix reaches force/current evaluation.
    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = kv.ibz_index[ik];
        const int isym = kv.kstar_operation[ik];
        const ModuleBase::Vector3<double> rotated_k = kv.kvec_d_full[ik] * ucell.symm.kgmatrix[isym];
        if (!equivalent_k(rotated_k, kv.kvec_d[rep], ucell.symm.epsilon))
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                     "final field-symmetry k-star invariant failed");
        }
    }

    const auto period = RI_Util::get_Born_vonKarmen_period(kv);
    symrot_.find_irreducible_sector(ucell.symm,
                                    ucell.atoms,
                                    ucell.st,
                                    RI_Util::get_Born_von_Karman_cells(period),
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
