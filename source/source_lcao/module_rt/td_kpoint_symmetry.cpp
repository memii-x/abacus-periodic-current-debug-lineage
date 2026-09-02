#include "td_kpoint_symmetry.h"

#include "source_base/global_variable.h"
#include "source_base/module_external/scalapack_connector.h"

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

#ifdef __EXX
ModuleSymmetry::TCdouble vector_potential_direct(const UnitCell& ucell,
                                                const ModuleBase::Vector3<double>& A_cart)
{
    // cal_DMR_td uses exp[i A_cart . (lat0 * R_i a_i)].  The equivalent
    // reciprocal direct-coordinate shift therefore obeys
    // 2*pi*A_d(i) = lat0 * A_cart.a_i.
    const double factor = ucell.lat0 / ModuleBase::TWO_PI;
    ModuleSymmetry::TCdouble A_direct;
    A_direct.x = factor * (A_cart.x * ucell.latvec.e11
                           + A_cart.y * ucell.latvec.e12
                           + A_cart.z * ucell.latvec.e13);
    A_direct.y = factor * (A_cart.x * ucell.latvec.e21
                           + A_cart.y * ucell.latvec.e22
                           + A_cart.z * ucell.latvec.e23);
    A_direct.z = factor * (A_cart.x * ucell.latvec.e31
                           + A_cart.y * ucell.latvec.e32
                           + A_cart.z * ucell.latvec.e33);
    return A_direct;
}

std::vector<std::complex<double>> rotate_density_with_sewing(
    const std::vector<std::complex<double>>& dm_rep,
    const std::vector<std::complex<double>>& sewing,
    const int star_size,
    const Parallel_2D& pv)
{
    if (star_size <= 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered", "invalid k-star size");
    }

    std::vector<std::complex<double>> dm_full(pv.nloc, 0.0);
    std::vector<std::complex<double>> tmp(pv.nloc, 0.0);
    const char dagger = 'C';
    const char notrans = 'N';
    std::complex<double> alpha(1.0, 0.0);
    const std::complex<double> beta(0.0, 0.0);
    const int nbasis = PARAM.globalv.nlocal;
    const int i1 = 1;

    // ABACUS stores the matrix with the transpose convention used by
    // Symmetry_rotation::rot_matrix_ao:
    //     D^T(k) = M^dagger D^T(k_rep) M.
    ScalapackConnector::gemm(dagger,
                             notrans,
                             nbasis,
                             nbasis,
                             nbasis,
                             alpha,
                             sewing.data(),
                             i1,
                             i1,
                             pv.desc,
                             dm_rep.data(),
                             i1,
                             i1,
                             pv.desc,
                             beta,
                             tmp.data(),
                             i1,
                             i1,
                             pv.desc);

    alpha.real(1.0 / static_cast<double>(star_size));
    ScalapackConnector::gemm(notrans,
                             notrans,
                             nbasis,
                             nbasis,
                             nbasis,
                             alpha,
                             tmp.data(),
                             i1,
                             i1,
                             pv.desc,
                             sewing.data(),
                             i1,
                             i1,
                             pv.desc,
                             beta,
                             dm_full.data(),
                             i1,
                             i1,
                             pv.desc);
    return dm_full;
}
#endif

} // namespace

void TD_KPointSymmetry::initialize(const UnitCell& ucell, K_Vectors& kv, const Parallel_2D& pv)
{
    enabled_ = false;
    if (!kv.field_symmetry_active)
    {
        return;
    }

    // This branch is the first sHG closure.  In the current RT implementation
    // td_stype=2 is the sHG propagation path; length/velocity gauges are kept
    // outside this experimental symmetry route.
    if (PARAM.inp.td_stype != 2)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently supports the sHG td_stype=2 path only");
    }
    if (PARAM.inp.td_vext_dire.size() != 1)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry requires exactly one Cartesian field direction");
    }

#ifdef __EXX
    if (!kv.get_is_mp() || kv.nmp[0] <= 0 || kv.nmp[1] <= 0 || kv.nmp[2] <= 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently requires a regular Monkhorst-Pack k-point mesh");
    }

    // The ordered restoration currently consumes the complete representative
    // set on every rank.  Keep the first sHG closure single-process until the
    // collective DMK gather/scatter contract is implemented.
    if (GlobalV::NPROC != 1)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "td_field_symmetry currently requires one MPI process");
    }

    // kvec_ibz_kpoint() may replace a representative with the max-|k| member.
    // Rebuild the operation map only after the final representatives are fixed.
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
            const ModuleBase::Vector3<double> rotated_k = kv.kvec_d_full[ik] * ucell.symm.kgmatrix[isym];
            if (equivalent_k(rotated_k, kv.kvec_d[rep], ucell.symm.epsilon))
            {
                matched_operation = isym;
                break;
            }
        }
        if (matched_operation < 0)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                     "failed to rebuild the final field-symmetry k-star map");
        }

        kv.kstar_operation[ik] = matched_operation;
        kv.kstars[rep].insert(std::make_pair(matched_operation, kv.kvec_d_full[ik]));
    }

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
                                    RI_Util::get_Born_von_Karmen_cells(period),
                                    period,
                                    ucell.lat);
    symrot_.set_abfs_Lmax(0);

    // cal_Ms initializes the real-spherical-harmonic rotations and the static
    // A=0 AO sewing data.  sHG restoration below constructs the actual sewing
    // matrix at q=k+A(t) for every non-trivial star operation.
    symrot_.cal_Ms(kv, ucell, pv);
    ucell_ = &ucell;
    pv_ = &pv;
    enabled_ = true;
#else
    (void)ucell;
    (void)pv;
    ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize", "td_field_symmetry requires LibRI");
#endif
}

#ifdef __EXX
std::vector<std::vector<std::complex<double>>> TD_KPointSymmetry::restore_sgh_ordered(
    const K_Vectors& kv,
    const std::vector<std::vector<std::complex<double>>>& dm_k_ibz,
    const Parallel_2D& pv,
    const UnitCell& ucell,
    const ModuleBase::Vector3<double>& A_cart) const
{
    const int nspin0 = PARAM.inp.nspin == 2 ? 2 : 1;
    const int nk_ibz = kv.get_nkstot() / nspin0;
    const int nk_full = kv.get_nkstot_full();
    if (kv.ibz_index.size() != static_cast<std::size_t>(nk_full)
        || kv.kstar_operation.size() != static_cast<std::size_t>(nk_full))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "full-BZ symmetry map is missing or inconsistent");
    }
    if (dm_k_ibz.size() != static_cast<std::size_t>(nk_ibz * nspin0))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "representative density-matrix layout is inconsistent");
    }
    for (const auto& dm_rep : dm_k_ibz)
    {
        if (dm_rep.size() != static_cast<std::size_t>(pv.get_local_size()))
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                     "representative density matrix has an inconsistent local size");
        }
    }

    std::vector<int> star_size(static_cast<std::size_t>(nk_ibz), 0);
    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = kv.ibz_index[ik];
        if (rep < 0 || rep >= nk_ibz)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                     "invalid representative index");
        }
        ++star_size[rep];
    }

    const ModuleSymmetry::TCdouble A_direct = vector_potential_direct(ucell, A_cart);
    std::vector<std::map<int, std::vector<std::complex<double>>>> sewing_cache(
        static_cast<std::size_t>(nk_ibz));

    std::vector<std::vector<std::complex<double>>> dm_k_full;
    dm_k_full.reserve(static_cast<std::size_t>(nk_full * nspin0));
    for (int is = 0; is < nspin0; ++is)
    {
        for (int ik = 0; ik < nk_full; ++ik)
        {
            const int rep = kv.ibz_index[ik];
            const int isym = kv.kstar_operation[ik];
            const auto& dm_rep = dm_k_ibz[rep + is * nk_ibz];
            if (isym < 0 || isym >= ucell.symm.nrotk || star_size[rep] <= 0)
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                         "invalid sHG star operation");
            }

            if (isym == 0)
            {
                const double factor = 1.0 / static_cast<double>(star_size[rep]);
                std::vector<std::complex<double>> scaled(dm_rep.size());
                for (std::size_t i = 0; i < dm_rep.size(); ++i)
                {
                    scaled[i] = factor * dm_rep[i];
                }
                dm_k_full.emplace_back(std::move(scaled));
                continue;
            }

            auto& rep_cache = sewing_cache[rep];
            auto found = rep_cache.find(isym);
            if (found == rep_cache.end())
            {
                ModuleSymmetry::TCdouble q_rep;
                q_rep.x = kv.kvec_d[rep].x + A_direct.x;
                q_rep.y = kv.kvec_d[rep].y + A_direct.y;
                q_rep.z = kv.kvec_d[rep].z + A_direct.z;
                found = rep_cache
                            .emplace(isym,
                                     symrot_.contruct_2d_rot_mat_ao(ucell.symm,
                                                                    ucell.atoms,
                                                                    ucell.st,
                                                                    q_rep,
                                                                    isym,
                                                                    pv))
                            .first;
            }
            dm_k_full.emplace_back(
                rotate_density_with_sewing(dm_rep, found->second, star_size[rep], pv));
        }
    }
    return dm_k_full;
}
#endif

} // namespace module_rt
