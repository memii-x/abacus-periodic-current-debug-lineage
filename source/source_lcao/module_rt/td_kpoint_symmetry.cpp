#include "td_kpoint_symmetry.h"

#include "source_base/global_variable.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/timer.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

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

void build_sgh_ao_gauge_phases(
    const UnitCell& ucell,
    const ModuleSymmetry::TCdouble& A_direct,
    std::vector<std::complex<double>>& ao_phase)
{
    const int nlocal = PARAM.globalv.nlocal;
    ao_phase.assign(static_cast<std::size_t>(nlocal), std::complex<double>(1.0, 0.0));
    for (int iat = 0; iat < ucell.st.nat; ++iat)
    {
        const int it = ucell.st.iat2it[iat];
        const int ia = ucell.st.iat2ia[iat];
        const auto& tau = ucell.atoms[it].taud[ia];
        const double arg = ModuleBase::TWO_PI
                           * (A_direct.x * tau.x + A_direct.y * tau.y
                              + A_direct.z * tau.z);
        const std::complex<double> phase(std::cos(arg), std::sin(arg));
        const int start = ucell.atoms[it].stapos_wf + ia * ucell.atoms[it].nw;
        for (int iw = 0; iw < ucell.atoms[it].nw; ++iw)
        {
            if (start + iw >= 0 && start + iw < nlocal)
            {
                ao_phase[static_cast<std::size_t>(start + iw)] = phase;
            }
        }
    }
}

void apply_sgh_ao_gauge_to_m(
    const std::vector<std::complex<double>>& ordinary_m,
    const std::vector<std::complex<double>>& ao_phase,
    std::vector<std::complex<double>>& sgh_m,
    const Parallel_2D& pv)
{
    // contruct_2d_rot_mat_ao() stores M=S_0^* in ABACUS's transposed DMK
    // convention.  The HG/sHG relation therefore reads
    //
    //   M_sHG = D_A^dagger M_0 D_A,
    //
    // where D_A(mu)=exp(+i 2*pi A_d.tau_mu).  This is the conjugate of the
    // basis-action identity S_sHG=D_A S_0 D_A^dagger.  Keep this operation
    // explicit so the ordinary M0 cache remains independent of A.
    if (sgh_m.size() != ordinary_m.size())
    {
        sgh_m.resize(ordinary_m.size());
    }
    std::fill(sgh_m.begin(), sgh_m.end(), std::complex<double>(0.0, 0.0));
    const int nlocal = PARAM.globalv.nlocal;
    for (int col = 0; col < nlocal; ++col)
    {
        for (int row = 0; row < nlocal; ++row)
        {
            if (!pv.in_this_processor(row, col))
            {
                continue;
            }
            const int local_row = pv.global2local_row(row);
            const int local_col = pv.global2local_col(col);
            const std::size_t index = static_cast<std::size_t>(
                local_col * pv.get_row_size() + local_row);
            sgh_m[index] = std::conj(ao_phase[static_cast<std::size_t>(row)])
                           * ordinary_m[index]
                           * ao_phase[static_cast<std::size_t>(col)];
        }
    }
}

struct CachedSewing
{
    // Keep the dense form for the distributed fallback.  The production
    // single-process path below uses only the nonzero entries.
    std::vector<std::complex<double>> dense;
    detail::SparseSewingMatrix sparse;
};

detail::SparseSewingMatrix compress_sewing_matrix(
    const std::vector<std::complex<double>>& sewing,
    const Parallel_2D& pv)
{
    const int local_rows = pv.get_row_size();
    const int local_cols = pv.get_col_size();
    if (sewing.size() != static_cast<std::size_t>(pv.get_local_size()))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "sewing matrix has an inconsistent local size");
    }

    // contruct_2d_rot_mat_ao() has already built M from the atom permutation
    // and the l-block rotations.  Read that exact matrix once and retain only
    // its nonzero local entries; this preserves every phase and transpose
    // convention while avoiding a second construction of the block map.
    detail::SparseSewingMatrix sparse;
    sparse.column_offsets.assign(static_cast<std::size_t>(local_cols + 1), 0);
    for (int local_col = 0; local_col < local_cols; ++local_col)
    {
        const int col = pv.local2global_col(local_col);
        if (col < 0 || col >= PARAM.globalv.nlocal)
        {
            continue;
        }
        for (int local_row = 0; local_row < local_rows; ++local_row)
        {
            const int row = pv.local2global_row(local_row);
            if (row < 0 || row >= PARAM.globalv.nlocal)
            {
                continue;
            }
            const std::size_t index = static_cast<std::size_t>(
                local_col * pv.get_row_size() + local_row);
            const std::complex<double> value = sewing[index];
            if (value != std::complex<double>(0.0, 0.0))
            {
                detail::SparseSewingEntry entry;
                entry.row = local_row;
                entry.col = local_col;
                entry.value = value;
                sparse.entries.push_back(entry);
                ++sparse.column_offsets[static_cast<std::size_t>(local_col + 1)];
            }
        }
    }

    for (int col = 1; col <= local_cols; ++col)
    {
        sparse.column_offsets[static_cast<std::size_t>(col)]
            += sparse.column_offsets[static_cast<std::size_t>(col - 1)];
    }
    return sparse;
}

void apply_sgh_ao_gauge_to_sparse(
    const detail::SparseSewingMatrix& ordinary_m,
    const std::vector<std::complex<double>>& ao_phase,
    detail::SparseSewingMatrix& sgh_m,
    const Parallel_2D& pv)
{
    const int nlocal = PARAM.globalv.nlocal;
    if (ao_phase.size() != static_cast<std::size_t>(nlocal))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "AO phase vector has an inconsistent size");
    }

    sgh_m = ordinary_m;
    for (auto& entry : sgh_m.entries)
    {
        if (entry.row < 0 || entry.row >= pv.get_row_size()
            || entry.col < 0 || entry.col >= pv.get_col_size())
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                     "sparse sewing entry has an invalid local index");
        }
        const int row = pv.local2global_row(entry.row);
        const int col = pv.local2global_col(entry.col);
        if (row < 0 || row >= nlocal || col < 0 || col >= nlocal)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                     "sparse sewing entry has an invalid global index");
        }
        entry.value = std::conj(ao_phase[static_cast<std::size_t>(row)])
                      * entry.value
                      * ao_phase[static_cast<std::size_t>(col)];
    }
}

bool can_use_serial_sparse_similarity(const Parallel_2D& pv)
{
    const int nlocal = PARAM.globalv.nlocal;
    return GlobalV::NPROC == 1
           && pv.get_row_size() == nlocal
           && pv.get_col_size() == nlocal
           && pv.get_global_row_size() == nlocal
           && pv.get_global_col_size() == nlocal;
}

void rotate_density_with_sparse_sewing(
    const std::vector<std::complex<double>>& dm_rep,
    const detail::SparseSewingMatrix& sewing,
    const int star_size,
    const Parallel_2D& pv,
    std::vector<std::complex<double>>& dm_full,
    std::vector<std::complex<double>>& tmp)
{
    if (star_size <= 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered", "invalid k-star size");
    }

    const int local_rows = pv.get_row_size();
    const int local_cols = pv.get_col_size();
    if (local_rows != local_cols
        || sewing.column_offsets.size() != static_cast<std::size_t>(local_cols + 1))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "sparse sewing layout is inconsistent with the local matrix");
    }
    const std::size_t nloc = static_cast<std::size_t>(pv.get_local_size());
    if (dm_rep.size() != nloc)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "representative density matrix has an inconsistent local size");
    }
    dm_full.assign(nloc, std::complex<double>(0.0, 0.0));
    tmp.assign(nloc, std::complex<double>(0.0, 0.0));

    if (sewing.column_offsets.front() != 0
        || sewing.column_offsets.back() != sewing.entries.size())
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "sparse sewing column offsets are invalid");
    }
    for (std::size_t i = 0; i + 1 < sewing.column_offsets.size(); ++i)
    {
        if (sewing.column_offsets[i] > sewing.column_offsets[i + 1])
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                     "sparse sewing column offsets are not monotonic");
        }
    }
    for (int m_col = 0; m_col < local_cols; ++m_col)
    {
        const std::size_t begin = sewing.column_offsets[static_cast<std::size_t>(m_col)];
        const std::size_t end = sewing.column_offsets[static_cast<std::size_t>(m_col + 1)];
        for (std::size_t i = begin; i < end; ++i)
        {
            const auto& entry = sewing.entries[i];
            if (entry.col != m_col || entry.row < 0 || entry.row >= local_rows)
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                         "sparse sewing entry does not match its column group");
            }
        }
    }

    // First form tmp(r,c) = sum_p conj(M(p,r)) D(p,c).  Entries are grouped
    // by the M column r.  This keeps the outer traversal in column-major order
    // and avoids rescanning every nonzero for each density-matrix element.
    for (int m_col = 0; m_col < local_cols; ++m_col)
    {
        const std::size_t begin = sewing.column_offsets[static_cast<std::size_t>(m_col)];
        const std::size_t end = sewing.column_offsets[static_cast<std::size_t>(m_col + 1)];
        for (int col = 0; col < local_cols; ++col)
        {
            std::complex<double> value(0.0, 0.0);
            const std::size_t dm_col_offset = static_cast<std::size_t>(col * local_rows);
            for (std::size_t i = begin; i < end; ++i)
            {
                const auto& entry = sewing.entries[i];
                value += std::conj(entry.value)
                         * dm_rep[dm_col_offset + static_cast<std::size_t>(entry.row)];
            }
            tmp[dm_col_offset + static_cast<std::size_t>(m_col)] = value;
        }
    }

    // Then form out(r,c) = sum_p tmp(r,p) M(p,c).  Again consume one M column
    // at a time; both the tmp source row and output column are contiguous.
    for (int m_col = 0; m_col < local_cols; ++m_col)
    {
        const std::size_t begin = sewing.column_offsets[static_cast<std::size_t>(m_col)];
        const std::size_t end = sewing.column_offsets[static_cast<std::size_t>(m_col + 1)];
        auto* output_col = dm_full.data() + static_cast<std::size_t>(m_col * local_rows);
        for (std::size_t i = begin; i < end; ++i)
        {
            const auto& entry = sewing.entries[i];
            const auto* tmp_row = tmp.data() + static_cast<std::size_t>(entry.row * local_rows);
            for (int row = 0; row < local_rows; ++row)
            {
                output_col[row] += tmp_row[row] * entry.value;
            }
        }
    }

    const std::complex<double> factor(1.0 / static_cast<double>(star_size), 0.0);
    for (auto& value : dm_full)
    {
        value *= factor;
    }
}

void rotate_density_with_sewing(
    const std::vector<std::complex<double>>& dm_rep,
    const std::vector<std::complex<double>>& sewing,
    const int star_size,
    const Parallel_2D& pv,
    std::vector<std::complex<double>>& dm_full,
    std::vector<std::complex<double>>& tmp)
{
    if (star_size <= 0)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered", "invalid k-star size");
    }

    const std::size_t nloc = static_cast<std::size_t>(pv.nloc);
    if (dm_full.size() != nloc)
    {
        dm_full.resize(nloc);
    }
    if (tmp.size() != nloc)
    {
        tmp.resize(nloc);
    }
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
}
#endif

} // namespace

void TD_KPointSymmetry::initialize(const UnitCell& ucell, K_Vectors& kv, const Parallel_2D& pv)
{
    ModuleBase::timer::start("TD_KPointSymmetry", "initialize");
    enabled_ = false;
#ifdef __EXX
    // A service can be initialized more than once during an executable's
    // lifetime.  Drop all structure-dependent state before checking the new
    // mode, including the disabled path.
    static_ibz_index_.clear();
    static_kstar_operation_.clear();
    static_star_size_.clear();
    static_sparse_sewing_.clear();
    static_sparse_sewing_valid_ = false;
    symrot_.reset_static_data();
    ucell_ = nullptr;
    pv_ = nullptr;
#endif
    if (!kv.field_symmetry_active)
    {
        ModuleBase::timer::end("TD_KPointSymmetry", "initialize");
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
    // A=0 AO sewing data.  sHG restoration below applies the current A to
    // those cached matrices without rebuilding the structure-dependent part.
    symrot_.cal_Ms(kv, ucell, pv);

    static_ibz_index_ = kv.ibz_index;
    static_kstar_operation_ = kv.kstar_operation;
    static_star_size_.assign(static_cast<std::size_t>(nk_ibz), 0);
    for (int ik = 0; ik < nk_full; ++ik)
    {
        ++static_star_size_[static_cast<std::size_t>(static_ibz_index_[ik])];
    }
    const auto& ordinary_sewing = symrot_.get_Ms();
    if (ordinary_sewing.size() != static_cast<std::size_t>(nk_ibz))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                 "ordinary AO sewing cache has an inconsistent representative size");
    }
    for (int rep = 0; rep < nk_ibz; ++rep)
    {
        if (static_star_size_[static_cast<std::size_t>(rep)] <= 0)
        {
            ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                     "field-symmetry representative has an empty k-star");
        }
        for (const auto& operation : kv.kstars[static_cast<std::size_t>(rep)])
        {
            if (ordinary_sewing[static_cast<std::size_t>(rep)].find(operation.first)
                == ordinary_sewing[static_cast<std::size_t>(rep)].end())
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::initialize",
                                         "ordinary AO sewing cache is missing a k-star operation");
            }
        }
    }

    // The serial restoration path is called at every field/current refresh.
    // Compress each ordinary M0 exactly once after cal_Ms(), retaining the
    // dense matrices for distributed/forensic fallback while the hot path
    // only copies and phases these column-grouped entries.
    if (can_use_serial_sparse_similarity(pv))
    {
        static_sparse_sewing_.assign(
            ordinary_sewing.size(), std::map<int, detail::SparseSewingMatrix>());
        for (int rep = 0; rep < nk_ibz; ++rep)
        {
            for (const auto& operation : kv.kstars[static_cast<std::size_t>(rep)])
            {
                if (operation.first == 0)
                {
                    continue;
                }
                const auto ordinary
                    = ordinary_sewing[static_cast<std::size_t>(rep)].find(operation.first);
                if (ordinary
                    == ordinary_sewing[static_cast<std::size_t>(rep)].end())
                {
                    ModuleBase::WARNING_QUIT(
                        "TD_KPointSymmetry::initialize",
                        "ordinary AO sewing cache is missing an operation");
                }
                static_sparse_sewing_[static_cast<std::size_t>(rep)][operation.first]
                    = compress_sewing_matrix(ordinary->second, pv);
            }
        }
        static_sparse_sewing_valid_ = true;
    }
    if (const char* forensic_mode = std::getenv("ABACUS_TD_SYMMETRY_FORENSIC"))
    {
        if (std::string(forensic_mode) == "DMK")
        {
            ModuleSymmetry::print_symrot_info_R(symrot_, ucell.symm, ucell.lmax, {});
            ModuleSymmetry::print_symrot_info_k(symrot_, kv, ucell);
        }
    }
    ucell_ = &ucell;
    pv_ = &pv;
    enabled_ = true;
    ModuleBase::timer::end("TD_KPointSymmetry", "initialize");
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
    ModuleBase::timer::start("TD_KPointSymmetry", "restore_sgh_prepare");
    const int nspin0 = PARAM.inp.nspin == 2 ? 2 : 1;
    const int nk_ibz = kv.get_nkstot() / nspin0;
    const int nk_full = kv.get_nkstot_full();
    if (kv.ibz_index.size() != static_cast<std::size_t>(nk_full)
        || kv.kstar_operation.size() != static_cast<std::size_t>(nk_full))
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "full-BZ symmetry map is missing or inconsistent");
    }
    if (static_ibz_index_.size() != static_cast<std::size_t>(nk_full)
        || static_kstar_operation_.size() != static_cast<std::size_t>(nk_full)
        || static_star_size_.size() != static_cast<std::size_t>(nk_ibz)
        || kv.ibz_index != static_ibz_index_
        || kv.kstar_operation != static_kstar_operation_)
    {
        ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                 "static field-symmetry cache does not match the supplied k-point map");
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

    const ModuleSymmetry::TCdouble A_direct = vector_potential_direct(ucell, A_cart);
    // The production path uses the explicit AO-frame gauge relation below.
    // A non-unit environment scale is retained only as a forensic escape hatch
    // for reproducing the old shifted-k experiments.
    double sewing_a_scale = 1.0;
    bool shifted_k_forensic = false;
    if (const char* scale_env = std::getenv("ABACUS_TD_SYMMETRY_SEWING_A"))
    {
        char* end = nullptr;
        const double parsed = std::strtod(scale_env, &end);
        if (end != scale_env && *end == '\0')
        {
            sewing_a_scale = parsed;
            shifted_k_forensic = std::abs(parsed - 1.0) > 1.0e-14;
        }
    }
    std::vector<std::complex<double>> ao_phase;
    if (!shifted_k_forensic)
    {
        build_sgh_ao_gauge_phases(ucell, A_direct, ao_phase);
    }
    std::vector<std::map<int, CachedSewing>> sewing_cache(
        static_cast<std::size_t>(nk_ibz));
    // The non-unit scale is an explicitly forensic reproduction of the old
    // shifted-k construction.  Keep it on the dense path even in a serial
    // run so diagnostics cannot silently change their matrix construction.
    const bool use_serial_sparse_similarity
        = !shifted_k_forensic && can_use_serial_sparse_similarity(pv);

    ModuleBase::timer::end("TD_KPointSymmetry", "restore_sgh_prepare");
    ModuleBase::timer::start("TD_KPointSymmetry", "restore_sgh_rotate");

    const auto& ordinary_sewing = symrot_.get_Ms();
    std::vector<std::complex<double>> dm_rotation_tmp;
    if (!use_serial_sparse_similarity)
    {
        dm_rotation_tmp.resize(static_cast<std::size_t>(pv.nloc));
    }
    std::vector<std::vector<std::complex<double>>> dm_k_full;
    dm_k_full.reserve(static_cast<std::size_t>(nk_full * nspin0));
    for (int is = 0; is < nspin0; ++is)
    {
        for (int ik = 0; ik < nk_full; ++ik)
        {
            const int rep = static_ibz_index_[ik];
            const int isym = static_kstar_operation_[ik];
            const auto& dm_rep = dm_k_ibz[rep + is * nk_ibz];
            if (isym < 0 || isym >= ucell.symm.nrotk
                || static_star_size_[static_cast<std::size_t>(rep)] <= 0)
            {
                ModuleBase::WARNING_QUIT("TD_KPointSymmetry::restore_sgh_ordered",
                                         "invalid sHG star operation");
            }

            if (isym == 0)
            {
                const double factor = 1.0 / static_cast<double>(
                    static_star_size_[static_cast<std::size_t>(rep)]);
                dm_k_full.emplace_back(dm_rep.size());
                auto& scaled = dm_k_full.back();
                for (std::size_t i = 0; i < dm_rep.size(); ++i)
                {
                    scaled[i] = factor * dm_rep[i];
                }
                continue;
            }

            auto& rep_cache = sewing_cache[rep];
            auto found = rep_cache.find(isym);
            if (found == rep_cache.end())
            {
                auto inserted = rep_cache.emplace(isym, CachedSewing());
                found = inserted.first;
                bool loaded_persistent_sparse = false;
                if (use_serial_sparse_similarity && static_sparse_sewing_valid_
                    && pv_ == &pv
                    && static_cast<std::size_t>(rep) < static_sparse_sewing_.size())
                {
                    const auto persistent
                        = static_sparse_sewing_[static_cast<std::size_t>(rep)].find(isym);
                    if (persistent
                        != static_sparse_sewing_[static_cast<std::size_t>(rep)].end())
                    {
                        apply_sgh_ao_gauge_to_sparse(persistent->second,
                                                     ao_phase,
                                                     found->second.sparse,
                                                     pv);
                        loaded_persistent_sparse = true;
                    }
                }

                if (!loaded_persistent_sparse)
                {
                    auto& sewing = found->second.dense;
                    if (shifted_k_forensic)
                    {
                        ModuleSymmetry::TCdouble q_rep;
                        q_rep.x = kv.kvec_d[rep].x + sewing_a_scale * A_direct.x;
                        q_rep.y = kv.kvec_d[rep].y + sewing_a_scale * A_direct.y;
                        q_rep.z = kv.kvec_d[rep].z + sewing_a_scale * A_direct.z;
                        sewing = symrot_.contruct_2d_rot_mat_ao(ucell.symm,
                                                                ucell.atoms,
                                                                ucell.st,
                                                                q_rep,
                                                                isym,
                                                                pv);
                    }
                    else
                    {
                        if (static_cast<std::size_t>(rep) >= ordinary_sewing.size())
                        {
                            ModuleBase::WARNING_QUIT(
                                "TD_KPointSymmetry::restore_sgh_ordered",
                                "ordinary AO sewing cache has an invalid representative");
                        }
                        const auto ordinary
                            = ordinary_sewing[static_cast<std::size_t>(rep)].find(isym);
                        if (ordinary == ordinary_sewing[static_cast<std::size_t>(rep)].end())
                        {
                            ModuleBase::WARNING_QUIT(
                                "TD_KPointSymmetry::restore_sgh_ordered",
                                "ordinary AO sewing cache is missing an operation");
                        }
                        apply_sgh_ao_gauge_to_m(ordinary->second, ao_phase, sewing, pv);
                    }
                    if (use_serial_sparse_similarity)
                    {
                        found->second.sparse = compress_sewing_matrix(sewing, pv);
                        // The serial path below consumes only the exact
                        // nonzero entries.  Release the temporary dense
                        // representation before caching the next pair.
                        std::vector<std::complex<double>>().swap(found->second.dense);
                    }
                }
            }
            dm_k_full.emplace_back(dm_rep.size());
            if (use_serial_sparse_similarity)
            {
                rotate_density_with_sparse_sewing(
                    dm_rep,
                    found->second.sparse,
                    static_star_size_[static_cast<std::size_t>(rep)],
                    pv,
                    dm_k_full.back(),
                    dm_rotation_tmp);
            }
            else
            {
                rotate_density_with_sewing(
                    dm_rep,
                    found->second.dense,
                    static_star_size_[static_cast<std::size_t>(rep)],
                    pv,
                    dm_k_full.back(),
                    dm_rotation_tmp);
            }
        }
    }
    ModuleBase::timer::end("TD_KPointSymmetry", "restore_sgh_rotate");
    return dm_k_full;
}
#endif

} // namespace module_rt
