#include "source_lcao/module_rt/hg_symmetry.h"

#include "source_base/complexmatrix.h"
#include "source_base/constants.h"
#include "source_base/parallel_grid.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/klist.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_lcao/module_rt/hg_field_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace hg_sym
{
namespace
{
using Vec3 = ModuleBase::Vector3<double>;
using Mat3 = ModuleBase::Matrix3;

bool is_identity_matrix3(const Mat3& m, double tol)
{
    const double diffs[9] = {
        m.e11 - 1.0, m.e12, m.e13,
        m.e21, m.e22 - 1.0, m.e23,
        m.e31, m.e32, m.e33 - 1.0
    };
    for (int i = 0; i < 9; ++i)
    {
        if (std::abs(diffs[i]) > tol)
        {
            return false;
        }
    }
    return true;
}

bool same_matrix3(const Mat3& a, const Mat3& b, double tol)
{
    const double diffs[9] = {
        a.e11 - b.e11, a.e12 - b.e12, a.e13 - b.e13,
        a.e21 - b.e21, a.e22 - b.e22, a.e23 - b.e23,
        a.e31 - b.e31, a.e32 - b.e32, a.e33 - b.e33
    };
    for (int i = 0; i < 9; ++i)
    {
        if (std::abs(diffs[i]) > tol)
        {
            return false;
        }
    }
    return true;
}

bool is_integer_vec3(const Vec3& v, double tol)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        if (std::abs(v[axis] - std::round(v[axis])) > tol)
        {
            return false;
        }
    }
    return true;
}

ModuleSymmetry::SpinRotation::Su2 build_spin_matrix(const Mat3& cartesian, bool antiunitary, int npol)
{
    if (npol != 2)
    {
        const ModuleSymmetry::SpinRotation::Su2 ident = {{Z(1.0, 0.0), Z(0.0, 0.0), Z(0.0, 0.0), Z(1.0, 0.0)}};
        return ident;
    }
    const ModuleSymmetry::SpinRotation::Su2 su2 = ModuleSymmetry::SpinRotation::so3_to_su2(cartesian);
    if (!antiunitary)
    {
        return su2;
    }
    // Time reversal on spin-1/2 is Theta = (i * sigma_y) * K, where i * sigma_y = [[0, 1], [-1, 0]].
    // For any U in SU(2), (i * sigma_y) * conj(U) == U * (i * sigma_y).
    const ModuleSymmetry::SpinRotation::Su2 trs_j = {{Z(0.0, 0.0), Z(1.0, 0.0), Z(-1.0, 0.0), Z(0.0, 0.0)}};
    return ModuleSymmetry::SpinRotation::mat2_mul(su2, trs_j);
}

double relative_frobenius_error(const std::vector<Z>& lhs, const std::vector<Z>& rhs)
{
    double diff2 = 0.0;
    double norm2 = 0.0;
    const std::size_t len = lhs.size();
    for (std::size_t i = 0; i < len; ++i)
    {
        diff2 += std::norm(lhs[i] - rhs[i]);
        norm2 += std::norm(rhs[i]);
    }
    return std::sqrt(diff2 / std::max(1.0, norm2));
}

// Compute occupied subspace covariance error between C_mapped = S(C_src) and C_dst in metric S_dst:
//   U = C_dst^dagger * S_dst * C_mapped
//   err = max( ||C_mapped - C_dst * U||_F / max(1, ||C_mapped||_F), ||U^dagger U - I||_F / sqrt(o) ).
double occupied_subspace_error(int n,
                               int o,
                               const Z* c_mapped,
                               const Z* c_dst,
                               const Z* s_dst)
{
    if (o <= 0)
    {
        return 0.0;
    }
    const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(o);
    const std::size_t oo = static_cast<std::size_t>(o) * static_cast<std::size_t>(o);
    // sc_mapped = S_dst * C_mapped (n x o, col-major)
    std::vector<Z> sc_mapped(no, Z(0.0, 0.0));
    for (int col = 0; col < o; ++col)
    {
        const Z* x_col = c_mapped + static_cast<std::size_t>(col) * static_cast<std::size_t>(n);
        Z* y_col = sc_mapped.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(n);
        for (int k = 0; k < n; ++k)
        {
            const Z xk = x_col[k];
            const Z* s_col = s_dst + static_cast<std::size_t>(k) * static_cast<std::size_t>(n);
            for (int i = 0; i < n; ++i)
            {
                y_col[i] += s_col[i] * xk;
            }
        }
    }
    // U = C_dst^dagger * sc_mapped (o x o, col-major)
    std::vector<Z> u(oo, Z(0.0, 0.0));
    for (int j = 0; j < o; ++j)
    {
        const Z* sc_col = sc_mapped.data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(n);
        for (int i = 0; i < o; ++i)
        {
            const Z* cd_col = c_dst + static_cast<std::size_t>(i) * static_cast<std::size_t>(n);
            Z dot(0.0, 0.0);
            for (int r = 0; r < n; ++r)
            {
                dot += std::conj(cd_col[r]) * sc_col[r];
            }
            u[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(j)] = dot;
        }
    }
    // Check unitarity ||U^dagger U - I||_F / sqrt(o)
    double unitarity2 = 0.0;
    for (int j = 0; j < o; ++j)
    {
        const Z* uj = u.data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(o);
        for (int i = 0; i < o; ++i)
        {
            const Z* ui = u.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(o);
            Z entry(0.0, 0.0);
            for (int r = 0; r < o; ++r)
            {
                entry += std::conj(ui[r]) * uj[r];
            }
            if (i == j)
            {
                entry -= Z(1.0, 0.0);
            }
            unitarity2 += std::norm(entry);
        }
    }
    const double unitarity_err = std::sqrt(unitarity2 / static_cast<double>(o));
    // Residual R = C_mapped - C_dst * U
    double res2 = 0.0;
    double norm2 = 0.0;
    for (int j = 0; j < o; ++j)
    {
        const Z* cm_col = c_mapped + static_cast<std::size_t>(j) * static_cast<std::size_t>(n);
        const Z* u_col = u.data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(o);
        std::vector<Z> proj(static_cast<std::size_t>(n), Z(0.0, 0.0));
        for (int k = 0; k < o; ++k)
        {
            const Z ukj = u_col[k];
            const Z* cd_col = c_dst + static_cast<std::size_t>(k) * static_cast<std::size_t>(n);
            for (int i = 0; i < n; ++i)
            {
                proj[static_cast<std::size_t>(i)] += cd_col[i] * ukj;
            }
        }
        for (int i = 0; i < n; ++i)
        {
            res2 += std::norm(cm_col[i] - proj[static_cast<std::size_t>(i)]);
            norm2 += std::norm(cm_col[i]);
        }
    }
    const double proj_err = std::sqrt(res2 / std::max(1.0, norm2));
    return std::max(unitarity_err, proj_err);
}

// Cholesky factorization A = L * L^dagger for Hermitian positive-definite o x o matrix A (col-major).
// Returns false if A is not positive definite.
bool cholesky_hpd(int o, std::vector<Z>& a)
{
    for (int j = 0; j < o; ++j)
    {
        double diag = a[static_cast<std::size_t>(j) + static_cast<std::size_t>(o) * static_cast<std::size_t>(j)].real();
        for (int k = 0; k < j; ++k)
        {
            const Z ljk = a[static_cast<std::size_t>(j) + static_cast<std::size_t>(o) * static_cast<std::size_t>(k)];
            diag -= std::norm(ljk);
        }
        if (!std::isfinite(diag) || diag <= 1.0e-15)
        {
            return false;
        }
        const double ljj = std::sqrt(diag);
        a[static_cast<std::size_t>(j) + static_cast<std::size_t>(o) * static_cast<std::size_t>(j)] = Z(ljj, 0.0);
        for (int i = j + 1; i < o; ++i)
        {
            Z sum = a[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(j)];
            for (int k = 0; k < j; ++k)
            {
                const Z lik = a[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(k)];
                const Z ljk = a[static_cast<std::size_t>(j) + static_cast<std::size_t>(o) * static_cast<std::size_t>(k)];
                sum -= lik * std::conj(ljk);
            }
            a[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(j)] = sum / ljj;
        }
    }
    return true;
}

// Solve (L * L^dagger) * X = B in place for o x o col-major B, given lower-triangular L from cholesky_hpd.
void cholesky_solve(int o, const std::vector<Z>& l_mat, std::vector<Z>& b)
{
    for (int col = 0; col < o; ++col)
    {
        Z* x = b.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(o);
        // Forward substitution: L * y = b
        for (int i = 0; i < o; ++i)
        {
            Z sum = x[i];
            for (int k = 0; k < i; ++k)
            {
                const Z lik = l_mat[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(k)];
                sum -= lik * x[k];
            }
            const double lii = l_mat[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(i)].real();
            x[i] = sum / lii;
        }
        // Backward substitution: L^dagger * x = y
        for (int i = o - 1; i >= 0; --i)
        {
            Z sum = x[i];
            for (int k = i + 1; k < o; ++k)
            {
                const Z lki = l_mat[static_cast<std::size_t>(k) + static_cast<std::size_t>(o) * static_cast<std::size_t>(i)];
                sum -= std::conj(lki) * x[k];
            }
            const double lii = l_mat[static_cast<std::size_t>(i) + static_cast<std::size_t>(o) * static_cast<std::size_t>(i)].real();
            x[i] = sum / lii;
        }
    }
}

bool compute_rotmat_and_spin_for_plan(
    const ModuleSymmetry::StaticMagneticPlan& plan,
    int lmax,
    int npol,
    std::vector<std::vector<ModuleBase::ComplexMatrix>>& rotmat_out,
    std::vector<ModuleSymmetry::SpinRotation::Su2>& spin_out)
{
    const int nops = static_cast<int>(plan.maps.size());
    rotmat_out.clear();
    spin_out.clear();
    if (nops <= 0)
    {
        return false;
    }
    std::vector<Mat3> cartesians(static_cast<std::size_t>(nops));
    spin_out.resize(static_cast<std::size_t>(nops));
    for (int op = 0; op < nops; ++op)
    {
        cartesians[static_cast<std::size_t>(op)] = plan.maps[static_cast<std::size_t>(op)].cartesian;
        const bool is_anti = plan.maps[static_cast<std::size_t>(op)].operation.antiunitary;
        spin_out[static_cast<std::size_t>(op)] = build_spin_matrix(cartesians[static_cast<std::size_t>(op)], is_anti, npol);
    }
    ModuleSymmetry::Symmetry_rotation_k rot_helper;
    const int safe_lmax = std::max(0, lmax);
    rot_helper.cal_rotmat_Slm(cartesians.data(), safe_lmax, nops);
    rotmat_out = rot_helper.rotmat_Slm;
    return static_cast<int>(rotmat_out.size()) == nops;
}

} // namespace

BlockSewingOp make_identity_sewing_op(int basis_size, int npol)
{
    BlockSewingOp op;
    op.operation_index = 0;
    op.antiunitary = false;
    op.is_identity = true;
    op.basis_size = basis_size;
    op.npol = npol;
    return op;
}

StaticHgSymmetry make_fallback_symmetry(int spatial_points,
                                        int nspin,
                                        int npol,
                                        int basis_size,
                                        int total_strings,
                                        const std::string& reason)
{
    StaticHgSymmetry sym;
    sym.spatial_points = spatial_points;
    sym.nspin = nspin;
    sym.npol = npol;
    sym.active = false;
    sym.fallback_reason = reason;
    sym.rep_k.resize(static_cast<std::size_t>(spatial_points));
    sym.k_to_rep_idx.resize(static_cast<std::size_t>(spatial_points));
    sym.k_multiplicity.assign(static_cast<std::size_t>(spatial_points), 1);
    sym.k_sewing.resize(static_cast<std::size_t>(spatial_points));
    sym.rep_little_group.resize(static_cast<std::size_t>(spatial_points));
    const BlockSewingOp ident = make_identity_sewing_op(basis_size, npol);
    for (int k = 0; k < spatial_points; ++k)
    {
        const std::size_t idx = static_cast<std::size_t>(k);
        sym.rep_k[idx] = k;
        sym.k_to_rep_idx[idx] = k;
        sym.k_sewing[idx] = ident;
        sym.rep_little_group[idx].push_back(ident);
    }
    sym.rep_strings.resize(static_cast<std::size_t>(total_strings));
    sym.string_multiplicity.assign(static_cast<std::size_t>(total_strings), 1);
    for (int s = 0; s < total_strings; ++s)
    {
        sym.rep_strings[static_cast<std::size_t>(s)] = s;
    }
    sym.validated_unitary_ops.push_back(0);
    return sym;
}

BlockSewingOp build_block_sewing_op(const UnitCell& cell,
                                    int npol,
                                    int operation_index,
                                    const ModuleSymmetry::StaticMagneticMap& map,
                                    const std::vector<ModuleBase::ComplexMatrix>& rotmat_slm,
                                    const ModuleSymmetry::SpinRotation::Su2& spin_matrix,
                                    const Vec3& k_target_direct)
{
    BlockSewingOp op;
    op.operation_index = operation_index;
    op.antiunitary = map.operation.antiunitary;
    op.npol = npol;

    int total_basis = 0;
    for (int t = 0; t < cell.ntype; ++t)
    {
        total_basis += cell.atoms[t].na * cell.atoms[t].nw * npol;
    }
    op.basis_size = total_basis;

    const double phase_tol = 1.0e-10;
    const bool identity_rot = !op.antiunitary && is_identity_matrix3(map.cartesian, phase_tol);
    bool all_atoms_identity = identity_rot;
    if (all_atoms_identity)
    {
        for (int a = 0; a < cell.nat; ++a)
        {
            const std::size_t au = static_cast<std::size_t>(a);
            if (map.atoms[au] != a)
            {
                all_atoms_identity = false;
                break;
            }
            const ModuleBase::Vector3<int>& r_ret = map.atom_returns[au];
            const double kr = k_target_direct.x * static_cast<double>(r_ret.x)
                              + k_target_direct.y * static_cast<double>(r_ret.y)
                              + k_target_direct.z * static_cast<double>(r_ret.z);
            if (std::abs(kr - std::round(kr)) > phase_tol)
            {
                all_atoms_identity = false;
                break;
            }
        }
    }
    op.is_identity = all_atoms_identity;

    op.blocks.reserve(static_cast<std::size_t>(cell.nat));
    for (int a = 0; a < cell.nat; ++a)
    {
        const std::size_t au = static_cast<std::size_t>(a);
        const int it = cell.st.iat2it[a];
        const int ia_src = cell.st.iat2ia[a];
        const int target_atom = map.atoms[au];
        const int ia_dst = cell.st.iat2ia[target_atom];
        const Atom& atom_spec = cell.atoms[it];
        const int nw = atom_spec.nw;
        const int dim = nw * npol;

        AtomSewingBlock blk;
        blk.source_atom = a;
        blk.target_atom = target_atom;
        blk.atom_offset_src = atom_spec.stapos_wf + ia_src * dim;
        blk.atom_offset_dst = atom_spec.stapos_wf + ia_dst * dim;
        blk.nw_atom = nw;
        blk.npol = npol;
        blk.data.assign(static_cast<std::size_t>(dim) * static_cast<std::size_t>(dim), Z(0.0, 0.0));

        const ModuleBase::Vector3<int>& r_ret = map.atom_returns[au];
        const double kr = k_target_direct.x * static_cast<double>(r_ret.x)
                          + k_target_direct.y * static_cast<double>(r_ret.y)
                          + k_target_direct.z * static_cast<double>(r_ret.z);
        const double arg = -ModuleBase::TWO_PI * kr;
        const Z phase(std::cos(arg), std::sin(arg));

        int iw = 0;
        while (iw < nw)
        {
            const int l = atom_spec.iw2l[static_cast<std::size_t>(iw)];
            const int nm = 2 * l + 1;
            const ModuleBase::ComplexMatrix& tl = rotmat_slm[static_cast<std::size_t>(l)];
            if (npol == 1)
            {
                if (identity_rot)
                {
                    for (int m = 0; m < nm; ++m)
                    {
                        const int idx = iw + m;
                        const std::size_t pos = static_cast<std::size_t>(idx)
                                                + static_cast<std::size_t>(dim) * static_cast<std::size_t>(idx);
                        blk.data[pos] = phase;
                    }
                }
                else
                {
                    for (int m_src = 0; m_src < nm; ++m_src)
                    {
                        for (int m_dst = 0; m_dst < nm; ++m_dst)
                        {
                            const int row = iw + m_dst;
                            const int col = iw + m_src;
                            const std::size_t pos = static_cast<std::size_t>(row)
                                                    + static_cast<std::size_t>(dim) * static_cast<std::size_t>(col);
                            blk.data[pos] = phase * tl(m_dst, m_src);
                        }
                    }
                }
            }
            else
            {
                for (int m_src = 0; m_src < nm; ++m_src)
                {
                    for (int m_dst = 0; m_dst < nm; ++m_dst)
                    {
                        const Z orbital_val = identity_rot
                                                  ? (m_dst == m_src ? phase : Z(0.0, 0.0))
                                                  : (phase * tl(m_dst, m_src));
                        if (orbital_val == Z(0.0, 0.0))
                        {
                            continue;
                        }
                        for (int s_src = 0; s_src < 2; ++s_src)
                        {
                            for (int s_dst = 0; s_dst < 2; ++s_dst)
                            {
                                const int row = (iw + m_dst) * 2 + s_dst;
                                const int col = (iw + m_src) * 2 + s_src;
                                const std::size_t pos = static_cast<std::size_t>(row)
                                                        + static_cast<std::size_t>(dim) * static_cast<std::size_t>(col);
                                blk.data[pos] = orbital_val * spin_matrix[static_cast<std::size_t>(s_dst * 2 + s_src)];
                            }
                        }
                    }
                }
            }
            iw += nm;
        }
        op.blocks.push_back(std::move(blk));
    }
    return op;
}

void apply_orbitals(const BlockSewingOp& op, int n, int ncols, const Z* c_src, Z* c_dst)
{
    if (n <= 0 || ncols <= 0)
    {
        return;
    }
    const std::size_t total = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    if (op.is_identity)
    {
        if (c_src != c_dst)
        {
            std::copy_n(c_src, total, c_dst);
        }
        return;
    }
    std::vector<Z> alias_copy;
    const Z* src_ptr = c_src;
    if (c_src == c_dst)
    {
        alias_copy.assign(c_src, c_src + total);
        src_ptr = alias_copy.data();
    }
    std::fill_n(c_dst, total, Z(0.0, 0.0));
    const std::size_t ld = static_cast<std::size_t>(n);
    for (std::size_t b = 0; b < op.blocks.size(); ++b)
    {
        const AtomSewingBlock& blk = op.blocks[b];
        const int dim = blk.nw_atom * blk.npol;
        const std::size_t dim_u = static_cast<std::size_t>(dim);
        for (int col = 0; col < ncols; ++col)
        {
            const std::size_t col_base = static_cast<std::size_t>(col) * ld;
            const Z* src_col = src_ptr + col_base + static_cast<std::size_t>(blk.atom_offset_src);
            Z* dst_col = c_dst + col_base + static_cast<std::size_t>(blk.atom_offset_dst);
            for (int j = 0; j < dim; ++j)
            {
                const Z x = op.antiunitary ? std::conj(src_col[j]) : src_col[j];
                const Z* b_col = blk.data.data() + static_cast<std::size_t>(j) * dim_u;
                for (int i = 0; i < dim; ++i)
                {
                    dst_col[i] += b_col[i] * x;
                }
            }
        }
    }
}

void apply_adjoint_accumulate(const BlockSewingOp& op,
                              int n,
                              int ncols,
                              double scale,
                              const Z* g_dst,
                              Z* g_rep_accum)
{
    if (n <= 0 || ncols <= 0 || scale == 0.0)
    {
        return;
    }
    const std::size_t total = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    if (op.is_identity)
    {
        for (std::size_t i = 0; i < total; ++i)
        {
            g_rep_accum[i] += scale * g_dst[i];
        }
        return;
    }
    std::vector<Z> alias_copy;
    const Z* dst_ptr = g_dst;
    if (g_dst == g_rep_accum)
    {
        alias_copy.assign(g_dst, g_dst + total);
        dst_ptr = alias_copy.data();
    }
    const std::size_t ld = static_cast<std::size_t>(n);
    for (std::size_t b = 0; b < op.blocks.size(); ++b)
    {
        const AtomSewingBlock& blk = op.blocks[b];
        const int dim = blk.nw_atom * blk.npol;
        const std::size_t dim_u = static_cast<std::size_t>(dim);
        for (int col = 0; col < ncols; ++col)
        {
            const std::size_t col_base = static_cast<std::size_t>(col) * ld;
            const Z* dst_col = dst_ptr + col_base + static_cast<std::size_t>(blk.atom_offset_dst);
            Z* acc_col = g_rep_accum + col_base + static_cast<std::size_t>(blk.atom_offset_src);
            for (int j = 0; j < dim; ++j)
            {
                const Z* b_col = blk.data.data() + static_cast<std::size_t>(j) * dim_u;
                Z sum(0.0, 0.0);
                for (int i = 0; i < dim; ++i)
                {
                    sum += std::conj(b_col[i]) * dst_col[i];
                }
                if (op.antiunitary)
                {
                    sum = std::conj(sum);
                }
                acc_col[j] += scale * sum;
            }
        }
    }
}

void apply_matrix_similarity(const BlockSewingOp& op, int n, const Z* a_src, Z* a_dst)
{
    if (n <= 0)
    {
        return;
    }
    const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
    if (op.is_identity)
    {
        if (a_src != a_dst)
        {
            std::copy_n(a_src, nn, a_dst);
        }
        return;
    }
    // Step 1: tmp = M * A_src^(eta) via column-wise apply_orbitals.
    std::vector<Z> tmp(nn, Z(0.0, 0.0));
    apply_orbitals(op, n, n, a_src, tmp.data());
    // Step 2: a_dst = tmp * M^dagger.
    // Since M maps src block a -> dst block b with matrix B_a,
    // a_dst[:, off_dst + i] = sum_j tmp[:, off_src + j] * conj(B_a[i, j]).
    std::fill_n(a_dst, nn, Z(0.0, 0.0));
    const std::size_t ld = static_cast<std::size_t>(n);
    for (std::size_t b = 0; b < op.blocks.size(); ++b)
    {
        const AtomSewingBlock& blk = op.blocks[b];
        const int dim = blk.nw_atom * blk.npol;
        const std::size_t dim_u = static_cast<std::size_t>(dim);
        for (int i = 0; i < dim; ++i)
        {
            Z* dst_col = a_dst + static_cast<std::size_t>(blk.atom_offset_dst + i) * ld;
            for (int j = 0; j < dim; ++j)
            {
                const Z factor = std::conj(blk.data[static_cast<std::size_t>(i) + dim_u * static_cast<std::size_t>(j)]);
                const Z* tmp_col = tmp.data() + static_cast<std::size_t>(blk.atom_offset_src + j) * ld;
                for (int r = 0; r < n; ++r)
                {
                    dst_col[r] += tmp_col[r] * factor;
                }
            }
        }
    }
}

void project_little_group_gradient(const StaticHgSymmetry& sym,
                                   int rep_idx,
                                   int n,
                                   int ncols,
                                   const Z* c_rep,
                                   Z* g_rep)
{
    if (!sym.active || rep_idx < 0 || rep_idx >= static_cast<int>(sym.rep_little_group.size()) || n <= 0 || ncols <= 0)
    {
        return;
    }
    const std::vector<BlockSewingOp>& group = sym.rep_little_group[static_cast<std::size_t>(rep_idx)];
    const int order = static_cast<int>(group.size());
    if (order <= 1)
    {
        return;
    }
    const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    const std::size_t oo = static_cast<std::size_t>(ncols) * static_cast<std::size_t>(ncols);
    const std::size_t ld = static_cast<std::size_t>(n);
    const std::size_t o_u = static_cast<std::size_t>(ncols);

    // Precompute Cholesky factor of Gram matrix A = C_rep^dagger * C_rep.
    std::vector<Z> gram(oo, Z(0.0, 0.0));
    for (int j = 0; j < ncols; ++j)
    {
        const Z* cj = c_rep + static_cast<std::size_t>(j) * ld;
        for (int i = j; i < ncols; ++i)
        {
            const Z* ci = c_rep + static_cast<std::size_t>(i) * ld;
            Z dot(0.0, 0.0);
            for (int r = 0; r < n; ++r)
            {
                dot += std::conj(ci[r]) * cj[r];
            }
            gram[static_cast<std::size_t>(i) + o_u * static_cast<std::size_t>(j)] = dot;
            if (i != j)
            {
                gram[static_cast<std::size_t>(j) + o_u * static_cast<std::size_t>(i)] = std::conj(dot);
            }
        }
    }
    if (!cholesky_hpd(ncols, gram))
    {
        return;
    }

    std::vector<Z> g_avg(no, Z(0.0, 0.0));
    std::vector<Z> s_c(no, Z(0.0, 0.0));
    std::vector<Z> s_g(no, Z(0.0, 0.0));
    std::vector<Z> u_mat(oo, Z(0.0, 0.0));
    const double inv_order = 1.0 / static_cast<double>(order);

    for (int h = 0; h < order; ++h)
    {
        const BlockSewingOp& op_h = group[static_cast<std::size_t>(h)];
        if (op_h.is_identity)
        {
            for (std::size_t i = 0; i < no; ++i)
            {
                g_avg[i] += inv_order * g_rep[i];
            }
            continue;
        }
        apply_orbitals(op_h, n, ncols, c_rep, s_c.data());
        // Solve (C_rep^dagger C_rep) U_h = C_rep^dagger S_h(C_rep).
        for (int j = 0; j < ncols; ++j)
        {
            const Z* sc_col = s_c.data() + static_cast<std::size_t>(j) * ld;
            for (int i = 0; i < ncols; ++i)
            {
                const Z* c_col = c_rep + static_cast<std::size_t>(i) * ld;
                Z dot(0.0, 0.0);
                for (int r = 0; r < n; ++r)
                {
                    dot += std::conj(c_col[r]) * sc_col[r];
                }
                u_mat[static_cast<std::size_t>(i) + o_u * static_cast<std::size_t>(j)] = dot;
            }
        }
        cholesky_solve(ncols, gram, u_mat);
        apply_orbitals(op_h, n, ncols, g_rep, s_g.data());
        // Accumulate inv_order * S_h(G_rep) * U_h^dagger.
        for (int j = 0; j < ncols; ++j)
        {
            Z* avg_col = g_avg.data() + static_cast<std::size_t>(j) * ld;
            for (int k = 0; k < ncols; ++k)
            {
                const Z factor = inv_order * std::conj(u_mat[static_cast<std::size_t>(j) + o_u * static_cast<std::size_t>(k)]);
                const Z* sg_col = s_g.data() + static_cast<std::size_t>(k) * ld;
                for (int r = 0; r < n; ++r)
                {
                    avg_col[r] += sg_col[r] * factor;
                }
            }
        }
    }
    std::copy(g_avg.begin(), g_avg.end(), g_rep);
}

StaticHgSymmetry build_static_hg_symmetry(const UnitCell& cell,
                                          const K_Vectors& kv,
                                          const hg_fft::FieldMesh& mesh,
                                          const std::vector<int>& occupied,
                                          int basis_size,
                                          const BuildOptions& options,
                                          const FetchKMatrices& fetch_k,
                                          const ExtraOpValidator& extra_validator)
{
    std::vector<std::vector<int>> closed_strings;
    const bool finite_field = options.electric_field.norm() > 0.0;
    if (finite_field)
    {
        for (std::size_t f = 0; f < mesh.families.size(); ++f)
        {
            const std::vector<std::vector<int>>& lines = mesh.families[f].lines;
            for (std::size_t s = 0; s < lines.size(); ++s)
            {
                closed_strings.push_back(lines[s]);
            }
        }
    }
    return build_static_hg_symmetry(
        cell, kv, closed_strings, occupied, basis_size, options, fetch_k, extra_validator);
}

StaticHgSymmetry build_static_hg_symmetry(const UnitCell& cell,
                                          const K_Vectors& kv,
                                          const std::vector<std::vector<int>>& closed_strings_in,
                                          const std::vector<int>& occupied,
                                          int basis_size,
                                          const BuildOptions& options,
                                          const FetchKMatrices& fetch_k,
                                          const ExtraOpValidator& extra_validator)
{
    const int nspin = options.nspin;
    const int channels = (nspin == 2) ? 2 : 1;
    const int npol = (nspin == 4) ? 2 : 1;
    const int nk = kv.get_nks();
    const int spatial_points = (channels > 0 && nk > 0) ? (nk / channels) : 0;

    const bool finite_field = options.electric_field.norm() > 0.0;
    const std::vector<std::vector<int>> empty_strings;
    const std::vector<std::vector<int>>& closed_strings = finite_field ? closed_strings_in : empty_strings;
    const int total_strings = static_cast<int>(closed_strings.size());

    if (!options.symmetry_enabled)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, "symmetry disabled");
    }
    if (spatial_points <= 0 || basis_size <= 0 || cell.nat <= 0 || cell.ntype <= 0)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, "invalid cell or k mesh");
    }
    if (static_cast<int>(occupied.size()) != channels)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, "occupied channel mismatch");
    }
    const ModuleSymmetry::Symmetry& symm = cell.symm;
    if (symm.nrotk <= 0)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings,
                                      "no space-group operations analyzed");
    }

    const double geom_tol = (symm.epsilon > 0.0) ? symm.epsilon : 1.0e-6;

    // Build StaticMagneticGeometry.
    ModuleSymmetry::StaticMagneticGeometry geometry;
    geometry.lattice = cell.latvec;
    geometry.fft = options.fft;

    // For collinear nspin == 2, spin is scalar (uncoupled to spatial axes), so encode
    // distinct (species, collinear_moment) into geometry.species and keep axial moments zero.
    std::map<std::pair<int, long long>, int> collinear_species_map;
    for (int t = 0; t < cell.ntype; ++t)
    {
        const Atom& atom = cell.atoms[t];
        for (int ia = 0; ia < atom.na; ++ia)
        {
            const std::size_t ia_u = static_cast<std::size_t>(ia);
            geometry.positions.push_back(atom.taud[ia_u]);
            if (nspin == 4 && symm.magnetic_nspin4 && ia_u < atom.m_loc_.size())
            {
                geometry.moments.push_back(atom.m_loc_[ia_u]);
            }
            else
            {
                geometry.moments.push_back(Vec3(0.0, 0.0, 0.0));
            }
            if (nspin == 2)
            {
                double mag_val = 0.0;
                if (ia_u < atom.mag.size())
                {
                    mag_val = atom.mag[ia_u];
                }
                else if (ia_u < atom.m_loc_.size())
                {
                    mag_val = atom.m_loc_[ia_u].z;
                }
                const long long quantized = static_cast<long long>(std::llround(mag_val / std::max(geom_tol, 1.0e-6)));
                const std::pair<int, long long> key(t, quantized);
                std::map<std::pair<int, long long>, int>::const_iterator it_sp = collinear_species_map.find(key);
                if (it_sp == collinear_species_map.end())
                {
                    const int new_id = static_cast<int>(collinear_species_map.size());
                    collinear_species_map[key] = new_id;
                    geometry.species.push_back(new_id);
                }
                else
                {
                    geometry.species.push_back(it_sp->second);
                }
            }
            else
            {
                geometry.species.push_back(t);
            }
            if (ia_u < atom.mbl.size())
            {
                const ModuleBase::Vector3<int>& mbl = atom.mbl[ia_u];
                const std::array<int, 3> mob = {{mbl.x, mbl.y, mbl.z}};
                geometry.mobility.push_back(mob);
            }
            else
            {
                const std::array<int, 3> mob = {{1, 1, 1}};
                geometry.mobility.push_back(mob);
            }
        }
    }

    // Build candidate magnetic operations:
    // - unitary ops: 0..nrotk-1 (original UnitCell::symm IDs)
    // - antiunitary ops:
    //     nspin == 1: TRS * gmatrix[0..nrotk-1]
    //     nspin == 2: none (TRS flips spin channels)
    //     nspin == 4: Shubnikov gmatrix_anti[0..nrotk_anti-1] if magnetic_nspin4,
    //                 else grey-group TRS * gmatrix[0..nrotk-1].
    std::vector<ModuleSymmetry::StaticMagneticOperation> candidates;
    auto append_unique_candidate = [&](const ModuleSymmetry::StaticMagneticOperation& op) {
        for (std::size_t i = 0; i < candidates.size(); ++i)
        {
            const ModuleSymmetry::StaticMagneticOperation& prev = candidates[i];
            const Vec3 trans_diff = op.translation - prev.translation;
            if (op.antiunitary == prev.antiunitary
                && same_matrix3(op.direct, prev.direct, geom_tol)
                && is_integer_vec3(trans_diff, geom_tol))
            {
                return;
            }
        }
        candidates.push_back(op);
    };

    for (int op_id = 0; op_id < symm.nrotk; ++op_id)
    {
        ModuleSymmetry::StaticMagneticOperation op;
        op.id = op_id;
        op.antiunitary = false;
        op.direct = symm.gmatrix[op_id];
        op.translation = symm.gtrans[op_id];
        append_unique_candidate(op);
    }
    const bool allow_antiunitary = !(finite_field && options.require_forward_unitary_strings);
    if (allow_antiunitary && nspin == 1)
    {
        for (int op_id = 0; op_id < symm.nrotk; ++op_id)
        {
            ModuleSymmetry::StaticMagneticOperation op;
            op.id = symm.nrotk + op_id;
            op.antiunitary = true;
            op.direct = symm.gmatrix[op_id];
            op.translation = symm.gtrans[op_id];
            append_unique_candidate(op);
        }
    }
    else if (allow_antiunitary && nspin == 4)
    {
        if (symm.magnetic_nspin4)
        {
            for (int j = 0; j < symm.nrotk_anti; ++j)
            {
                ModuleSymmetry::StaticMagneticOperation op;
                op.id = symm.nrotk + j;
                op.antiunitary = true;
                op.direct = symm.gmatrix_anti[j];
                op.translation = symm.gtrans_anti[j];
                append_unique_candidate(op);
            }
        }
        else
        {
            for (int op_id = 0; op_id < symm.nrotk; ++op_id)
            {
                ModuleSymmetry::StaticMagneticOperation op;
                op.id = symm.nrotk + op_id;
                op.antiunitary = true;
                op.direct = symm.gmatrix[op_id];
                op.translation = symm.gtrans[op_id];
                append_unique_candidate(op);
            }
        }
    }

    const std::vector<Vec3> spatial_k(kv.kvec_d.begin(), kv.kvec_d.begin() + spatial_points);

    ModuleSymmetry::StaticMagneticPlan plan;
    try
    {
        plan = ModuleSymmetry::make_static_magnetic_plan(
            geometry, candidates, options.electric_field, spatial_k, closed_strings, geom_tol);
    }
    catch (const std::exception& e)
    {
        const std::string reason = std::string("geometric magnetic plan rejected: ") + e.what();
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, reason);
    }

    if (plan.maps.size() <= 1)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings,
                                      "trivial geometric magnetic subgroup");
    }

    std::vector<std::vector<ModuleBase::ComplexMatrix>> rotmat_slm;
    std::vector<ModuleSymmetry::SpinRotation::Su2> spin_mats;
    if (!compute_rotmat_and_spin_for_plan(plan, cell.lmax, npol, rotmat_slm, spin_mats))
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings,
                                      "failed to build orbital/spinor rotation matrices");
    }

    // Discrete covariance validation on k weights, string orientation, initial H, S, and occupied C.
    const bool check_wk = static_cast<int>(kv.wk.size()) >= nk;
    const bool check_forward_strings = finite_field && options.require_forward_unitary_strings && !closed_strings.empty();
    if (fetch_k || extra_validator || check_wk || check_forward_strings)
    {
        const std::size_t nn = static_cast<std::size_t>(basis_size) * static_cast<std::size_t>(basis_size);
        std::vector<std::vector<std::vector<Z>>> h_mats(static_cast<std::size_t>(channels));
        std::vector<std::vector<std::vector<Z>>> s_mats(static_cast<std::size_t>(channels));
        std::vector<std::vector<std::vector<Z>>> c_mats(static_cast<std::size_t>(channels));
        if (fetch_k)
        {
            for (int spin = 0; spin < channels; ++spin)
            {
                const std::size_t sp_u = static_cast<std::size_t>(spin);
                const int o = occupied[sp_u];
                const std::size_t no = static_cast<std::size_t>(basis_size) * static_cast<std::size_t>(o);
                h_mats[sp_u].resize(static_cast<std::size_t>(spatial_points));
                s_mats[sp_u].resize(static_cast<std::size_t>(spatial_points));
                c_mats[sp_u].resize(static_cast<std::size_t>(spatial_points));
                for (int k = 0; k < spatial_points; ++k)
                {
                    const std::size_t ku = static_cast<std::size_t>(k);
                    h_mats[sp_u][ku].assign(nn, Z(0.0, 0.0));
                    s_mats[sp_u][ku].assign(nn, Z(0.0, 0.0));
                    c_mats[sp_u][ku].assign(no, Z(0.0, 0.0));
                    Z* c_ptr = (o > 0) ? c_mats[sp_u][ku].data() : nullptr;
                    fetch_k(spin, k, h_mats[sp_u][ku].data(), s_mats[sp_u][ku].data(), c_ptr);
                }
            }
        }

        const int nops = static_cast<int>(plan.maps.size());
        std::vector<bool> allowed(static_cast<std::size_t>(nops), true);
        std::vector<std::string> rejections = plan.rejected;
        std::vector<Z> mat_mapped(nn, Z(0.0, 0.0));

        for (int op_idx = 0; op_idx < nops; ++op_idx)
        {
            const std::size_t op_u = static_cast<std::size_t>(op_idx);
            const ModuleSymmetry::StaticMagneticMap& map = plan.maps[op_u];
            const bool is_ident = !map.operation.antiunitary
                                  && is_identity_matrix3(map.operation.direct, geom_tol)
                                  && is_integer_vec3(map.operation.translation, geom_tol);

            std::vector<BlockSewingOp> k_ops;
            if (fetch_k || extra_validator)
            {
                k_ops.resize(static_cast<std::size_t>(spatial_points));
                for (int k = 0; k < spatial_points; ++k)
                {
                    const int target_k = map.points[static_cast<std::size_t>(k)];
                    k_ops[static_cast<std::size_t>(k)] = build_block_sewing_op(
                        cell, npol, op_idx, map, rotmat_slm[op_u], spin_mats[op_u],
                        spatial_k[static_cast<std::size_t>(target_k)]);
                }
            }

            if (is_ident)
            {
                allowed[op_u] = true;
                continue;
            }

            double max_s_err = 0.0;
            double max_h_err = 0.0;
            double max_occ_err = 0.0;
            int nonfinite_err = 0;
            int wk_mismatch = 0;
            int reversed_string = 0;
            if (check_forward_strings)
            {
                if (map.operation.antiunitary)
                {
                    reversed_string = 1;
                }
                else
                {
                    for (std::size_t s = 0; s < closed_strings.size() && !reversed_string; ++s)
                    {
                        const std::vector<int>& src_str = closed_strings[s];
                        const int len = static_cast<int>(src_str.size());
                        bool matched_forward = false;
                        for (std::size_t t = 0; t < closed_strings.size() && !matched_forward; ++t)
                        {
                            const std::vector<int>& dst_str = closed_strings[t];
                            if (static_cast<int>(dst_str.size()) != len)
                            {
                                continue;
                            }
                            for (int shift = 0; shift < len; ++shift)
                            {
                                bool ok_shift = true;
                                for (int j = 0; j < len; ++j)
                                {
                                    if (map.points[static_cast<std::size_t>(src_str[static_cast<std::size_t>(j)])]
                                        != dst_str[static_cast<std::size_t>((shift + j) % len)])
                                    {
                                        ok_shift = false;
                                        break;
                                    }
                                }
                                if (ok_shift)
                                {
                                    matched_forward = true;
                                    break;
                                }
                            }
                        }
                        if (!matched_forward)
                        {
                            reversed_string = 1;
                        }
                    }
                }
            }
            if (check_wk)
            {
                for (int spin = 0; spin < channels && !wk_mismatch; ++spin)
                {
                    const int offset = spin * spatial_points;
                    for (int k = 0; k < spatial_points; ++k)
                    {
                        const int target_k = map.points[static_cast<std::size_t>(k)];
                        const double wk_src = kv.wk[static_cast<std::size_t>(offset + k)];
                        const double wk_dst = kv.wk[static_cast<std::size_t>(offset + target_k)];
                        if (!std::isfinite(wk_src) || !std::isfinite(wk_dst) || wk_src <= 0.0 || wk_dst <= 0.0
                            || std::abs(wk_src - wk_dst) > 1.0e-12 * std::max(1.0, std::max(wk_src, wk_dst)))
                        {
                            wk_mismatch = 1;
                            break;
                        }
                    }
                }
            }
            if (fetch_k)
            {
                for (int spin = 0; spin < channels; ++spin)
                {
                    const std::size_t sp_u = static_cast<std::size_t>(spin);
                    const int o = occupied[sp_u];
                    std::vector<Z> c_mapped(static_cast<std::size_t>(basis_size) * static_cast<std::size_t>(o),
                                            Z(0.0, 0.0));
                    for (int k = 0; k < spatial_points; ++k)
                    {
                        const std::size_t ku = static_cast<std::size_t>(k);
                        const std::size_t target_u = static_cast<std::size_t>(map.points[ku]);
                        const BlockSewingOp& k_op = k_ops[ku];

                        apply_matrix_similarity(k_op, basis_size, s_mats[sp_u][ku].data(), mat_mapped.data());
                        const double s_err = relative_frobenius_error(mat_mapped, s_mats[sp_u][target_u]);
                        if (!std::isfinite(s_err))
                        {
                            nonfinite_err = 1;
                        }
                        else if (s_err > max_s_err)
                        {
                            max_s_err = s_err;
                        }

                        apply_matrix_similarity(k_op, basis_size, h_mats[sp_u][ku].data(), mat_mapped.data());
                        const double h_err = relative_frobenius_error(mat_mapped, h_mats[sp_u][target_u]);
                        if (!std::isfinite(h_err))
                        {
                            nonfinite_err = 1;
                        }
                        else if (h_err > max_h_err)
                        {
                            max_h_err = h_err;
                        }

                        if (o > 0)
                        {
                            apply_orbitals(k_op, basis_size, o, c_mats[sp_u][ku].data(), c_mapped.data());
                            const double occ_err = occupied_subspace_error(
                                basis_size, o, c_mapped.data(), c_mats[sp_u][target_u].data(),
                                s_mats[sp_u][target_u].data());
                            if (!std::isfinite(occ_err))
                            {
                                nonfinite_err = 1;
                            }
                            else if (occ_err > max_occ_err)
                            {
                                max_occ_err = occ_err;
                            }
                        }
                    }
                }
            }
            Parallel_Reduce::reduce_max(max_s_err);
            Parallel_Reduce::reduce_max(max_h_err);
            Parallel_Reduce::reduce_max(max_occ_err);
            Parallel_Reduce::reduce_max(nonfinite_err);
            Parallel_Reduce::reduce_max(wk_mismatch);
            Parallel_Reduce::reduce_max(reversed_string);

            int extra_ok = 1;
            if (extra_validator)
            {
                const bool local_extra = extra_validator(map, k_ops);
                extra_ok = local_extra ? 1 : 0;
            }
            Parallel_Reduce::reduce_min(extra_ok);

            const bool finite_errs = (nonfinite_err == 0)
                                     && std::isfinite(max_s_err)
                                     && std::isfinite(max_h_err)
                                     && std::isfinite(max_occ_err);
            const bool cov_ok = finite_errs && (wk_mismatch == 0) && (reversed_string == 0)
                                && (max_s_err <= options.tolerance)
                                && (max_h_err <= options.tolerance)
                                && (max_occ_err <= options.tolerance)
                                && (extra_ok != 0);
            allowed[op_u] = cov_ok;
            if (!cov_ok)
            {
                std::ostringstream oss;
                oss << "op=" << map.operation.id << " anti=" << (map.operation.antiunitary ? 1 : 0)
                    << " wk_mismatch=" << wk_mismatch
                    << " reversed_str=" << reversed_string
                    << " nonfinite=" << nonfinite_err
                    << " s_err=" << max_s_err << " h_err=" << max_h_err
                    << " occ_err=" << max_occ_err << " extra_ok=" << extra_ok;
                rejections.push_back(oss.str());
            }
        }

        std::vector<int> kept;
        try
        {
            kept = ModuleSymmetry::static_magnetic_closed_subset(plan, allowed, geom_tol);
        }
        catch (const std::exception& e)
        {
            const std::string reason = std::string("closed subgroup extraction failed: ") + e.what();
            return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, reason);
        }

        if (kept.size() <= 1)
        {
            StaticHgSymmetry fallback = make_fallback_symmetry(
                spatial_points, nspin, npol, basis_size, total_strings,
                "discrete H/S/occupied covariance rejected all nontrivial operations");
            fallback.plan.rejected = std::move(rejections);
            return fallback;
        }

        if (static_cast<int>(kept.size()) < nops)
        {
            std::vector<ModuleSymmetry::StaticMagneticOperation> kept_ops;
            kept_ops.reserve(kept.size());
            for (std::size_t i = 0; i < kept.size(); ++i)
            {
                kept_ops.push_back(plan.maps[static_cast<std::size_t>(kept[i])].operation);
            }
            try
            {
                plan = ModuleSymmetry::make_static_magnetic_plan(
                    geometry, kept_ops, options.electric_field, spatial_k, closed_strings, geom_tol);
            }
            catch (const std::exception& e)
            {
                const std::string reason = std::string("rebuilding validated subgroup failed: ") + e.what();
                return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings, reason);
            }
            if (!compute_rotmat_and_spin_for_plan(plan, cell.lmax, npol, rotmat_slm, spin_mats))
            {
                return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings,
                                              "failed to rebuild orbital/spinor rotation matrices");
            }
        }
        plan.rejected = std::move(rejections);
    }

    if (plan.maps.size() <= 1)
    {
        return make_fallback_symmetry(spatial_points, nspin, npol, basis_size, total_strings,
                                      "trivial validated magnetic subgroup");
    }

    // Assemble final StaticHgSymmetry tables.
    StaticHgSymmetry sym;
    sym.spatial_points = spatial_points;
    sym.nspin = nspin;
    sym.npol = npol;
    sym.plan = std::move(plan);
    sym.rep_k = sym.plan.point_representatives;
    const int n_rep = static_cast<int>(sym.rep_k.size());

    std::vector<int> full_to_rep_idx(static_cast<std::size_t>(spatial_points), -1);
    sym.k_multiplicity.resize(static_cast<std::size_t>(n_rep), 0);
    for (int r = 0; r < n_rep; ++r)
    {
        const int rk = sym.rep_k[static_cast<std::size_t>(r)];
        full_to_rep_idx[static_cast<std::size_t>(rk)] = r;
        sym.k_multiplicity[static_cast<std::size_t>(r)] = sym.plan.point_multiplicity[static_cast<std::size_t>(rk)];
    }
    sym.k_to_rep_idx.resize(static_cast<std::size_t>(spatial_points), 0);
    sym.k_sewing.resize(static_cast<std::size_t>(spatial_points));
    for (int k = 0; k < spatial_points; ++k)
    {
        const std::size_t ku = static_cast<std::size_t>(k);
        const int source_k = sym.plan.point_source[ku];
        const int op_idx = sym.plan.point_operation[ku];
        sym.k_to_rep_idx[ku] = full_to_rep_idx[static_cast<std::size_t>(source_k)];
        sym.k_sewing[ku] = build_block_sewing_op(
            cell, npol, op_idx, sym.plan.maps[static_cast<std::size_t>(op_idx)],
            rotmat_slm[static_cast<std::size_t>(op_idx)],
            spin_mats[static_cast<std::size_t>(op_idx)],
            spatial_k[ku]);
    }

    // Build little-group sewing operators for each representative k-point.
    sym.rep_little_group.resize(static_cast<std::size_t>(n_rep));
    for (int r = 0; r < n_rep; ++r)
    {
        const int rk = sym.rep_k[static_cast<std::size_t>(r)];
        const std::size_t rku = static_cast<std::size_t>(rk);
        for (std::size_t op_u = 0; op_u < sym.plan.maps.size(); ++op_u)
        {
            if (sym.plan.maps[op_u].points[rku] == rk)
            {
                const BlockSewingOp lg_op = build_block_sewing_op(
                    cell, npol, static_cast<int>(op_u), sym.plan.maps[op_u],
                    rotmat_slm[op_u], spin_mats[op_u], spatial_k[rku]);
                sym.rep_little_group[static_cast<std::size_t>(r)].push_back(lg_op);
            }
        }
    }

    // Representative strings and string orbit multiplicities.
    sym.rep_strings = sym.plan.string_representatives;
    sym.string_multiplicity.assign(sym.rep_strings.size(), 0);
    std::map<int, int> rep_str_pos;
    for (std::size_t i = 0; i < sym.rep_strings.size(); ++i)
    {
        rep_str_pos[sym.rep_strings[i]] = static_cast<int>(i);
    }
    for (std::size_t s = 0; s < sym.plan.strings.size(); ++s)
    {
        const int rep_s = sym.plan.strings[s].representative;
        const std::map<int, int>::const_iterator found = rep_str_pos.find(rep_s);
        if (found != rep_str_pos.end())
        {
            ++sym.string_multiplicity[static_cast<std::size_t>(found->second)];
        }
    }

    // Spatial unitary subgroup operation IDs (original indices in [0, symm.nrotk)).
    for (std::size_t op_u = 0; op_u < sym.plan.maps.size(); ++op_u)
    {
        const ModuleSymmetry::StaticMagneticOperation& op = sym.plan.maps[op_u].operation;
        if (!op.antiunitary && op.id >= 0 && op.id < symm.nrotk)
        {
            sym.validated_unitary_ops.push_back(op.id);
        }
    }
    std::sort(sym.validated_unitary_ops.begin(), sym.validated_unitary_ops.end());

    sym.active = true;
    sym.fallback_reason.clear();
    return sym;
}

void restore_full_orbitals(const StaticHgSymmetry& sym,
                           int n,
                           int ncols,
                           const std::vector<std::vector<Z>>& c_rep,
                           std::vector<std::vector<Z>>& c_full)
{
    const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    c_full.assign(static_cast<std::size_t>(sym.spatial_points), std::vector<Z>(no, Z(0.0, 0.0)));
    for (int k = 0; k < sym.spatial_points; ++k)
    {
        const std::size_t ku = static_cast<std::size_t>(k);
        const int rep_idx = sym.k_to_rep_idx[ku];
        apply_orbitals(sym.k_sewing[ku], n, ncols,
                       c_rep[static_cast<std::size_t>(rep_idx)].data(),
                       c_full[ku].data());
    }
}

void restore_full_orbitals(
    const StaticHgSymmetry& sym,
    int n,
    int ncols,
    const std::function<void(int rep_idx, Z* c_out, double* ekb_out)>& read_rep,
    const std::function<void(int k_full, const Z* c_in, const double* ekb_in)>& write_full,
    bool with_energies)
{
    const int n_rep = static_cast<int>(sym.rep_k.size());
    const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    std::vector<std::vector<Z>> rep_c(static_cast<std::size_t>(n_rep), std::vector<Z>(no, Z(0.0, 0.0)));
    std::vector<std::vector<double>> rep_e;
    if (with_energies)
    {
        rep_e.assign(static_cast<std::size_t>(n_rep), std::vector<double>(static_cast<std::size_t>(ncols), 0.0));
    }
    for (int r = 0; r < n_rep; ++r)
    {
        const std::size_t ru = static_cast<std::size_t>(r);
        double* e_ptr = with_energies ? rep_e[ru].data() : nullptr;
        read_rep(r, rep_c[ru].data(), e_ptr);
    }
    std::vector<Z> dst_buf(no, Z(0.0, 0.0));
    for (int k = 0; k < sym.spatial_points; ++k)
    {
        const std::size_t ku = static_cast<std::size_t>(k);
        const int r = sym.k_to_rep_idx[ku];
        const std::size_t ru = static_cast<std::size_t>(r);
        apply_orbitals(sym.k_sewing[ku], n, ncols, rep_c[ru].data(), dst_buf.data());
        const double* e_ptr = with_energies ? rep_e[ru].data() : nullptr;
        write_full(k, dst_buf.data(), e_ptr);
    }
}

namespace
{
struct IntegerGridOp
{
    int a00 = 1;
    int a01 = 0;
    int a02 = 0;
    int a10 = 0;
    int a11 = 1;
    int a12 = 0;
    int a20 = 0;
    int a21 = 0;
    int a22 = 1;
    int t0 = 0;
    int t1 = 0;
    int t2 = 0;
    double spin_factor = 1.0;
    Mat3 cartesian;
};

int positive_mod(long long v, int n)
{
    const int rem = static_cast<int>(v % static_cast<long long>(n));
    return rem < 0 ? (rem + n) : rem;
}

bool build_integer_grid_ops(const ModuleSymmetry::StaticMagneticPlan& plan,
                            const std::array<int, 3>& fft,
                            std::vector<IntegerGridOp>& out)
{
    const int nx = fft[0];
    const int ny = fft[1];
    const int nz = fft[2];
    const double n_vec[3] = {static_cast<double>(nx), static_cast<double>(ny), static_cast<double>(nz)};
    out.clear();
    out.reserve(plan.maps.size());
    for (std::size_t op_idx = 0; op_idx < plan.maps.size(); ++op_idx)
    {
        const ModuleSymmetry::StaticMagneticMap& map = plan.maps[op_idx];
        const Mat3& d = map.operation.direct;
        const double raw[3][3] = {
            {d.e11, d.e12, d.e13},
            {d.e21, d.e22, d.e23},
            {d.e31, d.e32, d.e33}
        };
        int coef[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                // mapped_j * n_j = sum_i (x_i / n_i) * raw[i][j] * n_j + trans_j * n_j
                const double scaled = raw[i][j] * (n_vec[j] / n_vec[i]);
                const double rounded = std::round(scaled);
                if (std::abs(scaled - rounded) > 1.0e-6)
                {
                    return false;
                }
                coef[i][j] = static_cast<int>(std::llround(rounded));
            }
        }
        int tr[3] = {0, 0, 0};
        for (int j = 0; j < 3; ++j)
        {
            const double scaled = map.operation.translation[j] * n_vec[j];
            const double rounded = std::round(scaled);
            if (std::abs(scaled - rounded) > 1.0e-6)
            {
                return false;
            }
            tr[j] = positive_mod(std::llround(rounded), fft[static_cast<std::size_t>(j)]);
        }
        IntegerGridOp g;
        g.a00 = coef[0][0];
        g.a01 = coef[0][1];
        g.a02 = coef[0][2];
        g.a10 = coef[1][0];
        g.a11 = coef[1][1];
        g.a12 = coef[1][2];
        g.a20 = coef[2][0];
        g.a21 = coef[2][1];
        g.a22 = coef[2][2];
        g.t0 = tr[0];
        g.t1 = tr[1];
        g.t2 = tr[2];
        const double parity = map.operation.antiunitary ? -1.0 : 1.0;
        g.spin_factor = parity * map.cartesian.Det();
        g.cartesian = map.cartesian;
        out.push_back(g);
    }
    return true;
}

bool build_fft_orbits(const ModuleSymmetry::StaticMagneticPlan& plan,
                      const std::array<int, 3>& fft,
                      std::vector<int>& orbit_offsets,
                      std::vector<int>& orbit_members)
{
    std::vector<IntegerGridOp> ops;
    if (!build_integer_grid_ops(plan, fft, ops) || ops.size() <= 1)
    {
        return false;
    }
    const int nx = fft[0];
    const int ny = fft[1];
    const int nz = fft[2];
    const int size = nx * ny * nz;
    if (size <= 0)
    {
        return false;
    }
    std::vector<unsigned char> visited(static_cast<std::size_t>(size), 0);
    orbit_offsets.clear();
    orbit_members.clear();
    orbit_members.reserve(static_cast<std::size_t>(size));
    orbit_offsets.push_back(0);
    const std::size_t nops = ops.size();
    for (int x = 0; x < nx; ++x)
    {
        for (int y = 0; y < ny; ++y)
        {
            const int xy = x * ny + y;
            for (int z = 0; z < nz; ++z)
            {
                const int seed = xy * nz + z;
                if (visited[static_cast<std::size_t>(seed)])
                {
                    continue;
                }
                for (std::size_t op_idx = 0; op_idx < nops; ++op_idx)
                {
                    const IntegerGridOp& g = ops[op_idx];
                    const int tx = positive_mod(
                        static_cast<long long>(x) * g.a00 + static_cast<long long>(y) * g.a10
                            + static_cast<long long>(z) * g.a20 + g.t0,
                        nx);
                    const int ty = positive_mod(
                        static_cast<long long>(x) * g.a01 + static_cast<long long>(y) * g.a11
                            + static_cast<long long>(z) * g.a21 + g.t1,
                        ny);
                    const int tz = positive_mod(
                        static_cast<long long>(x) * g.a02 + static_cast<long long>(y) * g.a12
                            + static_cast<long long>(z) * g.a22 + g.t2,
                        nz);
                    const int dst = (tx * ny + ty) * nz + tz;
                    const std::size_t dst_u = static_cast<std::size_t>(dst);
                    if (!visited[dst_u])
                    {
                        visited[dst_u] = 1;
                        orbit_members.push_back(dst);
                    }
                }
                orbit_offsets.push_back(static_cast<int>(orbit_members.size()));
            }
        }
    }
    return static_cast<int>(orbit_members.size()) == size;
}

void symmetrize_scalar_with_orbits(const std::vector<int>& orbit_offsets,
                                   const std::vector<int>& orbit_members,
                                   int nspin,
                                   std::vector<std::vector<double>>& density)
{
    const std::size_t n_orbits = orbit_offsets.size() > 0 ? (orbit_offsets.size() - 1) : 0;
    for (int c = 0; c < nspin; ++c)
    {
        double* rho = density[static_cast<std::size_t>(c)].data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t o = 0; o < n_orbits; ++o)
        {
            const int begin = orbit_offsets[o];
            const int end = orbit_offsets[o + 1];
            const int count = end - begin;
            if (count <= 1)
            {
                continue;
            }
            double sum = 0.0;
            for (int p = begin; p < end; ++p)
            {
                sum += rho[orbit_members[static_cast<std::size_t>(p)]];
            }
            const double avg = sum / static_cast<double>(count);
            for (int p = begin; p < end; ++p)
            {
                rho[orbit_members[static_cast<std::size_t>(p)]] = avg;
            }
        }
    }
}
} // namespace

void symmetrize_realspace_density(const ModuleSymmetry::StaticMagneticPlan& plan,
                                  const std::array<int, 3>& fft,
                                  int nspin,
                                  std::vector<std::vector<double>>& density)
{
    const int nops = static_cast<int>(plan.maps.size());
    if (nops <= 1)
    {
        return;
    }
    const int nx = fft[0];
    const int ny = fft[1];
    const int nz = fft[2];
    const int size = nx * ny * nz;
    if (size <= 0 || static_cast<int>(density.size()) < nspin)
    {
        return;
    }
    for (int c = 0; c < nspin; ++c)
    {
        if (static_cast<int>(density[static_cast<std::size_t>(c)].size()) != size)
        {
            return;
        }
    }

    std::vector<IntegerGridOp> int_ops;
    const bool use_int_ops = build_integer_grid_ops(plan, fft, int_ops);

    std::vector<std::vector<double>> averaged(
        static_cast<std::size_t>(nspin), std::vector<double>(static_cast<std::size_t>(size), 0.0));
    const double inv_nops = 1.0 / static_cast<double>(nops);

    if (use_int_ops)
    {
        for (int op_idx = 0; op_idx < nops; ++op_idx)
        {
            const IntegerGridOp& g = int_ops[static_cast<std::size_t>(op_idx)];
            if (nspin == 4)
            {
                const double sf = g.spin_factor;
                const Mat3& cart = g.cartesian;
                const double* d0 = density[0].data();
                const double* d1 = density[1].data();
                const double* d2 = density[2].data();
                const double* d3 = density[3].data();
                double* a0 = averaged[0].data();
                double* a1 = averaged[1].data();
                double* a2 = averaged[2].data();
                double* a3 = averaged[3].data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int x = 0; x < nx; ++x)
                {
                    const long long x0 = static_cast<long long>(x) * g.a00 + g.t0;
                    const long long x1 = static_cast<long long>(x) * g.a01 + g.t1;
                    const long long x2 = static_cast<long long>(x) * g.a02 + g.t2;
                    for (int y = 0; y < ny; ++y)
                    {
                        const long long xy0 = x0 + static_cast<long long>(y) * g.a10;
                        const long long xy1 = x1 + static_cast<long long>(y) * g.a11;
                        const long long xy2 = x2 + static_cast<long long>(y) * g.a12;
                        const int src_xy = (x * ny + y) * nz;
                        for (int z = 0; z < nz; ++z)
                        {
                            const std::size_t src_u = static_cast<std::size_t>(src_xy + z);
                            const int tx = positive_mod(xy0 + static_cast<long long>(z) * g.a20, nx);
                            const int ty = positive_mod(xy1 + static_cast<long long>(z) * g.a21, ny);
                            const int tz = positive_mod(xy2 + static_cast<long long>(z) * g.a22, nz);
                            const std::size_t dst_u = static_cast<std::size_t>((tx * ny + ty) * nz + tz);
                            a0[dst_u] += inv_nops * d0[src_u];
                            const Vec3 moment(d1[src_u], d2[src_u], d3[src_u]);
                            const Vec3 rotated = sf * (moment * cart);
                            a1[dst_u] += inv_nops * rotated.x;
                            a2[dst_u] += inv_nops * rotated.y;
                            a3[dst_u] += inv_nops * rotated.z;
                        }
                    }
                }
            }
            else
            {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int x = 0; x < nx; ++x)
                {
                    const long long x0 = static_cast<long long>(x) * g.a00 + g.t0;
                    const long long x1 = static_cast<long long>(x) * g.a01 + g.t1;
                    const long long x2 = static_cast<long long>(x) * g.a02 + g.t2;
                    for (int y = 0; y < ny; ++y)
                    {
                        const long long xy0 = x0 + static_cast<long long>(y) * g.a10;
                        const long long xy1 = x1 + static_cast<long long>(y) * g.a11;
                        const long long xy2 = x2 + static_cast<long long>(y) * g.a12;
                        const int src_xy = (x * ny + y) * nz;
                        for (int z = 0; z < nz; ++z)
                        {
                            const std::size_t src_u = static_cast<std::size_t>(src_xy + z);
                            const int tx = positive_mod(xy0 + static_cast<long long>(z) * g.a20, nx);
                            const int ty = positive_mod(xy1 + static_cast<long long>(z) * g.a21, ny);
                            const int tz = positive_mod(xy2 + static_cast<long long>(z) * g.a22, nz);
                            const std::size_t dst_u = static_cast<std::size_t>((tx * ny + ty) * nz + tz);
                            for (int c = 0; c < nspin; ++c)
                            {
                                const std::size_t cu = static_cast<std::size_t>(c);
                                averaged[cu][dst_u] += inv_nops * density[cu][src_u];
                            }
                        }
                    }
                }
            }
        }
    }
    else
    {
        for (int op_idx = 0; op_idx < nops; ++op_idx)
        {
            const ModuleSymmetry::StaticMagneticMap& map = plan.maps[static_cast<std::size_t>(op_idx)];
            const double parity = map.operation.antiunitary ? -1.0 : 1.0;
            const double spin_factor = parity * map.cartesian.Det();
            for (int x = 0; x < nx; ++x)
            {
                const double fx = static_cast<double>(x) / static_cast<double>(nx);
                for (int y = 0; y < ny; ++y)
                {
                    const double fy = static_cast<double>(y) / static_cast<double>(ny);
                    for (int z = 0; z < nz; ++z)
                    {
                        const double fz = static_cast<double>(z) / static_cast<double>(nz);
                        const int src = (x * ny + y) * nz + z;
                        const std::size_t src_u = static_cast<std::size_t>(src);
                        const Vec3 point(fx, fy, fz);
                        const Vec3 mapped = point * map.operation.direct + map.operation.translation;
                        const int tx = (static_cast<int>(std::llround(mapped.x * static_cast<double>(nx))) % nx + nx) % nx;
                        const int ty = (static_cast<int>(std::llround(mapped.y * static_cast<double>(ny))) % ny + ny) % ny;
                        const int tz = (static_cast<int>(std::llround(mapped.z * static_cast<double>(nz))) % nz + nz) % nz;
                        const std::size_t dst_u = static_cast<std::size_t>((tx * ny + ty) * nz + tz);

                        if (nspin == 4)
                        {
                            averaged[0][dst_u] += inv_nops * density[0][src_u];
                            const Vec3 moment(density[1][src_u], density[2][src_u], density[3][src_u]);
                            const Vec3 rotated = spin_factor * (moment * map.cartesian);
                            averaged[1][dst_u] += inv_nops * rotated.x;
                            averaged[2][dst_u] += inv_nops * rotated.y;
                            averaged[3][dst_u] += inv_nops * rotated.z;
                        }
                        else
                        {
                            for (int c = 0; c < nspin; ++c)
                            {
                                const std::size_t cu = static_cast<std::size_t>(c);
                                averaged[cu][dst_u] += inv_nops * density[cu][src_u];
                            }
                        }
                    }
                }
            }
        }
    }
    for (int c = 0; c < nspin; ++c)
    {
        const std::size_t cu = static_cast<std::size_t>(c);
        density[cu].swap(averaged[cu]);
    }
}

void symmetrize_charge_subgroup(const StaticHgSymmetry& sym, int nspin, Charge& chr)
{
    if (!sym.active || sym.plan.maps.size() <= 1 || chr.rhopw == nullptr || chr.rho == nullptr)
    {
        return;
    }
    const std::array<int, 3> fft = {{chr.rhopw->nx, chr.rhopw->ny, chr.rhopw->nz}};
    const int size = fft[0] * fft[1] * fft[2];
    if (size <= 0 || nspin <= 0)
    {
        return;
    }
    auto apply_cached = [&](std::vector<std::vector<double>>& full_density)
    {
        if (nspin == 1 || nspin == 2)
        {
            if (sym.cached_fft != fft || sym.cached_orbit_members.empty())
            {
                if (build_fft_orbits(sym.plan, fft, sym.cached_orbit_offsets, sym.cached_orbit_members))
                {
                    sym.cached_fft = fft;
                }
                else
                {
                    sym.cached_orbit_offsets.clear();
                    sym.cached_orbit_members.clear();
                }
            }
            if (sym.cached_fft == fft && !sym.cached_orbit_members.empty())
            {
                symmetrize_scalar_with_orbits(sym.cached_orbit_offsets, sym.cached_orbit_members, nspin, full_density);
                return;
            }
        }
        symmetrize_realspace_density(sym.plan, fft, nspin, full_density);
    };
    std::vector<std::vector<double>> full_density(
        static_cast<std::size_t>(nspin), std::vector<double>(static_cast<std::size_t>(size), 0.0));
#ifdef __MPI
    if (chr.pgrid == nullptr)
    {
        return;
    }
    int ranks = 1;
    int rank = 0;
    Parallel_Reduce::communicator_info(chr.rhopw->pool_world, ranks, rank);
    for (int c = 0; c < nspin; ++c)
    {
        const std::size_t cu = static_cast<std::size_t>(c);
        chr.pgrid->reduce(full_density[cu].data(), chr.rho[c], true);
    }
    if (rank == 0)
    {
        apply_cached(full_density);
    }
    for (int c = 0; c < nspin; ++c)
    {
        const std::size_t cu = static_cast<std::size_t>(c);
        chr.pgrid->bcast(full_density[cu].data(), chr.rho[c], rank, false);
    }
#else
    for (int c = 0; c < nspin; ++c)
    {
        const std::size_t cu = static_cast<std::size_t>(c);
        std::copy_n(chr.rho[c], static_cast<std::size_t>(size), full_density[cu].begin());
    }
    apply_cached(full_density);
    for (int c = 0; c < nspin; ++c)
    {
        const std::size_t cu = static_cast<std::size_t>(c);
        std::copy_n(full_density[cu].begin(), static_cast<std::size_t>(size), chr.rho[c]);
    }
#endif
}

} // namespace hg_sym
