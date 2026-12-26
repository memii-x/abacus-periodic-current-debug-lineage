#include "source_lcao/module_rt/hg_symmetry.h"
#include "source_lcao/module_rt/hg_field_mesh.h"
#include "source_lcao/module_rt/link_gradient.h"

#include "source_base/complexmatrix.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_global.h"
#include "source_base/vector3.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_cell/module_symmetry/static_magnetic_plan.h"
#include "source_cell/module_symmetry/symm_rot_spin.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numeric>
#include <vector>

namespace ModuleSymmetry
{
class SymmetrySewingGeometryTestAccess
{
  public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms)
    {
        symmetry.set_atom_map(atoms);
    }
};
} // namespace ModuleSymmetry

namespace
{
using Z = std::complex<double>;
using Vec3 = ModuleBase::Vector3<double>;
using Mat3 = ModuleBase::Matrix3;

// Deterministic pseudo-random complex value for reproducible unit tests.
Z det_complex(int seed)
{
    const double s1 = std::sin(1.7320508 * static_cast<double>(seed) + 0.314159);
    const double s2 = std::cos(2.2360679 * static_cast<double>(seed) - 0.271828);
    return Z(0.6 * s1, 0.5 * s2);
}

std::vector<Z> materialize_dense_matrix(const hg_sym::BlockSewingOp& op)
{
    const int n = op.basis_size;
    std::vector<Z> dense(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
    if (op.is_identity)
    {
        for (int i = 0; i < n; ++i)
        {
            dense[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(i)] = Z(1.0, 0.0);
        }
        return dense;
    }
    for (std::size_t b = 0; b < op.blocks.size(); ++b)
    {
        const hg_sym::AtomSewingBlock& blk = op.blocks[b];
        const int dim = blk.nw_atom * blk.npol;
        for (int j = 0; j < dim; ++j)
        {
            for (int i = 0; i < dim; ++i)
            {
                const int row = blk.atom_offset_dst + i;
                const int col = blk.atom_offset_src + j;
                const std::size_t dst_idx = static_cast<std::size_t>(row)
                                            + static_cast<std::size_t>(n) * static_cast<std::size_t>(col);
                const std::size_t src_idx = static_cast<std::size_t>(i)
                                            + static_cast<std::size_t>(dim) * static_cast<std::size_t>(j);
                dense[dst_idx] = blk.data[src_idx];
            }
        }
    }
    return dense;
}

std::vector<Z> dense_mul(int m, int n, int k, const std::vector<Z>& a, const std::vector<Z>& b, bool conj_trans_a)
{
    std::vector<Z> out(static_cast<std::size_t>(m) * static_cast<std::size_t>(n), Z(0.0, 0.0));
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < m; ++row)
        {
            Z sum(0.0, 0.0);
            for (int r = 0; r < k; ++r)
            {
                const Z aval = conj_trans_a
                                   ? std::conj(a[static_cast<std::size_t>(r) + static_cast<std::size_t>(k) * static_cast<std::size_t>(row)])
                                   : a[static_cast<std::size_t>(row) + static_cast<std::size_t>(m) * static_cast<std::size_t>(r)];
                const Z bval = b[static_cast<std::size_t>(r) + static_cast<std::size_t>(k) * static_cast<std::size_t>(col)];
                sum += aval * bval;
            }
            out[static_cast<std::size_t>(row) + static_cast<std::size_t>(m) * static_cast<std::size_t>(col)] = sum;
        }
    }
    return out;
}

double max_abs_diff(const std::vector<Z>& a, const std::vector<Z>& b)
{
    EXPECT_EQ(a.size(), b.size());
    double err = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        err = std::max(err, std::abs(a[i] - b[i]));
    }
    return err;
}

// Build a synthetic UnitCell with 2 atoms of one species, shells s + p (+ optional d),
// and cubic lattice of side `alat`.
void init_synthetic_cell(UnitCell& cell,
                         bool include_d,
                         const Vec3& pos0,
                         const Vec3& pos1,
                         double alat)
{
    cell.ntype = 1;
    cell.nat = 2;
    cell.lat0 = alat;
    cell.latvec = Mat3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell.a1 = Vec3(1.0, 0.0, 0.0);
    cell.a2 = Vec3(0.0, 1.0, 0.0);
    cell.a3 = Vec3(0.0, 0.0, 1.0);
    cell.G = Mat3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell.GT = cell.G;
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    Atom& atom = cell.atoms[0];
    atom.type = 0;
    atom.na = 2;
    atom.label = "Sy";
    atom.stapos_wf = 0;
    atom.taud = {pos0, pos1};
    atom.tau = {pos0, pos1};
    atom.mbl = {ModuleBase::Vector3<int>(1, 1, 1), ModuleBase::Vector3<int>(1, 1, 1)};
    atom.m_loc_ = {Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0)};
    atom.mag = {0.0, 0.0};

    // Shells: s (l=0), p (l=1), optionally d (l=2)
    atom.iw2l.clear();
    atom.iw2m.clear();
    atom.iw2n.clear();
    atom.iw2l.push_back(0);
    atom.iw2m.push_back(0);
    atom.iw2n.push_back(0);
    for (int m = 0; m < 3; ++m)
    {
        atom.iw2l.push_back(1);
        atom.iw2m.push_back(m);
        atom.iw2n.push_back(0);
    }
    if (include_d)
    {
        for (int m = 0; m < 5; ++m)
        {
            atom.iw2l.push_back(2);
            atom.iw2m.push_back(m);
            atom.iw2n.push_back(0);
        }
    }
    atom.nw = static_cast<int>(atom.iw2l.size());
    atom.nwl = include_d ? 2 : 1;
    cell.lmax = atom.nwl;
    cell.st.ntype = 1;
    cell.st.nat = 2;
    delete[] cell.st.iat2it;
    delete[] cell.st.iat2ia;
    cell.st.iat2it = new int[2];
    cell.st.iat2ia = new int[2];
    cell.st.iat2it[0] = 0;
    cell.st.iat2it[1] = 0;
    cell.st.iat2ia[0] = 0;
    cell.st.iat2ia[1] = 1;
    cell.symm.epsilon = 1.0e-6;
    cell.symm.nat = 2;
    cell.symm.ntype = 1;
}

void setup_regular_kmesh(K_Vectors& kv, int nx, int ny, int nz, int nspin)
{
    const int spatial = nx * ny * nz;
    const int channels = (nspin == 2) ? 2 : 1;
    const int nk = spatial * channels;
    const double weight = (nspin == 1 ? 2.0 : 1.0) / static_cast<double>(spatial);
    kv.nmp[0] = nx;
    kv.nmp[1] = ny;
    kv.nmp[2] = nz;
    kv.set_nks(nk);
    kv.set_nkstot(nk);
    kv.kvec_d.resize(static_cast<std::size_t>(nk));
    kv.kvec_c.resize(static_cast<std::size_t>(nk));
    kv.wk.assign(static_cast<std::size_t>(nk), weight);
    kv.isk.resize(static_cast<std::size_t>(nk), 0);
    int idx = 0;
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int iy = 0; iy < ny; ++iy)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                const Vec3 kd(static_cast<double>(ix) / static_cast<double>(nx),
                              static_cast<double>(iy) / static_cast<double>(ny),
                              static_cast<double>(iz) / static_cast<double>(nz));
                kv.kvec_d[static_cast<std::size_t>(idx)] = kd;
                kv.kvec_c[static_cast<std::size_t>(idx)] = kd;
                kv.isk[static_cast<std::size_t>(idx)] = 0;
                if (channels == 2)
                {
                    kv.kvec_d[static_cast<std::size_t>(spatial + idx)] = kd;
                    kv.kvec_c[static_cast<std::size_t>(spatial + idx)] = kd;
                    kv.isk[static_cast<std::size_t>(spatial + idx)] = 1;
                }
                ++idx;
            }
        }
    }
}

struct SyntheticMesh
{
    std::vector<int> axes;
    std::vector<hg_fft::Direction> families;
    std::vector<std::vector<int>> flat_strings;
};

SyntheticMesh build_field_mesh_synthetic(const K_Vectors& kv, const Vec3& unit_dir, double alat)
{
    SyntheticMesh mesh;
    const int nx = kv.nmp[0];
    const int ny = kv.nmp[1];
    const int nz = kv.nmp[2];
    const int spatial = nx * ny * nz;
    if (unit_dir.norm() == 0.0)
    {
        hg_fft::Direction dir;
        dir.projected_length = 0.0;
        for (int k = 0; k < spatial; ++k)
        {
            dir.lines.push_back({k});
        }
        mesh.families.push_back(std::move(dir));
        return mesh;
    }
    const Vec3 lat[3] = {Vec3(1.0, 0.0, 0.0), Vec3(0.0, 1.0, 0.0), Vec3(0.0, 0.0, 1.0)};
    const int dims[3] = {nx, ny, nz};
    for (int a = 0; a < 3; ++a)
    {
        const double proj = lat[a] * unit_dir;
        if (std::abs(proj) <= 1.0e-13)
        {
            continue;
        }
        mesh.axes.push_back(a);
        const int u = (a + 1) % 3;
        const int v = (a + 2) % 3;
        hg_fft::Direction fam;
        fam.projected_length = proj * alat;
        fam.lines.assign(static_cast<std::size_t>(dims[u] * dims[v]),
                         std::vector<int>(static_cast<std::size_t>(dims[a]), -1));
        for (int iz = 0; iz < nz; ++iz)
        {
            for (int iy = 0; iy < ny; ++iy)
            {
                for (int ix = 0; ix < nx; ++ix)
                {
                    const int pos[3] = {ix, iy, iz};
                    const int k = ix + nx * (iy + ny * iz);
                    fam.lines[static_cast<std::size_t>(pos[u] + dims[u] * pos[v])][static_cast<std::size_t>(pos[a])] = k;
                }
            }
        }
        for (std::size_t s = 0; s < fam.lines.size(); ++s)
        {
            mesh.flat_strings.push_back(fam.lines[s]);
        }
        mesh.families.push_back(std::move(fam));
    }
    return mesh;
}

// Build a synthetic Hermitian matrix at each k-point that is strictly covariant under `sym.plan`
// by starting from a base seed and averaging over all group operations!
std::vector<std::vector<Z>> build_covariant_hermitian_family(
    const UnitCell& cell,
    const ModuleSymmetry::StaticMagneticPlan& plan,
    const std::vector<Vec3>& spatial_k,
    int npol,
    int n,
    int seed_offset,
    bool make_spd)
{
    const int nk = static_cast<int>(spatial_k.size());
    const int nops = static_cast<int>(plan.maps.size());
    const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);

    std::vector<Mat3> cartesians(static_cast<std::size_t>(nops));
    std::vector<ModuleSymmetry::SpinRotation::Su2> spins(static_cast<std::size_t>(nops));
    for (int op = 0; op < nops; ++op)
    {
        cartesians[static_cast<std::size_t>(op)] = plan.maps[static_cast<std::size_t>(op)].cartesian;
        const bool anti = plan.maps[static_cast<std::size_t>(op)].operation.antiunitary;
        if (npol == 2)
        {
            const ModuleSymmetry::SpinRotation::Su2 u = ModuleSymmetry::SpinRotation::so3_to_su2(
                cartesians[static_cast<std::size_t>(op)]);
            const ModuleSymmetry::SpinRotation::Su2 trs_j = {{Z(0.0, 0.0), Z(1.0, 0.0), Z(-1.0, 0.0), Z(0.0, 0.0)}};
            spins[static_cast<std::size_t>(op)] = anti ? ModuleSymmetry::SpinRotation::mat2_mul(u, trs_j) : u;
        }
        else
        {
            spins[static_cast<std::size_t>(op)] = {{Z(1.0, 0.0), Z(0.0, 0.0), Z(0.0, 0.0), Z(1.0, 0.0)}};
        }
    }
    ModuleSymmetry::Symmetry_rotation_k rot_helper;
    rot_helper.cal_rotmat_Slm(cartesians.data(), cell.lmax, nops);

    // Smooth gapped Bloch seed in k (so adjacent k-points on every string have well-conditioned
    // nonsingular Wilson links det(C_l^H B C_r) != 0, just like a physical band insulator).
    // Low-energy subspace: s orbitals (iw == 0 on each atom), shifted down by -4.0 relative to p orbitals.
    std::vector<std::vector<Z>> raw(static_cast<std::size_t>(nk), std::vector<Z>(nn, Z(0.0, 0.0)));
    const int nw_atom = cell.atoms[0].nw;
    const int dim_atom = nw_atom * npol;
    for (int k = 0; k < nk; ++k)
    {
        const Vec3& kd = spatial_k[static_cast<std::size_t>(k)];
        const double cx = std::cos(ModuleBase::TWO_PI * kd.x);
        const double cy = std::cos(ModuleBase::TWO_PI * kd.y);
        const double cz = std::cos(ModuleBase::TWO_PI * kd.z);
        const double sx = std::sin(ModuleBase::TWO_PI * kd.x);
        const double sy = std::sin(ModuleBase::TWO_PI * kd.y);
        const double sz = std::sin(ModuleBase::TWO_PI * kd.z);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i <= j; ++i)
            {
                const int local_i = i % dim_atom;
                const int orb_i = local_i / npol;
                const Z base = det_complex(seed_offset + 31 * i + 7 * j);
                const Z k_mod(1.0 + 0.12 * cx + 0.09 * cy + 0.07 * cz, 0.08 * sx - 0.06 * sy + 0.05 * sz);
                Z val = 0.08 * base * k_mod;
                if (i == j)
                {
                    // Separate s-shell (orb==0, energy ~ -4) and p_z (orb==1, energy ~ -1.5)
                    // from p_x/p_y (orb>=2, energy ~ +2.5) so any occupied count o=2 (s) or o=3/4 has a clean gap.
                    double diag = make_spd ? 3.5 : 2.5;
                    if (!make_spd)
                    {
                        if (orb_i == 0)
                        {
                            diag = -4.0 + 0.15 * (cx + cy + cz);
                        }
                        else if (orb_i == 1)
                        {
                            diag = -1.5 + 0.10 * cz;
                        }
                        else
                        {
                            diag = 2.5 + 0.10 * (cx + cy);
                        }
                    }
                    val = Z(diag + 0.05 * base.real(), 0.0);
                }
                raw[static_cast<std::size_t>(k)][static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(j)] = val;
                raw[static_cast<std::size_t>(k)][static_cast<std::size_t>(j) + static_cast<std::size_t>(n) * static_cast<std::size_t>(i)] = std::conj(val);
            }
        }
    }

    // Group-average: A_sym[target] = (1/|G|) sum_{g in G} M_g(target) * A_raw[g^{-1}(target)]^(eta_g) * M_g(target)^dagger.
    std::vector<std::vector<Z>> sym_mats(static_cast<std::size_t>(nk), std::vector<Z>(nn, Z(0.0, 0.0)));
    std::vector<Z> mapped(nn, Z(0.0, 0.0));
    const double inv_g = 1.0 / static_cast<double>(nops);
    for (int op = 0; op < nops; ++op)
    {
        const std::size_t op_u = static_cast<std::size_t>(op);
        const ModuleSymmetry::StaticMagneticMap& map = plan.maps[op_u];
        for (int k = 0; k < nk; ++k)
        {
            const int target = map.points[static_cast<std::size_t>(k)];
            const hg_sym::BlockSewingOp sewing = hg_sym::build_block_sewing_op(
                cell, npol, op, map, rot_helper.rotmat_Slm[op_u], spins[op_u],
                spatial_k[static_cast<std::size_t>(target)]);
            hg_sym::apply_matrix_similarity(sewing, n, raw[static_cast<std::size_t>(k)].data(), mapped.data());
            for (std::size_t idx = 0; idx < nn; ++idx)
            {
                sym_mats[static_cast<std::size_t>(target)][idx] += inv_g * mapped[idx];
            }
        }
    }
    return sym_mats;
}

// Build a synthetic set of Wilson link matrices B_e across all strings that is strictly covariant
// under the magnetic group `plan` by group-averaging a near-identity base seed across string orbits!
std::vector<hg_link::Edge> build_covariant_wilson_edges(
    const UnitCell& cell,
    const ModuleSymmetry::StaticMagneticPlan& plan,
    const std::vector<Vec3>& spatial_k,
    const SyntheticMesh& mesh,
    double field,
    int npol,
    int n,
    int seed_offset)
{
    const int nops = static_cast<int>(plan.maps.size());
    const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);

    std::vector<Mat3> cartesians(static_cast<std::size_t>(nops));
    std::vector<ModuleSymmetry::SpinRotation::Su2> spins(static_cast<std::size_t>(nops));
    for (int op = 0; op < nops; ++op)
    {
        cartesians[static_cast<std::size_t>(op)] = plan.maps[static_cast<std::size_t>(op)].cartesian;
        const bool anti = plan.maps[static_cast<std::size_t>(op)].operation.antiunitary;
        if (npol == 2)
        {
            const ModuleSymmetry::SpinRotation::Su2 u = ModuleSymmetry::SpinRotation::so3_to_su2(
                cartesians[static_cast<std::size_t>(op)]);
            const ModuleSymmetry::SpinRotation::Su2 trs_j = {{Z(0.0, 0.0), Z(1.0, 0.0), Z(-1.0, 0.0), Z(0.0, 0.0)}};
            spins[static_cast<std::size_t>(op)] = anti ? ModuleSymmetry::SpinRotation::mat2_mul(u, trs_j) : u;
        }
        else
        {
            spins[static_cast<std::size_t>(op)] = {{Z(1.0, 0.0), Z(0.0, 0.0), Z(0.0, 0.0), Z(1.0, 0.0)}};
        }
    }
    ModuleSymmetry::Symmetry_rotation_k rot_helper;
    rot_helper.cal_rotmat_Slm(cartesians.data(), cell.lmax, nops);

    // Collect all edges indexed by (l, r) pair.
    std::vector<hg_link::Edge> edges;
    std::map<std::pair<int, int>, int> edge_lookup;
    for (std::size_t f = 0; f < mesh.families.size(); ++f)
    {
        const hg_fft::Direction& fam = mesh.families[f];
        for (std::size_t s = 0; s < fam.lines.size(); ++s)
        {
            const std::vector<int>& line = fam.lines[s];
            const int m = static_cast<int>(line.size());
            const Vec3 dk = spatial_k[static_cast<std::size_t>(line[1])] - spatial_k[static_cast<std::size_t>(line[0])];
            const double w = field * fam.projected_length * static_cast<double>(m) / ModuleBase::TWO_PI;
            for (int i = 0; i < m; ++i)
            {
                const int l = line[static_cast<std::size_t>(i)];
                const int r = line[static_cast<std::size_t>((i + 1) % m)];
                hg_link::Edge e;
                e.l = l;
                e.r = r;
                e.dk = dk;
                e.weight = w;
                e.multiplicity = 1.0;
                e.b.assign(nn, Z(0.0, 0.0));
                for (int col = 0; col < n; ++col)
                {
                    for (int row = 0; row < n; ++row)
                    {
                        Z val = 0.04 * det_complex(seed_offset + 131 * static_cast<int>(edges.size()) + 17 * row + 5 * col);
                        if (row == col)
                        {
                            val += Z(1.0, 0.0);
                        }
                        e.b[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)] = val;
                    }
                }
                edge_lookup[std::make_pair(l, r)] = static_cast<int>(edges.size());
                edges.push_back(std::move(e));
            }
        }
    }

    // Group-average B(l, r) over all operations g in G:
    // If g maps (l, r) -> (l', r'):
    //   forward edge (l' -> r') gets M(l') * B_raw(l, r)^(eta) * M(r')^dagger;
    //   reverse edge (r' -> l') gets (M(l') * B_raw(l, r)^(eta) * M(r')^dagger)^dagger.
    const std::size_t nedges = edges.size();
    std::vector<std::vector<Z>> sym_b(nedges, std::vector<Z>(nn, Z(0.0, 0.0)));
    const double inv_g = 1.0 / static_cast<double>(nops);
    for (int op = 0; op < nops; ++op)
    {
        const std::size_t op_u = static_cast<std::size_t>(op);
        const ModuleSymmetry::StaticMagneticMap& map = plan.maps[op_u];
        for (std::size_t e_idx = 0; e_idx < nedges; ++e_idx)
        {
            const hg_link::Edge& e = edges[e_idx];
            const int lp = map.points[static_cast<std::size_t>(e.l)];
            const int rp = map.points[static_cast<std::size_t>(e.r)];
            const hg_sym::BlockSewingOp op_l = hg_sym::build_block_sewing_op(
                cell, npol, op, map, rot_helper.rotmat_Slm[op_u], spins[op_u],
                spatial_k[static_cast<std::size_t>(lp)]);
            const hg_sym::BlockSewingOp op_r = hg_sym::build_block_sewing_op(
                cell, npol, op, map, rot_helper.rotmat_Slm[op_u], spins[op_u],
                spatial_k[static_cast<std::size_t>(rp)]);
            const std::vector<Z> ml = materialize_dense_matrix(op_l);
            const std::vector<Z> mr = materialize_dense_matrix(op_r);
            std::vector<Z> b_src = e.b;
            if (map.operation.antiunitary)
            {
                for (std::size_t q = 0; q < nn; ++q)
                {
                    b_src[q] = std::conj(b_src[q]);
                }
            }
            // tmp = ml * b_src, mapped = tmp * mr^dagger
            const std::vector<Z> tmp = dense_mul(n, n, n, ml, b_src, false);
            std::vector<Z> mr_dag(nn, Z(0.0, 0.0));
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    mr_dag[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)]
                        = std::conj(mr[static_cast<std::size_t>(col) + static_cast<std::size_t>(n) * static_cast<std::size_t>(row)]);
                }
            }
            const std::vector<Z> mapped = dense_mul(n, n, n, tmp, mr_dag, false);
            const std::map<std::pair<int, int>, int>::const_iterator fwd = edge_lookup.find(std::make_pair(lp, rp));
            if (fwd != edge_lookup.end())
            {
                const std::size_t dst_e = static_cast<std::size_t>(fwd->second);
                for (std::size_t q = 0; q < nn; ++q)
                {
                    sym_b[dst_e][q] += inv_g * mapped[q];
                }
            }
            else
            {
                const std::map<std::pair<int, int>, int>::const_iterator rev = edge_lookup.find(std::make_pair(rp, lp));
                EXPECT_NE(rev, edge_lookup.end());
                const std::size_t dst_e = static_cast<std::size_t>(rev->second);
                for (int col = 0; col < n; ++col)
                {
                    for (int row = 0; row < n; ++row)
                    {
                        const std::size_t dst_q = static_cast<std::size_t>(row)
                                                  + static_cast<std::size_t>(n) * static_cast<std::size_t>(col);
                        const std::size_t src_q = static_cast<std::size_t>(col)
                                                  + static_cast<std::size_t>(n) * static_cast<std::size_t>(row);
                        sym_b[dst_e][dst_q] += inv_g * std::conj(mapped[src_q]);
                    }
                }
            }
        }
    }
    for (std::size_t e_idx = 0; e_idx < nedges; ++e_idx)
    {
        edges[e_idx].b.swap(sym_b[e_idx]);
    }
    return edges;
}

// Compute a nonlinear real-valued scalar functional F(C) and its exact Wirtinger gradient dF/dC^*:
//   F(C) = Re Tr(C^H A C) + 2 Re Tr(L^H C) + 0.5 * (Re Tr(C^H B C))^2
// where A and B are Hermitian, so:
//   dF/dC^* = A C + L + (Re Tr(C^H B C)) * (B C).
double eval_test_functional(int n,
                            int ncols,
                            const std::vector<Z>& c,
                            const std::vector<Z>& a_herm,
                            const std::vector<Z>& b_herm,
                            const std::vector<Z>& lin,
                            std::vector<Z>& grad_out)
{
    const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
    const std::vector<Z> ac = dense_mul(n, ncols, n, a_herm, c, false);
    const std::vector<Z> bc = dense_mul(n, ncols, n, b_herm, c, false);
    double tr_a = 0.0;
    double tr_b = 0.0;
    double tr_l = 0.0;
    for (std::size_t i = 0; i < no; ++i)
    {
        tr_a += std::real(std::conj(c[i]) * ac[i]);
        tr_b += std::real(std::conj(c[i]) * bc[i]);
        tr_l += std::real(std::conj(lin[i]) * c[i]);
    }
    grad_out.resize(no);
    for (std::size_t i = 0; i < no; ++i)
    {
        grad_out[i] = ac[i] + lin[i] + tr_b * bc[i];
    }
    return tr_a + 2.0 * tr_l + 0.5 * tr_b * tr_b;
}

// Build a little-group-covariant occupied subspace at representative k-point `rep_idx`
// (starting from an arbitrary Hermitian projector averaged over the little group, taking its top eigenvectors
// or, simpler for spinor/scalar synthetic tests, projecting a covariant seed via power iteration / QR).
// Even simpler: compute the eigenvectors of a group-covariant Hermitian Hamiltonian H[k_rep]!
// Wait: we can also construct a strictly covariant orthonormal basis directly via Gram-Schmidt on
// a covariant Hermitian matrix's column space (or exact Jacobi eigensolver for small n!).
void hermitian_jacobi_lowest(int n, int o, const std::vector<Z>& h_in, std::vector<Z>& c_out)
{
    // Simple Hermitian Jacobi eigensolver (only for small synthetic test matrices n <= 20).
    std::vector<Z> a = h_in;
    std::vector<Z> v(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
    for (int i = 0; i < n; ++i)
    {
        v[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(i)] = Z(1.0, 0.0);
    }
    const std::size_t nu = static_cast<std::size_t>(n);
    for (int sweep = 0; sweep < 40; ++sweep)
    {
        double max_off = 0.0;
        for (int q = 1; q < n; ++q)
        {
            for (int p = 0; p < q; ++p)
            {
                const Z apq = a[static_cast<std::size_t>(p) + nu * static_cast<std::size_t>(q)];
                const double mag = std::abs(apq);
                max_off = std::max(max_off, mag);
                if (mag < 1.0e-15)
                {
                    continue;
                }
                const Z phase = apq / mag; // |phase| = 1, apq = mag * phase
                const double app = a[static_cast<std::size_t>(p) + nu * static_cast<std::size_t>(p)].real();
                const double aqq = a[static_cast<std::size_t>(q) + nu * static_cast<std::size_t>(q)].real();
                const double tau = (aqq - app) / (2.0 * mag);
                const double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
                const double cs = 1.0 / std::sqrt(1.0 + t * t);
                const double sn = t * cs;
                const Z s_pos = sn * phase;
                const Z s_neg = sn * std::conj(phase);
                // Update rows/cols of A: A' = G^H A G where G_{pp}=c, G_{qq}=c, G_{pq}=s_pos, G_{qp}=-s_neg.
                for (int i = 0; i < n; ++i)
                {
                    if (i == p || i == q)
                    {
                        continue;
                    }
                    const Z aip = a[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(p)];
                    const Z aiq = a[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(q)];
                    const Z new_ip = cs * aip - s_neg * aiq;
                    const Z new_iq = s_pos * aip + cs * aiq;
                    a[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(p)] = new_ip;
                    a[static_cast<std::size_t>(p) + nu * static_cast<std::size_t>(i)] = std::conj(new_ip);
                    a[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(q)] = new_iq;
                    a[static_cast<std::size_t>(q) + nu * static_cast<std::size_t>(i)] = std::conj(new_iq);
                }
                a[static_cast<std::size_t>(p) + nu * static_cast<std::size_t>(p)] = Z(app - t * mag, 0.0);
                a[static_cast<std::size_t>(q) + nu * static_cast<std::size_t>(q)] = Z(aqq + t * mag, 0.0);
                a[static_cast<std::size_t>(p) + nu * static_cast<std::size_t>(q)] = Z(0.0, 0.0);
                a[static_cast<std::size_t>(q) + nu * static_cast<std::size_t>(p)] = Z(0.0, 0.0);
                for (int i = 0; i < n; ++i)
                {
                    const Z vip = v[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(p)];
                    const Z viq = v[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(q)];
                    v[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(p)] = cs * vip - s_neg * viq;
                    v[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(q)] = s_pos * vip + cs * viq;
                }
            }
        }
        if (max_off < 1.0e-14)
        {
            break;
        }
    }
    std::vector<int> order(static_cast<std::size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) {
        const double ei = a[static_cast<std::size_t>(i) + nu * static_cast<std::size_t>(i)].real();
        const double ej = a[static_cast<std::size_t>(j) + nu * static_cast<std::size_t>(j)].real();
        return ei < ej;
    });
    c_out.assign(nu * static_cast<std::size_t>(o), Z(0.0, 0.0));
    for (int col = 0; col < o; ++col)
    {
        const int src_col = order[static_cast<std::size_t>(col)];
        for (int row = 0; row < n; ++row)
        {
            c_out[static_cast<std::size_t>(row) + nu * static_cast<std::size_t>(col)]
                = v[static_cast<std::size_t>(row) + nu * static_cast<std::size_t>(src_col)];
        }
    }
}

} // namespace

TEST(HgSymmetry, BlockSewingDenseAndFiniteDiff_ScalarAndSpinor)
{
    for (int npol = 1; npol <= 2; ++npol)
    {
        UnitCell cell;
        const Vec3 pos0(0.125, 0.25, 0.0);
        const Vec3 pos1(0.625, 0.75, 0.5);
        init_synthetic_cell(cell, true, pos0, pos1, 5.0);
        const int n = 2 * cell.atoms[0].nw * npol;
        const int ncols = (npol == 2) ? 4 : 3;

        // Build an improper rotation (90 deg about z composed with z-reflection) swapping atoms 0 <-> 1
        // with non-zero return lattices!
        const Mat3 rot(0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0);
        ModuleSymmetry::StaticMagneticMap map;
        map.operation.id = 3;
        map.operation.direct = rot;
        map.operation.translation = Vec3(0.0, 0.0, 0.0);
        map.cartesian = rot;
        map.atoms = {1, 0};
        map.atom_returns = {ModuleBase::Vector3<int>(1, -1, 2), ModuleBase::Vector3<int>(-1, 2, 1)};

        ModuleSymmetry::Symmetry_rotation_k rot_helper;
        rot_helper.cal_rotmat_Slm(&rot, cell.lmax, 1);
        const Vec3 k_target(0.25, 0.5, 0.125);

        for (int anti_int = 0; anti_int <= 1; ++anti_int)
        {
            const bool anti = (anti_int == 1);
            map.operation.antiunitary = anti;
            ModuleSymmetry::SpinRotation::Su2 spin_mat = {{Z(1.0, 0.0), Z(0.0, 0.0), Z(0.0, 0.0), Z(1.0, 0.0)}};
            if (npol == 2)
            {
                const ModuleSymmetry::SpinRotation::Su2 u = ModuleSymmetry::SpinRotation::so3_to_su2(rot);
                const ModuleSymmetry::SpinRotation::Su2 trs_j = {{Z(0.0, 0.0), Z(1.0, 0.0), Z(-1.0, 0.0), Z(0.0, 0.0)}};
                spin_mat = anti ? ModuleSymmetry::SpinRotation::mat2_mul(u, trs_j) : u;
            }
            const hg_sym::BlockSewingOp op = hg_sym::build_block_sewing_op(
                cell, npol, 0, map, rot_helper.rotmat_Slm[0], spin_mat, k_target);
            const std::vector<Z> m_dense = materialize_dense_matrix(op);

            // Verify M is strictly unitary: M^dagger M = I.
            const std::vector<Z> mtm = dense_mul(n, n, n, m_dense, m_dense, true);
            for (int j = 0; j < n; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    const Z expected = (i == j) ? Z(1.0, 0.0) : Z(0.0, 0.0);
                    EXPECT_NEAR(std::abs(mtm[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(j)] - expected),
                                0.0, 1.0e-13);
                }
            }

            // Prepare deterministic C_src and G_dst.
            const std::size_t no = static_cast<std::size_t>(n) * static_cast<std::size_t>(ncols);
            std::vector<Z> c_src(no);
            std::vector<Z> g_dst(no);
            for (std::size_t i = 0; i < no; ++i)
            {
                c_src[i] = det_complex(100 + 3 * static_cast<int>(i) + 17 * npol + 5 * anti_int);
                g_dst[i] = det_complex(500 + 7 * static_cast<int>(i) + 11 * npol + 3 * anti_int);
            }

            // 1. Check apply_orbitals vs explicit dense M * C_src (or M * conj(C_src)).
            std::vector<Z> c_dst_sparse(no, Z(0.0, 0.0));
            hg_sym::apply_orbitals(op, n, ncols, c_src.data(), c_dst_sparse.data());
            std::vector<Z> c_in = c_src;
            if (anti)
            {
                for (std::size_t i = 0; i < no; ++i)
                {
                    c_in[i] = std::conj(c_in[i]);
                }
            }
            const std::vector<Z> c_dst_dense = dense_mul(n, ncols, n, m_dense, c_in, false);
            EXPECT_LT(max_abs_diff(c_dst_sparse, c_dst_dense), 1.0e-14);

            // 2. Check apply_adjoint_accumulate vs explicit dense M^dagger G_dst (unitary)
            //    or conj(M^dagger G_dst) = M^T conj(G_dst) (antiunitary).
            const double scale = 2.75;
            std::vector<Z> g_acc_sparse(no, Z(0.25, -0.5));
            std::vector<Z> g_acc_dense = g_acc_sparse;
            hg_sym::apply_adjoint_accumulate(op, n, ncols, scale, g_dst.data(), g_acc_sparse.data());
            std::vector<Z> adj_dense = dense_mul(n, ncols, n, m_dense, g_dst, true);
            for (std::size_t i = 0; i < no; ++i)
            {
                const Z term = anti ? std::conj(adj_dense[i]) : adj_dense[i];
                g_acc_dense[i] += scale * term;
            }
            EXPECT_LT(max_abs_diff(g_acc_sparse, g_acc_dense), 1.0e-13);

            // 3. Check apply_matrix_similarity vs explicit dense M A^(eta) M^dagger.
            const std::size_t nn = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
            std::vector<Z> a_src(nn);
            for (std::size_t i = 0; i < nn; ++i)
            {
                a_src[i] = det_complex(900 + static_cast<int>(i));
            }
            std::vector<Z> a_dst_sparse(nn, Z(0.0, 0.0));
            hg_sym::apply_matrix_similarity(op, n, a_src.data(), a_dst_sparse.data());
            std::vector<Z> a_in = a_src;
            if (anti)
            {
                for (std::size_t i = 0; i < nn; ++i)
                {
                    a_in[i] = std::conj(a_in[i]);
                }
            }
            std::vector<Z> m_dag(nn, Z(0.0, 0.0));
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    m_dag[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)]
                        = std::conj(m_dense[static_cast<std::size_t>(col) + static_cast<std::size_t>(n) * static_cast<std::size_t>(row)]);
                }
            }
            const std::vector<Z> a_dst_dense = dense_mul(n, n, n, dense_mul(n, n, n, m_dense, a_in, false), m_dag, false);
            EXPECT_LT(max_abs_diff(a_dst_sparse, a_dst_dense), 1.0e-13);

            // 4. Finite-difference verification of chain rule:
            //    delta F = 2 Re <G_rep, delta C_rep> for BOTH unitary and antiunitary!
            std::vector<Z> a_herm(nn, Z(0.0, 0.0));
            std::vector<Z> b_herm(nn, Z(0.0, 0.0));
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row <= col; ++row)
                {
                    const Z va = det_complex(1400 + 13 * row + 29 * col);
                    const Z vb = det_complex(2400 + 19 * row + 37 * col);
                    a_herm[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)]
                        = (row == col) ? Z(va.real(), 0.0) : va;
                    a_herm[static_cast<std::size_t>(col) + static_cast<std::size_t>(n) * static_cast<std::size_t>(row)]
                        = (row == col) ? Z(va.real(), 0.0) : std::conj(va);
                    b_herm[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)]
                        = (row == col) ? Z(vb.real(), 0.0) : vb;
                    b_herm[static_cast<std::size_t>(col) + static_cast<std::size_t>(n) * static_cast<std::size_t>(row)]
                        = (row == col) ? Z(vb.real(), 0.0) : std::conj(vb);
                }
            }
            std::vector<Z> lin(no);
            std::vector<Z> d_c(no);
            for (std::size_t i = 0; i < no; ++i)
            {
                lin[i] = det_complex(3400 + static_cast<int>(i));
                d_c[i] = det_complex(4400 + static_cast<int>(i));
            }
            std::vector<Z> g_f_dst;
            eval_test_functional(n, ncols, c_dst_sparse, a_herm, b_herm, lin, g_f_dst);
            std::vector<Z> g_rep(no, Z(0.0, 0.0));
            hg_sym::apply_adjoint_accumulate(op, n, ncols, 1.0, g_f_dst.data(), g_rep.data());

            double analytic_df = 0.0;
            for (std::size_t i = 0; i < no; ++i)
            {
                analytic_df += 2.0 * std::real(std::conj(g_rep[i]) * d_c[i]);
            }

            const double eps = 1.0e-6;
            std::vector<Z> c_plus(no);
            std::vector<Z> c_minus(no);
            for (std::size_t i = 0; i < no; ++i)
            {
                c_plus[i] = c_src[i] + eps * d_c[i];
                c_minus[i] = c_src[i] - eps * d_c[i];
            }
            std::vector<Z> cd_plus(no);
            std::vector<Z> cd_minus(no);
            hg_sym::apply_orbitals(op, n, ncols, c_plus.data(), cd_plus.data());
            hg_sym::apply_orbitals(op, n, ncols, c_minus.data(), cd_minus.data());
            std::vector<Z> dummy_grad;
            const double f_plus = eval_test_functional(n, ncols, cd_plus, a_herm, b_herm, lin, dummy_grad);
            const double f_minus = eval_test_functional(n, ncols, cd_minus, a_herm, b_herm, lin, dummy_grad);
            const double fd_df = (f_plus - f_minus) / (2.0 * eps);
            EXPECT_NEAR(analytic_df, fd_df, 1.0e-8 * std::max(1.0, std::abs(analytic_df)));
        }
    }
}

TEST(HgSymmetry, BlockSewingMatchesNativeSymmetryRotationK)
{
    for (int npol = 1; npol <= 2; ++npol)
    {
        UnitCell cell;
        const Vec3 pos0(0.0, 0.0, 0.0);
        const Vec3 pos1(0.5, 0.5, 0.5);
        init_synthetic_cell(cell, true, pos0, pos1, 5.4);
        const int n = 2 * cell.atoms[0].nw * npol;

        // 2-op group: identity (0) and 4-fold screw/glide (1) plus its inverse (2) and C2 (3).
        // C4z = (x, y, z) -> (-y, x, z) with translation (0.5, 0.5, 0.5) maps (0,0,0) -> (0.5,0.5,0.5)
        // and (0.5,0.5,0.5) -> (0,1,1) = (0,0,0) + (0,1,1)!
        const Mat3 ident(1, 0, 0, 0, 1, 0, 0, 0, 1);
        const Mat3 c4(0, 1, 0, -1, 0, 0, 0, 0, 1);
        const Mat3 c2(-1, 0, 0, 0, -1, 0, 0, 0, 1);
        const Mat3 c4inv(0, -1, 0, 1, 0, 0, 0, 0, 1);
        cell.symm.nrotk = 4;
        cell.symm.nrotk_anti = 0;
        cell.symm.gmatrix[0] = ident;
        cell.symm.gtrans[0] = Vec3(0.0, 0.0, 0.0);
        cell.symm.gmatrix[1] = c4;
        cell.symm.gtrans[1] = Vec3(0.5, 0.5, 0.5);
        cell.symm.gmatrix[2] = c2;
        cell.symm.gtrans[2] = Vec3(0.0, 0.0, 0.0);
        cell.symm.gmatrix[3] = c4inv;
        cell.symm.gtrans[3] = Vec3(0.5, 0.5, 0.5);
        std::vector<int> symm_na(1, 2);
        std::vector<int> symm_istart(1, 0);
        std::vector<double> symm_newpos(6, 0.0);
        std::vector<double> symm_rotpos(6, 0.0);
        cell.symm.na = symm_na.data();
        cell.symm.istart = symm_istart.data();
        cell.symm.newpos = symm_newpos.data();
        cell.symm.rotpos = symm_rotpos.data();
        ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(cell.symm, cell.atoms);
        cell.symm.na = nullptr;
        cell.symm.istart = nullptr;
        cell.symm.newpos = nullptr;
        cell.symm.rotpos = nullptr;

        Parallel_Orbitals layout;
        layout.set_serial(n, n);

        // Compare our BlockSewingOp for forward op 1 (C4z + (0.5,0.5,0.5)) against native
        // contruct_2d_rot_mat_ao(k_src, inv_op = 3) transformed via M_native^H (unitary) or J * M_native^T (antiunitary).
        const Vec3 k_src(0.25, 0.5, 0.125);
        const Vec3 k_dst_u = k_src * c4.Inverse().Transpose();
        const Vec3 k_dst_a = -1.0 * k_dst_u;

        ModuleSymmetry::Symmetry_rotation_k native_rot;
        const std::vector<Mat3> gmatc_all = {ident, c4, c2, c4inv};
        native_rot.cal_rotmat_Slm(gmatc_all.data(), cell.lmax, 4);
        // Prepare return lattice via visit_static_spinor_matrices (for npol == 2) or directly via Symmetry_rotation_k.
        if (npol == 2)
        {
            std::vector<Z> m_native_tile;
            const std::vector<Vec3> req_k = {k_src};
            const std::vector<int> req_op = {3}; // inverse of op 1
            ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(
                cell, layout, req_k, req_op,
                [&](int, const std::vector<Z>& tile) { m_native_tile = tile; });
            ASSERT_EQ(m_native_tile.size(), static_cast<std::size_t>(n) * static_cast<std::size_t>(n));

            // Unitary reference: M_ref = M_native^H
            std::vector<Z> m_ref_u(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
            std::vector<Z> m_ref_a(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const Z val = m_native_tile[static_cast<std::size_t>(col) + static_cast<std::size_t>(n) * static_cast<std::size_t>(row)];
                    m_ref_u[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)] = std::conj(val);
                    // Antiunitary reference: J * M_native^T (swaps spin rows (2*s, 2*s+1) with (+1, -1))
                    const int sp_row = (row % 2 == 0) ? (row + 1) : (row - 1);
                    const double sign = (row % 2 == 0) ? -1.0 : 1.0;
                    m_ref_a[static_cast<std::size_t>(sp_row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)] = sign * val;
                }
            }

            ModuleSymmetry::StaticMagneticMap map;
            map.operation.id = 1;
            map.operation.direct = c4;
            map.operation.translation = Vec3(0.5, 0.5, 0.5);
            map.cartesian = c4;
            map.atoms = {1, 0};
            // pos0 * c4 + t - pos1 = (0.5, 0.5, 0.5) - (0.5, 0.5, 0.5) = (0, 0, 0)
            // pos1 * c4 + t - pos0 = (-0.5, 0.5, 0.5) + (0.5, 0.5, 0.5) - (0,0,0) = (0, 1, 1)
            map.atom_returns = {ModuleBase::Vector3<int>(0, 0, 0), ModuleBase::Vector3<int>(0, 1, 1)};

            const ModuleSymmetry::SpinRotation::Su2 su2 = ModuleSymmetry::SpinRotation::so3_to_su2(c4);
            const ModuleSymmetry::SpinRotation::Su2 trs_j = {{Z(0.0, 0.0), Z(1.0, 0.0), Z(-1.0, 0.0), Z(0.0, 0.0)}};
            const ModuleSymmetry::SpinRotation::Su2 su2_anti = ModuleSymmetry::SpinRotation::mat2_mul(su2, trs_j);

            // Unitary comparison: M_block * M_ref_u^dagger = global_phase * I.
            map.operation.antiunitary = false;
            const hg_sym::BlockSewingOp op_u = hg_sym::build_block_sewing_op(
                cell, 2, 1, map, native_rot.rotmat_Slm[1], su2, k_dst_u);
            const std::vector<Z> m_blk_u = materialize_dense_matrix(op_u);
            const std::vector<Z> prod_u = dense_mul(n, n, n, m_ref_u, m_blk_u, true);
            const Z global_phase_u = prod_u[0];
            EXPECT_NEAR(std::abs(global_phase_u), 1.0, 1.0e-13);
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const Z expected = (row == col) ? global_phase_u : Z(0.0, 0.0);
                    EXPECT_NEAR(std::abs(prod_u[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)] - expected),
                                0.0, 1.0e-12);
                }
            }

            // Antiunitary comparison: M_block * M_ref_a^dagger = global_phase * I.
            map.operation.antiunitary = true;
            const hg_sym::BlockSewingOp op_a = hg_sym::build_block_sewing_op(
                cell, 2, 1, map, native_rot.rotmat_Slm[1], su2_anti, k_dst_a);
            const std::vector<Z> m_blk_a = materialize_dense_matrix(op_a);
            const std::vector<Z> prod_a = dense_mul(n, n, n, m_ref_a, m_blk_a, true);
            const Z global_phase_a = prod_a[0];
            EXPECT_NEAR(std::abs(global_phase_a), 1.0, 1.0e-13);
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const Z expected = (row == col) ? global_phase_a : Z(0.0, 0.0);
                    EXPECT_NEAR(std::abs(prod_a[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * static_cast<std::size_t>(col)] - expected),
                                0.0, 1.0e-12);
                }
            }
        }
    }
}

TEST(HgSymmetry, ReducedWilsonLinksMatchFullBZ_SingleAxisAndTRS)
{
    UnitCell cell;
    init_synthetic_cell(cell, false, Vec3(0.0, 0.0, 0.0), Vec3(0.5, 0.5, 0.5), 4.5);
    const int n = 2 * cell.atoms[0].nw; // 2 * 4 = 8
    const int o = 3;

    // 4-element spatial subgroup preserving E || z: {I, C4z, C2z, C4z^-1} (+ TRS -> 8 magnetic ops).
    cell.symm.nrotk = 4;
    cell.symm.nrotk_anti = 0;
    cell.symm.gmatrix[0] = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    cell.symm.gmatrix[1] = Mat3(0, 1, 0, -1, 0, 0, 0, 0, 1);
    cell.symm.gmatrix[2] = Mat3(-1, 0, 0, 0, -1, 0, 0, 0, 1);
    cell.symm.gmatrix[3] = Mat3(0, -1, 0, 1, 0, 0, 0, 0, 1);
    for (int op = 0; op < 4; ++op)
    {
        cell.symm.gtrans[op] = Vec3(0.0, 0.0, 0.0);
    }

    K_Vectors kv;
    setup_regular_kmesh(kv, 4, 4, 4, 1);
    const int spatial = 64;
    const Vec3 unit_e(0.0, 0.0, 1.0);
    const double field = 0.02;
    const SyntheticMesh mesh = build_field_mesh_synthetic(kv, unit_e, cell.lat0);

    hg_sym::BuildOptions opts;
    opts.nspin = 1;
    opts.symmetry_enabled = true;
    opts.fft = {{8, 8, 8}};
    opts.electric_field = Vec3(0.0, 0.0, field);
    opts.tolerance = 1.0e-8;

    // First build geometric plan (no fetch_k) to generate strictly symmetric H, S, C, and Wilson links.
    const std::vector<int> occ = {o};
    const hg_sym::StaticHgSymmetry geom_sym = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, hg_sym::FetchKMatrices(), hg_sym::ExtraOpValidator());
    ASSERT_TRUE(geom_sym.active);
    EXPECT_EQ(geom_sym.plan.maps.size(), 8u);
    EXPECT_LT(geom_sym.rep_k.size(), static_cast<std::size_t>(spatial));
    EXPECT_LT(geom_sym.rep_strings.size(), 16u);
    EXPECT_EQ(std::accumulate(geom_sym.k_multiplicity.begin(), geom_sym.k_multiplicity.end(), 0), spatial);
    EXPECT_EQ(std::accumulate(geom_sym.string_multiplicity.begin(), geom_sym.string_multiplicity.end(), 0), 16);

    // Build strictly covariant H(k), identity S(k), and occupied eigenstates C(k) (so every little group is exact!).
    const std::vector<std::vector<Z>> h_mats = build_covariant_hermitian_family(
        cell, geom_sym.plan, kv.kvec_d, 1, n, 17, false);
    std::vector<Z> s_ident(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
    for (int i = 0; i < n; ++i)
    {
        s_ident[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(i)] = Z(1.0, 0.0);
    }
    const int n_rep = static_cast<int>(geom_sym.rep_k.size());
    std::vector<std::vector<Z>> c_rep(static_cast<std::size_t>(n_rep));
    for (int r = 0; r < n_rep; ++r)
    {
        const int rk = geom_sym.rep_k[static_cast<std::size_t>(r)];
        hermitian_jacobi_lowest(n, o, h_mats[static_cast<std::size_t>(rk)], c_rep[static_cast<std::size_t>(r)]);
    }
    std::vector<std::vector<Z>> c_full;
    hg_sym::restore_full_orbitals(geom_sym, n, o, c_rep, c_full);

    // Re-run build_static_hg_symmetry WITH full discrete H/S/occupied covariance validation!
    auto fetch = [&](int, int k_sp, Z* h_out, Z* s_out, Z* c_out) {
        std::copy(h_mats[static_cast<std::size_t>(k_sp)].begin(), h_mats[static_cast<std::size_t>(k_sp)].end(), h_out);
        std::copy(s_ident.begin(), s_ident.end(), s_out);
        std::copy(c_full[static_cast<std::size_t>(k_sp)].begin(), c_full[static_cast<std::size_t>(k_sp)].end(), c_out);
    };
    const hg_sym::StaticHgSymmetry sym = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, fetch, hg_sym::ExtraOpValidator());
    ASSERT_TRUE(sym.active);
    EXPECT_EQ(sym.plan.maps.size(), 8u);
    EXPECT_EQ(sym.validated_unitary_ops, (std::vector<int>{0, 1, 2, 3}));

    // Build covariant Wilson link edges across all 16 strings (64 edges).
    const std::vector<hg_link::Edge> all_edges = build_covariant_wilson_edges(
        cell, sym.plan, kv.kvec_d, mesh, field, 1, n, 313);
    ASSERT_EQ(all_edges.size(), 64u);

    // Select ONLY edges belonging to sym.rep_strings!
    std::vector<int> edge_subset;
    std::vector<double> edge_mult;
    for (std::size_t i = 0; i < sym.rep_strings.size(); ++i)
    {
        const int str_id = sym.rep_strings[i];
        const double mult = static_cast<double>(sym.string_multiplicity[i]);
        for (int e_in_str = 0; e_in_str < 4; ++e_in_str)
        {
            edge_subset.push_back(4 * str_id + e_in_str);
            edge_mult.push_back(mult);
        }
    }
    EXPECT_LT(edge_subset.size(), all_edges.size());

    hg_link::ReducedFold fold;
    fold.num_rep = static_cast<int>(sym.rep_k.size());
    fold.k_to_rep_idx = sym.k_to_rep_idx;
    fold.k_multiplicity = sym.k_multiplicity;
    fold.rep_k = sym.rep_k;
    fold.adjoint_accumulate = [&sym](int k_dst, int nb_dim, int cols, double scale, const Z* g_dst, Z* g_acc) {
        hg_sym::apply_adjoint_accumulate(sym.k_sewing[static_cast<std::size_t>(k_dst)], nb_dim, cols, scale, g_dst, g_acc);
    };
    fold.project_little_group = [&sym](int rep_idx, int nb_dim, int cols, const Z* c_r, Z* g_r) {
        hg_sym::project_little_group_gradient(sym, rep_idx, nb_dim, cols, c_r, g_r);
    };

    const std::vector<std::vector<double>> wk_by_spin = {kv.wk};
    const std::vector<std::vector<hg_link::Mat>> c_by_spin = {c_full};

    double e_full = 0.0;
    std::vector<std::vector<double>> phases_full;
    std::vector<std::vector<hg_link::Mat>> grad_full;
    ASSERT_TRUE(hg_link::try_differentiate_edges_full(
        n, spatial, occ, all_edges, wk_by_spin, c_by_spin, nullptr, 0.0, e_full, phases_full, grad_full));

    double e_red = 0.0;
    std::vector<std::vector<double>> phases_red;
    std::vector<std::vector<hg_link::Mat>> grad_red;
    ASSERT_TRUE(hg_link::try_differentiate_edges_reduced(
        n, spatial, occ, all_edges, edge_subset, edge_mult, wk_by_spin, c_by_spin, fold,
        nullptr, 0.0, e_red, phases_red, grad_red));

    EXPECT_NEAR(e_red, e_full, 1.0e-13);
    for (int r = 0; r < fold.num_rep; ++r)
    {
        const int rk = sym.rep_k[static_cast<std::size_t>(r)];
        const double diff = max_abs_diff(grad_red[0][static_cast<std::size_t>(rk)],
                                         grad_full[0][static_cast<std::size_t>(rk)]);
        EXPECT_LT(diff, 1.0e-13) << "Mismatch at rep index " << r << " (k=" << rk << ")";
    }

    // Finite-difference check on E_link_reduced wrt arbitrary perturbation of representative orbitals
    // (without little-group projection, raw chain rule is exact for ANY arbitrary delta C_rep!).
    hg_link::ReducedFold fold_raw = fold;
    fold_raw.project_little_group = nullptr;
    double e_red_raw = 0.0;
    std::vector<std::vector<double>> phases_raw;
    std::vector<std::vector<hg_link::Mat>> grad_raw;
    ASSERT_TRUE(hg_link::try_differentiate_edges_reduced(
        n, spatial, occ, all_edges, edge_subset, edge_mult, wk_by_spin, c_by_spin, fold_raw,
        nullptr, 0.0, e_red_raw, phases_raw, grad_raw));

    std::vector<std::vector<Z>> dc_rep(static_cast<std::size_t>(n_rep),
                                       std::vector<Z>(static_cast<std::size_t>(n) * static_cast<std::size_t>(o)));
    double analytic_de = 0.0;
    for (int r = 0; r < n_rep; ++r)
    {
        const std::size_t ru = static_cast<std::size_t>(r);
        const int rk = sym.rep_k[ru];
        const double w_rep = static_cast<double>(sym.k_multiplicity[ru]) * kv.wk[static_cast<std::size_t>(rk)];
        for (std::size_t i = 0; i < dc_rep[ru].size(); ++i)
        {
            dc_rep[ru][i] = 0.1 * det_complex(7000 + 41 * r + static_cast<int>(i));
            analytic_de += 2.0 * w_rep * std::real(std::conj(grad_raw[0][static_cast<std::size_t>(rk)][i]) * dc_rep[ru][i]);
        }
    }
    const double eps = 1.0e-6;
    std::vector<std::vector<Z>> c_rep_p = c_rep;
    std::vector<std::vector<Z>> c_rep_m = c_rep;
    for (int r = 0; r < n_rep; ++r)
    {
        const std::size_t ru = static_cast<std::size_t>(r);
        for (std::size_t i = 0; i < dc_rep[ru].size(); ++i)
        {
            c_rep_p[ru][i] += eps * dc_rep[ru][i];
            c_rep_m[ru][i] -= eps * dc_rep[ru][i];
        }
    }
    std::vector<std::vector<Z>> c_full_p;
    std::vector<std::vector<Z>> c_full_m;
    hg_sym::restore_full_orbitals(sym, n, o, c_rep_p, c_full_p);
    hg_sym::restore_full_orbitals(sym, n, o, c_rep_m, c_full_m);
    double ep = 0.0;
    double em = 0.0;
    std::vector<std::vector<double>> pp;
    std::vector<std::vector<double>> pm;
    std::vector<std::vector<hg_link::Mat>> gp;
    std::vector<std::vector<hg_link::Mat>> gm;
    const std::vector<std::vector<hg_link::Mat>> cp_spin = {c_full_p};
    const std::vector<std::vector<hg_link::Mat>> cm_spin = {c_full_m};
    ASSERT_TRUE(hg_link::try_differentiate_edges_reduced(
        n, spatial, occ, all_edges, edge_subset, edge_mult, wk_by_spin, cp_spin, fold_raw,
        &phases_raw, e_red_raw, ep, pp, gp));
    ASSERT_TRUE(hg_link::try_differentiate_edges_reduced(
        n, spatial, occ, all_edges, edge_subset, edge_mult, wk_by_spin, cm_spin, fold_raw,
        &phases_raw, e_red_raw, em, pm, gm));
    const double fd_de = (ep - em) / (2.0 * eps);
    EXPECT_NEAR(analytic_de, fd_de, 1.0e-8 * std::max(1.0, std::abs(analytic_de)));
}

TEST(HgSymmetry, ReducedWilsonLinksMatchFullBZ_MultiAxisDiagonalSpinorLittleGroup)
{
    // Diagonal electric field E || (1, 1, 0) on a 4x4x1 k-mesh with nspin = 4 (npol = 2, Kramers pairs o = 2).
    // Mirror M_{x<->y} swaps x-strings and y-strings sharing Gamma, and TRS is in the little group of Gamma!
    UnitCell cell;
    init_synthetic_cell(cell, false, Vec3(0.0, 0.0, 0.0), Vec3(0.5, 0.5, 0.0), 4.0);
    const int n = 2 * cell.atoms[0].nw * 2; // 2 * 4 * 2 = 16
    const int o = 2; // Kramers pair!

    cell.symm.nrotk = 2;
    cell.symm.nrotk_anti = 0;
    cell.symm.magnetic_nspin4 = false;
    cell.symm.gmatrix[0] = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    cell.symm.gmatrix[1] = Mat3(0, 1, 0, 1, 0, 0, 0, 0, 1); // mirror x <-> y
    cell.symm.gtrans[0] = Vec3(0.0, 0.0, 0.0);
    cell.symm.gtrans[1] = Vec3(0.0, 0.0, 0.0);

    K_Vectors kv;
    setup_regular_kmesh(kv, 4, 4, 1, 4);
    const int spatial = 16;
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    const Vec3 unit_e(inv_sqrt2, inv_sqrt2, 0.0);
    const double field = 0.015;
    const SyntheticMesh mesh = build_field_mesh_synthetic(kv, unit_e, cell.lat0);
    ASSERT_EQ(mesh.families.size(), 2u); // both x-strings (4) and y-strings (4) -> 8 total strings

    hg_sym::BuildOptions opts;
    opts.nspin = 4;
    opts.symmetry_enabled = true;
    opts.fft = {{8, 8, 4}};
    opts.electric_field = unit_e * field;
    opts.tolerance = 1.0e-8;

    const std::vector<int> occ = {o};
    const hg_sym::StaticHgSymmetry sym = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, hg_sym::FetchKMatrices(), hg_sym::ExtraOpValidator());
    ASSERT_TRUE(sym.active);
    EXPECT_EQ(sym.plan.maps.size(), 4u); // {I, M_xy, T, T*M_xy}
    // At Gamma (k=0, rep_idx=0), the entire 4-element group is the little group!
    EXPECT_EQ(sym.rep_little_group[0].size(), 4u);
    // x-strings and y-strings merge into fewer representative strings!
    EXPECT_LT(sym.rep_strings.size(), 8u);
    EXPECT_EQ(std::accumulate(sym.string_multiplicity.begin(), sym.string_multiplicity.end(), 0), 8);

    const std::vector<std::vector<Z>> h_mats = build_covariant_hermitian_family(
        cell, sym.plan, kv.kvec_d, 2, n, 91, false);
    const int n_rep = static_cast<int>(sym.rep_k.size());
    std::vector<std::vector<Z>> c_rep(static_cast<std::size_t>(n_rep));
    for (int r = 0; r < n_rep; ++r)
    {
        const int rk = sym.rep_k[static_cast<std::size_t>(r)];
        hermitian_jacobi_lowest(n, o, h_mats[static_cast<std::size_t>(rk)], c_rep[static_cast<std::size_t>(r)]);
    }
    std::vector<std::vector<Z>> c_full;
    hg_sym::restore_full_orbitals(sym, n, o, c_rep, c_full);

    const std::vector<hg_link::Edge> all_edges = build_covariant_wilson_edges(
        cell, sym.plan, kv.kvec_d, mesh, field, 2, n, 521);
    ASSERT_EQ(all_edges.size(), 32u);

    std::vector<int> edge_subset;
    std::vector<double> edge_mult;
    for (std::size_t i = 0; i < sym.rep_strings.size(); ++i)
    {
        const int str_id = sym.rep_strings[i];
        const double mult = static_cast<double>(sym.string_multiplicity[i]);
        for (int e_in_str = 0; e_in_str < 4; ++e_in_str)
        {
            edge_subset.push_back(4 * str_id + e_in_str);
            edge_mult.push_back(mult);
        }
    }

    hg_link::ReducedFold fold;
    fold.num_rep = n_rep;
    fold.k_to_rep_idx = sym.k_to_rep_idx;
    fold.k_multiplicity = sym.k_multiplicity;
    fold.rep_k = sym.rep_k;
    fold.adjoint_accumulate = [&sym](int k_dst, int nb_dim, int cols, double scale, const Z* g_dst, Z* g_acc) {
        hg_sym::apply_adjoint_accumulate(sym.k_sewing[static_cast<std::size_t>(k_dst)], nb_dim, cols, scale, g_dst, g_acc);
    };
    fold.project_little_group = [&sym](int rep_idx, int nb_dim, int cols, const Z* c_r, Z* g_r) {
        hg_sym::project_little_group_gradient(sym, rep_idx, nb_dim, cols, c_r, g_r);
    };

    const std::vector<std::vector<double>> wk_by_spin = {kv.wk};
    const std::vector<std::vector<hg_link::Mat>> c_by_spin = {c_full};

    double e_full = 0.0;
    std::vector<std::vector<double>> phases_full;
    std::vector<std::vector<hg_link::Mat>> grad_full;
    ASSERT_TRUE(hg_link::try_differentiate_edges_full(
        n, spatial, occ, all_edges, wk_by_spin, c_by_spin, nullptr, 0.0, e_full, phases_full, grad_full));

    double e_red = 0.0;
    std::vector<std::vector<double>> phases_red;
    std::vector<std::vector<hg_link::Mat>> grad_red;
    ASSERT_TRUE(hg_link::try_differentiate_edges_reduced(
        n, spatial, occ, all_edges, edge_subset, edge_mult, wk_by_spin, c_by_spin, fold,
        nullptr, 0.0, e_red, phases_red, grad_red));

    EXPECT_NEAR(e_red, e_full, 1.0e-13);
    for (int r = 0; r < n_rep; ++r)
    {
        const int rk = sym.rep_k[static_cast<std::size_t>(r)];
        const double diff = max_abs_diff(grad_red[0][static_cast<std::size_t>(rk)],
                                         grad_full[0][static_cast<std::size_t>(rk)]);
        EXPECT_LT(diff, 1.0e-13) << "Mismatch at spinor rep index " << r << " (k=" << rk << ")";
    }
}

TEST(HgSymmetry, GracefulFallbackAndPartialSubgroupOnBrokenHamiltonian)
{
    UnitCell cell;
    init_synthetic_cell(cell, false, Vec3(0.0, 0.0, 0.0), Vec3(0.5, 0.5, 0.5), 4.0);
    const int n = 2 * cell.atoms[0].nw;
    const int o = 2;

    // 4 unitary ops: {I, C4z, C2z, C4z^-1} (+ TRS -> 8 ops).
    cell.symm.nrotk = 4;
    cell.symm.nrotk_anti = 0;
    cell.symm.gmatrix[0] = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    cell.symm.gmatrix[1] = Mat3(0, 1, 0, -1, 0, 0, 0, 0, 1);
    cell.symm.gmatrix[2] = Mat3(-1, 0, 0, 0, -1, 0, 0, 0, 1);
    cell.symm.gmatrix[3] = Mat3(0, -1, 0, 1, 0, 0, 0, 0, 1);
    for (int op = 0; op < 4; ++op)
    {
        cell.symm.gtrans[op] = Vec3(0.0, 0.0, 0.0);
    }

    K_Vectors kv;
    setup_regular_kmesh(kv, 2, 2, 2, 1);
    const int spatial = 8;
    const SyntheticMesh mesh = build_field_mesh_synthetic(kv, Vec3(0.0, 0.0, 0.0), cell.lat0);

    hg_sym::BuildOptions opts;
    opts.nspin = 1;
    opts.symmetry_enabled = true;
    opts.fft = {{4, 4, 4}};
    opts.electric_field = Vec3(0.0, 0.0, 0.0);
    opts.tolerance = 1.0e-7;

    const std::vector<int> occ = {o};
    const hg_sym::StaticHgSymmetry geom_sym = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, hg_sym::FetchKMatrices(), hg_sym::ExtraOpValidator());
    ASSERT_TRUE(geom_sym.active);
    ASSERT_EQ(geom_sym.plan.maps.size(), 8u);

    std::vector<Z> s_ident(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), Z(0.0, 0.0));
    for (int i = 0; i < n; ++i)
    {
        s_ident[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(i)] = Z(1.0, 0.0);
    }

    // Case A: Hamiltonian is covariant ONLY under {I, C2z, TRS, TRS*C2z} (C4z broken by p_x vs p_y splitting!).
    // On a 2x2x2 mesh, k = -k (mod Z^3), and p_x (iw=2) != p_y (iw=3) breaks C4z while preserving C2z and TRS.
    std::vector<std::vector<Z>> h_partial = build_covariant_hermitian_family(
        cell, geom_sym.plan, kv.kvec_d, 1, n, 42, false);
    for (int k = 0; k < spatial; ++k)
    {
        // Shift p_x diagonal on both atoms by +0.3 (invariant under C2z and TRS, breaks C4z).
        h_partial[static_cast<std::size_t>(k)][static_cast<std::size_t>(2) + static_cast<std::size_t>(n) * 2] += Z(0.3, 0.0);
        h_partial[static_cast<std::size_t>(k)][static_cast<std::size_t>(6) + static_cast<std::size_t>(n) * 6] += Z(0.3, 0.0);
    }
    std::vector<std::vector<Z>> c_partial(static_cast<std::size_t>(spatial));
    for (int k = 0; k < spatial; ++k)
    {
        hermitian_jacobi_lowest(n, o, h_partial[static_cast<std::size_t>(k)], c_partial[static_cast<std::size_t>(k)]);
    }
    auto fetch_partial = [&](int, int k_sp, Z* h_out, Z* s_out, Z* c_out) {
        std::copy(h_partial[static_cast<std::size_t>(k_sp)].begin(), h_partial[static_cast<std::size_t>(k_sp)].end(), h_out);
        std::copy(s_ident.begin(), s_ident.end(), s_out);
        std::copy(c_partial[static_cast<std::size_t>(k_sp)].begin(), c_partial[static_cast<std::size_t>(k_sp)].end(), c_out);
    };
    const hg_sym::StaticHgSymmetry sym_partial = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, fetch_partial, hg_sym::ExtraOpValidator());
    ASSERT_TRUE(sym_partial.active);
    EXPECT_EQ(sym_partial.plan.maps.size(), 4u);
    EXPECT_EQ(sym_partial.validated_unitary_ops, (std::vector<int>{0, 2}));

    // Case B: Hamiltonian breaks ALL nontrivial symmetries (imaginary off-diagonal breaks TRS,
    // p_x/p_z coupling breaks C2z and C4z) -> graceful fallback to active == false!
    std::vector<std::vector<Z>> h_broken = h_partial;
    for (int k = 0; k < spatial; ++k)
    {
        h_broken[static_cast<std::size_t>(k)][static_cast<std::size_t>(1) + static_cast<std::size_t>(n) * 2] += Z(0.2, 0.35);
        h_broken[static_cast<std::size_t>(k)][static_cast<std::size_t>(2) + static_cast<std::size_t>(n) * 1] += Z(0.2, -0.35);
    }
    std::vector<std::vector<Z>> c_broken(static_cast<std::size_t>(spatial));
    for (int k = 0; k < spatial; ++k)
    {
        hermitian_jacobi_lowest(n, o, h_broken[static_cast<std::size_t>(k)], c_broken[static_cast<std::size_t>(k)]);
    }
    auto fetch_broken = [&](int, int k_sp, Z* h_out, Z* s_out, Z* c_out) {
        std::copy(h_broken[static_cast<std::size_t>(k_sp)].begin(), h_broken[static_cast<std::size_t>(k_sp)].end(), h_out);
        std::copy(s_ident.begin(), s_ident.end(), s_out);
        std::copy(c_broken[static_cast<std::size_t>(k_sp)].begin(), c_broken[static_cast<std::size_t>(k_sp)].end(), c_out);
    };
    const hg_sym::StaticHgSymmetry sym_broken = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, fetch_broken, hg_sym::ExtraOpValidator());
    EXPECT_FALSE(sym_broken.active);
    EXPECT_FALSE(sym_broken.fallback_reason.empty());
    EXPECT_EQ(sym_broken.rep_k.size(), static_cast<std::size_t>(spatial));
    for (int k = 0; k < spatial; ++k)
    {
        EXPECT_EQ(sym_broken.rep_k[static_cast<std::size_t>(k)], k);
        EXPECT_TRUE(sym_broken.k_sewing[static_cast<std::size_t>(k)].is_identity);
    }

    // Case C: symmetry_enabled == false -> immediate fallback.
    opts.symmetry_enabled = false;
    const hg_sym::StaticHgSymmetry sym_off = hg_sym::build_static_hg_symmetry(
        cell, kv, mesh.flat_strings, occ, n, opts, fetch_partial, hg_sym::ExtraOpValidator());
    EXPECT_FALSE(sym_off.active);
    EXPECT_EQ(sym_off.fallback_reason, "symmetry disabled");

    // Case D: non-uniform custom k-point weights breaking C4z stars -> drops C4z ops!
    opts.symmetry_enabled = true;
    K_Vectors kv_nonuniform;
    setup_regular_kmesh(kv_nonuniform, 2, 2, 2, 1);
    ASSERT_GT(kv_nonuniform.wk.size(), 2u);
    kv_nonuniform.wk[1] *= 1.5;
    kv_nonuniform.wk[2] *= 0.5;
    const hg_sym::StaticHgSymmetry sym_nonuniform = hg_sym::build_static_hg_symmetry(
        cell, kv_nonuniform, mesh.flat_strings, occ, n, opts, hg_sym::FetchKMatrices(), hg_sym::ExtraOpValidator());
    ASSERT_TRUE(sym_nonuniform.active);
    EXPECT_EQ(sym_nonuniform.plan.maps.size(), 4u);
    EXPECT_LT(sym_nonuniform.plan.maps.size(), geom_sym.plan.maps.size());
    for (int k = 0; k < spatial; ++k)
    {
        const int rk = sym_nonuniform.rep_k[static_cast<std::size_t>(sym_nonuniform.k_to_rep_idx[static_cast<std::size_t>(k)])];
        EXPECT_NEAR(kv_nonuniform.wk[static_cast<std::size_t>(k)],
                    kv_nonuniform.wk[static_cast<std::size_t>(rk)],
                    1.0e-12);
    }
}

TEST(HgSymmetry, SymmetrizeRealspaceDensity_Nspin4MagneticShubnikov)
{
    // AFM 2-atom cell: atom 0 at (0,0,0) with m=(0,0,+2), atom 1 at (0.5,0,0) with m=(0,0,-2).
    // Group: {I, inversion (-I), TRS * t(0.5,0,0), TRS * (-I) * t(0.5,0,0)}.
    // Inversion has det=-1 (axial moment invariant!); TRS*t swaps atoms and flips moment!
    ModuleSymmetry::StaticMagneticGeometry geom;
    geom.lattice = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    geom.positions = {Vec3(0.0, 0.0, 0.0), Vec3(0.5, 0.0, 0.0)};
    geom.moments = {Vec3(0.0, 0.0, 2.0), Vec3(0.0, 0.0, -2.0)};
    geom.species = {0, 0};
    geom.mobility = {{{1, 1, 1}}, {{1, 1, 1}}};
    geom.fft = {{4, 4, 4}};

    ModuleSymmetry::StaticMagneticOperation op_i;
    op_i.id = 0;
    op_i.antiunitary = false;
    op_i.direct = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);

    ModuleSymmetry::StaticMagneticOperation op_inv;
    op_inv.id = 1;
    op_inv.antiunitary = false;
    op_inv.direct = Mat3(-1, 0, 0, 0, -1, 0, 0, 0, -1);

    ModuleSymmetry::StaticMagneticOperation op_trs_t;
    op_trs_t.id = 2;
    op_trs_t.antiunitary = true;
    op_trs_t.direct = Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    op_trs_t.translation = Vec3(0.5, 0.0, 0.0);

    ModuleSymmetry::StaticMagneticOperation op_trs_inv_t;
    op_trs_inv_t.id = 3;
    op_trs_inv_t.antiunitary = true;
    op_trs_inv_t.direct = Mat3(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    op_trs_inv_t.translation = Vec3(0.5, 0.0, 0.0);

    const std::vector<Vec3> pts = {Vec3(0.0, 0.0, 0.0)};
    const std::vector<std::vector<int>> no_strings;
    const ModuleSymmetry::StaticMagneticPlan plan = ModuleSymmetry::make_static_magnetic_plan(
        geom, {op_i, op_inv, op_trs_t, op_trs_inv_t}, Vec3(0.0, 0.0, 0.0), pts, no_strings, 1.0e-7);
    ASSERT_EQ(plan.maps.size(), 4u);

    const int size = 4 * 4 * 4;
    std::vector<std::vector<double>> rho(4, std::vector<double>(static_cast<std::size_t>(size), 0.0));
    double total_charge_before = 0.0;
    for (int idx = 0; idx < size; ++idx)
    {
        const Z z1 = det_complex(10 + idx);
        const Z z2 = det_complex(200 + idx);
        rho[0][static_cast<std::size_t>(idx)] = 1.5 + z1.real();
        rho[1][static_cast<std::size_t>(idx)] = z1.imag();
        rho[2][static_cast<std::size_t>(idx)] = z2.real();
        rho[3][static_cast<std::size_t>(idx)] = z2.imag();
        total_charge_before += rho[0][static_cast<std::size_t>(idx)];
    }

    hg_sym::symmetrize_realspace_density(plan, geom.fft, 4, rho);

    double total_charge_after = 0.0;
    for (int idx = 0; idx < size; ++idx)
    {
        total_charge_after += rho[0][static_cast<std::size_t>(idx)];
    }
    EXPECT_NEAR(total_charge_after, total_charge_before, 1.0e-13);

    const std::array<std::vector<double>, 4> arr = {{rho[0], rho[1], rho[2], rho[3]}};
    const double sym_err = ModuleSymmetry::static_magnetic_density_error(plan, geom.fft, arr);
    EXPECT_LT(sym_err, 1.0e-14);

    // Check AFM parity explicitly: at (x=0,y=0,z=0) vs (x=2,y=0,z=0) (shifted by 0.5 in x),
    // charge must be equal while all 3 spin components must be opposite!
    const int idx0 = 0;
    const int idx_half = (2 * 4 + 0) * 4 + 0;
    EXPECT_NEAR(rho[0][idx0], rho[0][idx_half], 1.0e-14);
    EXPECT_NEAR(rho[1][idx0], -rho[1][idx_half], 1.0e-14);
    EXPECT_NEAR(rho[2][idx0], -rho[2][idx_half], 1.0e-14);
    EXPECT_NEAR(rho[3][idx0], -rho[3][idx_half], 1.0e-14);
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int size = 0;
    int threads = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
