#ifndef HG_LINK_GRADIENT_H
#define HG_LINK_GRADIENT_H
#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_io/module_unk/unk_overlap_lcao.h"
#include "source_lcao/module_rt/hg_field_mesh.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <mkl_cblas.h>
#include <mkl_lapacke.h>
#include <vector>

namespace hg_link
{
using Z = std::complex<double>;
using Mat = std::vector<Z>;
using Vec = ModuleBase::Vector3<double>;
inline void ensure(bool ok)
{
    if (!ok)
    {
        ModuleBase::WARNING_QUIT(
            "HG variational links", "Expected a regular k mesh and nonsingular occupied links.");
    }
}
inline void sum(Mat &m)
{
    ensure(m.size() <= static_cast<size_t>(std::numeric_limits<int>::max()));
    Parallel_Reduce::reduce_all(m.data(), static_cast<int>(m.size()));
}
inline Mat mul(int m, int n, int k, const Mat &x, const Mat &y, bool left = false, bool right = false)
{
    Mat out(static_cast<size_t>(m) * n);
    const Z one(1., 0.);
    const Z zero(0., 0.);
    cblas_zgemm(CblasColMajor, left ? CblasConjTrans : CblasNoTrans, right ? CblasConjTrans : CblasNoTrans, m, n, k,
        &one, x.data(), left ? k : m, y.data(), right ? n : k, &zero, out.data(), m);
    return out;
}
struct Edge
{
    int l;
    int r; // spatial k-point indices in [0, spatial_points)
    Vec dk;
    double weight;
    Mat b;
};
class Links
{
    int n;
    int nk;
    int channels;
    int spatial_points;
    int npol;
    int capacity;
    std::vector<int> occ;
    const UnitCell &cell;
    const K_Vectors &kv;
    unkOverlap_lcao ao;
    std::vector<Edge> edges;
    std::vector<std::vector<Mat>> c;
    std::vector<std::vector<Mat>> gradient;

  public:
    Links(const std::vector<int> &occupied,
        const UnitCell &u,
        const Grid_Driver &gd,
        const LCAO_Orbitals &orb,
        const K_Vectors &klist,
        const Parallel_Orbitals &layout,
        const hg_fft::FieldMesh &mesh,
        double field)
        : n(layout.get_global_row_size()),
          nk(klist.get_nks()),
          channels(static_cast<int>(occupied.size())),
          spatial_points(0),
          npol(u.get_npol()),
          capacity(0),
          occ(occupied),
          cell(u),
          kv(klist)
    {
        ensure(npol == 1 || npol == 2);
        ensure(channels == 1 || channels == 2);
        ensure(!(channels == 2 && npol != 1));
        ensure(n > 0 && n % npol == 0);
        ensure(nk > 0 && nk % channels == 0);
        spatial_points = nk / channels;
        capacity = (channels == 1 && npol == 1) ? 2 : 1;
        ensure(static_cast<size_t>(n) * n <= static_cast<size_t>(std::numeric_limits<int>::max()));
        bool any_occupied = false;
        for (int spin = 0; spin < channels; ++spin)
        {
            ensure(occ[spin] >= 0 && occ[spin] < n);
            if (occ[spin] > 0)
            {
                any_occupied = true;
            }
        }
        ensure(any_occupied);
        for (int k = 0; k < nk; ++k)
        {
            ensure(std::abs(kv.wk[k] * spatial_points - double(capacity)) < 1.e-8);
        }
        if (channels == 2)
        {
            for (int k = 0; k < spatial_points; ++k)
            {
                ensure(kv.isk[k] == 0 && kv.isk[k + spatial_points] == 1);
                ensure((kv.kvec_d[k] - kv.kvec_d[k + spatial_points]).norm() < 1.e-12);
                ensure(std::abs(kv.wk[k] - kv.wk[k + spatial_points]) < 1.e-12);
            }
        }
        ao.init(cell, nk, orb, 1);
        ao.cal_R_number(cell, gd);
        ao.cal_orb_overlap(cell);
        // The native Berry readout indexes Gamma meshes with x as the fastest axis.
        for (int k = 0; k < spatial_points; ++k)
        {
            int stride = 1;
            for (int a = 0; a < 3; ++a)
            {
                const double delta = kv.kvec_d[k][a] - double((k / stride) % kv.nmp[a]) / kv.nmp[a];
                ensure(std::abs(std::remainder(delta, 1.)) < 1.e-8);
                stride *= kv.nmp[a];
            }
        }
        std::vector<Z> local(static_cast<size_t>(layout.nloc));
        for (const auto &axis : mesh.families)
        {
            for (const auto &line : axis.lines)
            {
                const int m = static_cast<int>(line.size());
                ensure(m >= 3);
                const Vec dk = kv.kvec_c[line[1]] - kv.kvec_c[line[0]];
                ensure(line[1] > line[0]);
                const Vec expected = kv.kvec_c[line[1] - line[0]] - kv.kvec_c[0];
                ensure((expected - dk).norm() < 1.e-9);
                for (int i = 0; i < m; ++i)
                {
                    const int l = line[i];
                    const int r = line[(i + 1) % m];
                    ensure(l >= 0 && l < spatial_points && r >= 0 && r < spatial_points);
                    ao.prepare_midmatrix_pblas(cell, l, r, dk, local.data(), layout, kv);
                    Mat b(static_cast<size_t>(n) * n);
                    for (int j = 0; j < layout.ncol; ++j)
                    {
                        const int gcol = layout.local2global_col(j);
                        for (int a = 0; a < layout.nrow; ++a)
                        {
                            const int grow = layout.local2global_row(a);
                            b[grow + static_cast<size_t>(n) * gcol] = local[a + static_cast<size_t>(layout.nrow) * j];
                        }
                    }
                    sum(b);
                    if (l % GlobalV::NPROC == GlobalV::MY_RANK)
                    {
                        edges.push_back(
                            {l, r, dk, field * axis.projected_length * m / ModuleBase::TWO_PI, std::move(b)});
                    }
                }
            }
        }
    }
    // Single-channel convenience overload (scalar nspin=1 or spinor nspin=4).
    Links(int count,
        const UnitCell &u,
        const Grid_Driver &gd,
        const LCAO_Orbitals &orb,
        const K_Vectors &klist,
        const Parallel_Orbitals &layout,
        const hg_fft::FieldMesh &mesh,
        double field)
        : Links(std::vector<int>{count}, u, gd, orb, klist, layout, mesh, field)
    {
    }
    template <typename Read>
    void load(Read read)
    {
        c.assign(channels, {});
        for (int spin = 0; spin < channels; ++spin)
        {
            const int o = occ[spin];
            if (o == 0)
            {
                continue;
            }
            c[spin].assign(spatial_points, Mat(static_cast<size_t>(n) * o));
            const int offset = spin * spatial_points;
            for (int k = 0; k < spatial_points; ++k)
            {
                read(offset + k, c[spin][k].data(), o);
                sum(c[spin][k]);
            }
        }
    }
    bool try_dual_phase(const Edge &e, int spin, const Mat &bc, Mat &inv, double &phase) const
    {
        const int o = occ[spin];
        inv = mul(o, o, n, c[spin][e.l], bc, true);
        auto *data = reinterpret_cast<lapack_complex_double *>(inv.data());
        std::vector<lapack_int> piv(o);
        if (LAPACKE_zgetrf(LAPACK_COL_MAJOR, o, o, data, o, piv.data()) != 0)
        {
            return false;
        }
        int parity = 0;
        double theta = 0.;
        for (int i = 0; i < o; ++i)
        {
            if (piv[i] != i + 1)
            {
                parity ^= 1;
            }
            const Z diag = inv[static_cast<size_t>(i) * (o + 1)];
            if (!std::isfinite(diag.real()) || !std::isfinite(diag.imag()) || std::abs(diag) == 0.)
            {
                return false;
            }
            theta += std::arg(diag);
        }
        if (parity)
        {
            theta += ModuleBase::PI;
        }
        phase = std::remainder(theta, ModuleBase::TWO_PI);
        if (LAPACKE_zgetri(LAPACK_COL_MAJOR, o, data, o, piv.data()) != 0)
        {
            return false;
        }
        double norm = 0.;
        for (const Z &x : inv)
        {
            norm += std::norm(x);
        }
        return std::isfinite(norm) && norm < 1.e16;
    }
    bool try_dual(const Edge &e, int spin, const Mat &bc, Mat &inv) const
    {
        double phase = 0.;
        return try_dual_phase(e, spin, bc, inv, phase);
    }
    Mat dual(const Edge &e, int spin, const Mat &bc) const
    {
        Mat inv;
        ensure(try_dual(e, spin, bc, inv));
        return inv;
    }
    // For -w Im log det(C_l^H B C_r), incoming and outgoing links have opposite signs.
    // Returns false across all MPI ranks if any occupied link becomes singular, non-finite,
    // or crosses a > pi/2 phase jump relative to ref_phases.
    bool try_differentiate_energy(
        const std::vector<std::vector<double>> *ref_phases,
        double ref_energy,
        double &out_energy,
        std::vector<std::vector<double>> &out_phases)
    {
        std::vector<std::vector<Mat>> trial(channels);
        std::vector<std::vector<double>> phases(channels);
        double local_energy = 0.;
        int local_ok = 1;
        for (int spin = 0; spin < channels; ++spin)
        {
            const int o = occ[spin];
            if (o == 0)
            {
                continue;
            }
            trial[spin].assign(spatial_points, Mat(static_cast<size_t>(n) * o));
            phases[spin].assign(edges.size(), 0.);
            const size_t no = static_cast<size_t>(n) * o;
            for (size_t edge_idx = 0; edge_idx < edges.size(); ++edge_idx)
            {
                if (!local_ok)
                {
                    break;
                }
                const Edge &e = edges[edge_idx];
                Mat bc = mul(n, o, n, e.b, c[spin][e.r]);
                Mat inv;
                double phase = 0.;
                if (!try_dual_phase(e, spin, bc, inv, phase))
                {
                    local_ok = 0;
                    break;
                }
                phases[spin][edge_idx] = phase;
                const double wk_l = kv.wk[spin * spatial_points + e.l];
                if (ref_phases)
                {
                    const double delta = std::remainder(phase - (*ref_phases)[spin][edge_idx], ModuleBase::TWO_PI);
                    if (!std::isfinite(delta) || std::abs(delta) > 0.5 * ModuleBase::PI)
                    {
                        local_ok = 0;
                        break;
                    }
                    local_energy -= wk_l * e.weight * delta;
                }
                else
                {
                    local_energy -= wk_l * e.weight * phase;
                }
                Mat a = mul(n, o, o, bc, inv);
                Mat b = mul(n, o, o, mul(n, o, n, e.b, c[spin][e.l], true), inv, false, true);
                for (size_t j = 0; j < no; ++j)
                {
                    trial[spin][e.l][j] += Z(0., 0.5 * e.weight) * a[j];
                    trial[spin][e.r][j] -= Z(0., 0.5 * e.weight) * b[j];
                }
            }
        }
        int global_fail = local_ok ? 0 : 1;
        Parallel_Reduce::reduce_all(global_fail);
        if (global_fail != 0)
        {
            return false;
        }
        Parallel_Reduce::reduce_all(local_energy);
        if (!std::isfinite(local_energy))
        {
            return false;
        }
        for (int spin = 0; spin < channels; ++spin)
        {
            for (auto &g : trial[spin])
            {
                sum(g);
            }
        }
        gradient.swap(trial);
        out_phases.swap(phases);
        out_energy = ref_phases ? (ref_energy + local_energy) : local_energy;
        return true;
    }
    bool try_differentiate()
    {
        double energy = 0.;
        std::vector<std::vector<double>> phases;
        return try_differentiate_energy(nullptr, 0., energy, phases);
    }
    void differentiate() { ensure(try_differentiate()); }
    // Sum over the process grid restores G C^H S; G is replicated, S distributed.
    void add(int k_global, Z *h, const Z *s) const
    {
        const int spin = k_global / spatial_points;
        const int k_sp = k_global % spatial_points;
        const int o = occ[spin];
        if (o == 0)
        {
            return;
        }
        const size_t nn = static_cast<size_t>(n) * n;
        const Mat local(s, s + nn);
        const Mat addend = mul(n, n, o, gradient[spin][k_sp], mul(o, n, n, c[spin][k_sp], local, true));
        for (size_t j = 0; j < nn; ++j)
        {
            h[j] += addend[j];
        }
    }
    void forces(const std::vector<Mat> &h0, ModuleBase::matrix &out);
};
inline void Links::forces(const std::vector<Mat> &h0, ModuleBase::matrix &out)
{
    // For each oriented link W = C_r M^{-1} C_l^H (weighted by true kv.wk[l]).
    // Force is +sum_s wk_s * w * Im Tr[W_s dB].
    // The link contributions to C^H G cancel pairwise; only H0 (including SOC and DFT+U) enters the metric multiplier.
    ensure(static_cast<int>(h0.size()) == nk);
    const size_t nn = static_cast<size_t>(n) * n;
    std::vector<Mat> w_sum(edges.size(), Mat(nn, Z{}));
    for (size_t v = 0; v < edges.size(); ++v)
    {
        const Edge &e = edges[v];
        for (int spin = 0; spin < channels; ++spin)
        {
            const int o = occ[spin];
            if (o == 0)
            {
                continue;
            }
            const double wk_l = kv.wk[spin * spatial_points + e.l];
            Mat inv = dual(e, spin, mul(n, o, n, e.b, c[spin][e.r]));
            Mat ws = mul(n, n, o, mul(n, o, o, c[spin][e.r], inv), c[spin][e.l], false, true);
            for (size_t q = 0; q < nn; ++q)
            {
                w_sum[v][q] += wk_l * ws[q];
            }
        }
    }
    std::vector<Mat> metric_sum(spatial_points);
    for (int k_sp = GlobalV::MY_RANK; k_sp < spatial_points; k_sp += GlobalV::NPROC)
    {
        metric_sum[k_sp].assign(nn, Z{});
        for (int spin = 0; spin < channels; ++spin)
        {
            const int o = occ[spin];
            if (o == 0)
            {
                continue;
            }
            const int kg = spin * spatial_points + k_sp;
            ensure(h0[kg].size() == nn);
            const double wk = kv.wk[kg];
            const Mat eps = mul(o, o, n, c[spin][k_sp], mul(n, o, n, h0[kg], c[spin][k_sp]), true);
            const Mat ms = mul(n, n, o, mul(n, o, o, c[spin][k_sp], eps), c[spin][k_sp], false, true);
            for (size_t q = 0; q < nn; ++q)
            {
                metric_sum[k_sp][q] += wk * ms[q];
            }
        }
    }
    const Vec zero{};
    const double scale = std::sqrt(ModuleBase::FOUR_PI / 3.);
    const int n_spatial = n / npol;
    std::vector<double> f(3 * cell.nat, 0.);
    for (int mu = 0; mu < n_spatial; ++mu)
    {
        const int t = ao.iw2it(cell, mu);
        const int a = ao.iw2ia(cell, mu);
        const int ia = cell.itia2iat(t, a);
        const int l = ao.iw2iL(cell, mu);
        const int r = ao.iw2iN(cell, mu);
        const int m = ao.iw2im(cell, mu);
        const Vec left = cell.atoms[t].tau[a];
        for (int nu = 0; nu < n_spatial; ++nu)
        {
            const int u = ao.iw2it(cell, nu);
            const int b = ao.iw2ia(cell, nu);
            const int ib = cell.itia2iat(u, b);
            const int ll = ao.iw2iL(cell, nu);
            const int rr = ao.iw2iN(cell, nu);
            const int mm = ao.iw2im(cell, nu);
            const auto &rs = ao.orb1_orb2_R[mu][nu];
            for (size_t z = 0; z < rs.size(); ++z)
            {
                const Vec dr = (cell.atoms[u].tau[b] - left + rs[z]) * cell.lat0;
                Vec ds{};
                Vec dm[3]{};
                if (ia != ib)
                {
                    ds = ao.center2_orb11[t][u][l][r][ll].at(rr).cal_grad_overlap(zero, dr, m, mm);
                    const auto &pos = ao.center2_orb21_r[t][u][l][r][ll].at(rr);
                    for (int d = 0; d < 3; ++d)
                    {
                        dm[d] = pos.cal_grad_overlap(zero, dr, m, (d + 1) % 3, mm) * (d == 2 ? scale : -scale);
                    }
                }
                double mult = 0.;
                for (int k_sp = GlobalV::MY_RANK; k_sp < spatial_points; k_sp += GlobalV::NPROC)
                {
                    Z m_val{};
                    for (int sp = 0; sp < npol; ++sp)
                    {
                        const size_t idx = static_cast<size_t>(nu * npol + sp) + static_cast<size_t>(n) * static_cast<size_t>(mu * npol + sp);
                        m_val += metric_sum[k_sp][idx];
                    }
                    mult += std::real(m_val * std::polar(1., ModuleBase::TWO_PI * (kv.kvec_c[k_sp] * rs[z])));
                }
                Vec rel = ds * mult;
                Vec center{};
                for (size_t v = 0; v < edges.size(); ++v)
                {
                    const Edge &e = edges[v];
                    const Vec q = e.dk * cell.tpiba;
                    const double phase = ModuleBase::TWO_PI * (kv.kvec_c[e.r] * rs[z] - e.dk * left);
                    Z w_val{};
                    for (int sp = 0; sp < npol; ++sp)
                    {
                        const size_t idx = static_cast<size_t>(nu * npol + sp) + static_cast<size_t>(n) * static_cast<size_t>(mu * npol + sp);
                        w_val += w_sum[v][idx];
                    }
                    const Z weight = e.weight * w_val * std::polar(1., phase);
                    const Z moment(ao.psi_psi[mu][nu][z], -(q * ao.psi_r_psi[mu][nu][z]));
                    center -= q * std::real(weight * moment);
                    rel += ds * weight.imag() - (dm[0] * q.x + dm[1] * q.y + dm[2] * q.z) * weight.real();
                }
                for (int d = 0; d < 3; ++d)
                {
                    f[3 * ia + d] += center[d] - rel[d];
                    f[3 * ib + d] += rel[d];
                }
            }
        }
    }
    Parallel_Reduce::reduce_all(f.data(), static_cast<int>(f.size()));
    for (int i = 0; i < cell.nat; ++i)
    {
        for (int d = 0; d < 3; ++d)
        {
            out(i, d) = f[3 * i + d];
        }
    }
}

} // namespace hg_link
#endif
