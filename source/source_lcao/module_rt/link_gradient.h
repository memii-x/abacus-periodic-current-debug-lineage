#ifndef HG_LINK_GRADIENT_H
#define HG_LINK_GRADIENT_H
#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_io/module_unk/unk_overlap_lcao.h"
#include "source_lcao/module_rt/hg_field_mesh.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#ifdef __MKL
#include <mkl_cblas.h>
#include <mkl_lapacke.h>
#else
#include <cblas.h>
extern "C"
{
void zgetrf_(const int *m, const int *n, std::complex<double> *a, const int *lda, int *ipiv, int *info);
void zgetri_(const int *n,
             std::complex<double> *a,
             const int *lda,
             const int *ipiv,
             std::complex<double> *work,
             const int *lwork,
             int *info);
}
#endif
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
    double multiplicity = 1.0;
};
struct ReducedFold
{
    int num_rep = 0;
    std::vector<int> k_to_rep_idx;
    std::vector<int> k_multiplicity;
    std::vector<int> rep_k;
    // Accumulates chain-rule gradient from target k_dst onto representative accumulator:
    //   g_rep_accum += scale * S_{k_dst}^{adj}(g_dst).
    std::function<void(int k_dst, int n, int ncols, double scale, const Z *g_dst, Z *g_rep_accum)>
        adjoint_accumulate;
    // Optional little-group projection for representative gradient g_rep given occupied c_rep.
    std::function<void(int rep_idx, int n, int ncols, const Z *c_rep, Z *g_rep)>
        project_little_group;
};
inline bool try_dual_phase_impl(int n, int o, const Mat &c_l, const Mat &bc, Mat &inv, double &phase)
{
    inv = mul(o, o, n, c_l, bc, true);
#ifdef __MKL
    auto *data = reinterpret_cast<lapack_complex_double *>(inv.data());
    std::vector<lapack_int> piv(o);
    if (LAPACKE_zgetrf(LAPACK_COL_MAJOR, o, o, data, o, piv.data()) != 0)
    {
        return false;
    }
#else
    std::vector<int> piv(static_cast<size_t>(o), 0);
    int info = 0;
    zgetrf_(&o, &o, inv.data(), &o, piv.data(), &info);
    if (info != 0)
    {
        return false;
    }
#endif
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
#ifdef __MKL
    if (LAPACKE_zgetri(LAPACK_COL_MAJOR, o, data, o, piv.data()) != 0)
    {
        return false;
    }
#else
    int lwork = -1;
    Z work_query(0.0, 0.0);
    zgetri_(&o, inv.data(), &o, piv.data(), &work_query, &lwork, &info);
    if (info != 0)
    {
        return false;
    }
    lwork = std::max(1, static_cast<int>(work_query.real()));
    std::vector<Z> work(static_cast<size_t>(lwork));
    zgetri_(&o, inv.data(), &o, piv.data(), work.data(), &lwork, &info);
    if (info != 0)
    {
        return false;
    }
#endif
    double norm = 0.;
    for (const Z &x : inv)
    {
        norm += std::norm(x);
    }
    return std::isfinite(norm) && norm < 1.e16;
}
inline bool try_differentiate_edges_full(int n,
                                         int spatial_points,
                                         const std::vector<int> &occ,
                                         const std::vector<Edge> &edges,
                                         const std::vector<std::vector<double>> &wk_by_spin,
                                         const std::vector<std::vector<Mat>> &c,
                                         const std::vector<std::vector<double>> *ref_phases,
                                         double ref_energy,
                                         double &out_energy,
                                         std::vector<std::vector<double>> &out_phases,
                                         std::vector<std::vector<Mat>> &out_gradient)
{
    const int channels = static_cast<int>(occ.size());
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
            const Mat bc = mul(n, o, n, e.b, c[spin][e.r]);
            Mat inv;
            double phase = 0.;
            if (!try_dual_phase_impl(n, o, c[spin][e.l], bc, inv, phase))
            {
                local_ok = 0;
                break;
            }
            phases[spin][edge_idx] = phase;
            const double wk_l = wk_by_spin[spin][e.l];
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
            const Mat a = mul(n, o, o, bc, inv);
            const Mat b_left = mul(n, o, n, e.b, c[spin][e.l], true);
            const Mat b = mul(n, o, o, b_left, inv, false, true);
            const Z coeff_l(0., 0.5 * e.weight);
            const Z coeff_r(0., -0.5 * e.weight);
            for (size_t j = 0; j < no; ++j)
            {
                trial[spin][e.l][j] += coeff_l * a[j];
                trial[spin][e.r][j] += coeff_r * b[j];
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
        for (size_t k = 0; k < trial[spin].size(); ++k)
        {
            sum(trial[spin][k]);
        }
    }
    out_gradient.swap(trial);
    out_phases.swap(phases);
    const double final_energy = ref_phases ? (ref_energy + local_energy) : local_energy;
    out_energy = final_energy;
    return true;
}
inline bool try_differentiate_edges_reduced(int n,
                                            int spatial_points,
                                            const std::vector<int> &occ,
                                            const std::vector<Edge> &edges,
                                            const std::vector<int> &edge_subset,
                                            const std::vector<double> &edge_multiplicity,
                                            const std::vector<std::vector<double>> &wk_by_spin,
                                            const std::vector<std::vector<Mat>> &c,
                                            const ReducedFold &fold,
                                            const std::vector<std::vector<double>> *ref_phases,
                                            double ref_energy,
                                            double &out_energy,
                                            std::vector<std::vector<double>> &out_phases,
                                            std::vector<std::vector<Mat>> &out_gradient)
{
    const int channels = static_cast<int>(occ.size());
    const bool valid_fold = (fold.num_rep > 0)
                            && (static_cast<int>(fold.k_to_rep_idx.size()) == spatial_points)
                            && (static_cast<int>(fold.k_multiplicity.size()) == fold.num_rep)
                            && (static_cast<int>(fold.rep_k.size()) == fold.num_rep)
                            && static_cast<bool>(fold.adjoint_accumulate)
                            && (edge_subset.size() == edge_multiplicity.size());
    if (!valid_fold)
    {
        return false;
    }
    std::vector<std::vector<Mat>> trial_rep(channels);
    std::vector<std::vector<double>> phases(channels);
    double local_energy = 0.;
    int local_ok = 1;
    const size_t n_sub = edge_subset.size();
    for (int spin = 0; spin < channels; ++spin)
    {
        const int o = occ[spin];
        if (o == 0)
        {
            continue;
        }
        const size_t no = static_cast<size_t>(n) * static_cast<size_t>(o);
        trial_rep[spin].assign(static_cast<size_t>(fold.num_rep), Mat(no, Z(0., 0.)));
        phases[spin].assign(n_sub, 0.);
        Mat g_l(no);
        Mat g_r(no);
        for (size_t sub_idx = 0; sub_idx < n_sub; ++sub_idx)
        {
            if (!local_ok)
            {
                break;
            }
            const int edge_idx = edge_subset[sub_idx];
            if (edge_idx < 0 || edge_idx >= static_cast<int>(edges.size()))
            {
                local_ok = 0;
                break;
            }
            const Edge &e = edges[static_cast<size_t>(edge_idx)];
            const double mult = edge_multiplicity[sub_idx];
            const Mat bc = mul(n, o, n, e.b, c[spin][e.r]);
            Mat inv;
            double phase = 0.;
            if (!try_dual_phase_impl(n, o, c[spin][e.l], bc, inv, phase))
            {
                local_ok = 0;
                break;
            }
            phases[spin][sub_idx] = phase;
            const double wk_l = wk_by_spin[spin][e.l];
            if (ref_phases)
            {
                const double delta = std::remainder(phase - (*ref_phases)[spin][sub_idx], ModuleBase::TWO_PI);
                if (!std::isfinite(delta) || std::abs(delta) > 0.5 * ModuleBase::PI)
                {
                    local_ok = 0;
                    break;
                }
                local_energy -= mult * wk_l * e.weight * delta;
            }
            else
            {
                local_energy -= mult * wk_l * e.weight * phase;
            }
            const Mat a = mul(n, o, o, bc, inv);
            const Mat b_left = mul(n, o, n, e.b, c[spin][e.l], true);
            const Mat b = mul(n, o, o, b_left, inv, false, true);
            const Z coeff_l(0., 0.5 * e.weight);
            const Z coeff_r(0., -0.5 * e.weight);
            for (size_t j = 0; j < no; ++j)
            {
                g_l[j] = coeff_l * a[j];
                g_r[j] = coeff_r * b[j];
            }
            const int rep_l = fold.k_to_rep_idx[static_cast<size_t>(e.l)];
            const double scale_l = mult / static_cast<double>(fold.k_multiplicity[static_cast<size_t>(rep_l)]);
            fold.adjoint_accumulate(
                e.l, n, o, scale_l, g_l.data(), trial_rep[spin][static_cast<size_t>(rep_l)].data());
            const int rep_r = fold.k_to_rep_idx[static_cast<size_t>(e.r)];
            const double scale_r = mult / static_cast<double>(fold.k_multiplicity[static_cast<size_t>(rep_r)]);
            fold.adjoint_accumulate(
                e.r, n, o, scale_r, g_r.data(), trial_rep[spin][static_cast<size_t>(rep_r)].data());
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
    std::vector<std::vector<Mat>> full_grad(channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        const int o = occ[spin];
        if (o == 0)
        {
            continue;
        }
        full_grad[spin].resize(static_cast<size_t>(spatial_points));
        for (int r = 0; r < fold.num_rep; ++r)
        {
            const size_t ru = static_cast<size_t>(r);
            sum(trial_rep[spin][ru]);
            const int rk = fold.rep_k[ru];
            if (fold.project_little_group)
            {
                fold.project_little_group(r, n, o, c[spin][static_cast<size_t>(rk)].data(), trial_rep[spin][ru].data());
            }
            full_grad[spin][static_cast<size_t>(rk)].swap(trial_rep[spin][ru]);
        }
    }
    out_gradient.swap(full_grad);
    out_phases.swap(phases);
    const double final_energy = ref_phases ? (ref_energy + local_energy) : local_energy;
    out_energy = final_energy;
    return true;
}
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

    void init_and_build(const Grid_Driver &gd,
                        const LCAO_Orbitals &orb,
                        const Parallel_Orbitals &layout,
                        const hg_fft::FieldMesh &mesh,
                        double field,
                        const std::vector<int> *rep_strings,
                        const std::vector<int> *string_multiplicity)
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
        std::map<int, double> rep_string_mult;
        const bool reduced_strings = (rep_strings != nullptr);
        if (reduced_strings)
        {
            ensure(string_multiplicity != nullptr && rep_strings->size() == string_multiplicity->size());
            for (size_t i = 0; i < rep_strings->size(); ++i)
            {
                ensure((*rep_strings)[i] >= 0 && (*string_multiplicity)[i] > 0);
                rep_string_mult[(*rep_strings)[i]] = static_cast<double>((*string_multiplicity)[i]);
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
        int flat_string_idx = 0;
        for (const auto &axis : mesh.families)
        {
            for (const auto &line : axis.lines)
            {
                double str_mult = 1.0;
                if (reduced_strings)
                {
                    const std::map<int, double>::const_iterator found = rep_string_mult.find(flat_string_idx);
                    ++flat_string_idx;
                    if (found == rep_string_mult.end())
                    {
                        continue;
                    }
                    str_mult = found->second;
                }
                else
                {
                    ++flat_string_idx;
                }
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
                        Edge edge;
                        edge.l = l;
                        edge.r = r;
                        edge.dk = dk;
                        edge.weight = field * axis.projected_length * m / ModuleBase::TWO_PI;
                        edge.b = std::move(b);
                        edge.multiplicity = str_mult;
                        edges.push_back(std::move(edge));
                    }
                }
            }
        }
    }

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
        init_and_build(gd, orb, layout, mesh, field, nullptr, nullptr);
    }
    // Symmetry-reduced constructor: builds Wilson links only on representative strings.
    Links(const std::vector<int> &occupied,
        const UnitCell &u,
        const Grid_Driver &gd,
        const LCAO_Orbitals &orb,
        const K_Vectors &klist,
        const Parallel_Orbitals &layout,
        const hg_fft::FieldMesh &mesh,
        double field,
        const std::vector<int> &rep_strings,
        const std::vector<int> &string_multiplicity)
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
        init_and_build(gd, orb, layout, mesh, field, &rep_strings, &string_multiplicity);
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
    size_t num_edges() const { return edges.size(); }
    const std::vector<std::vector<Mat>> &gradients() const { return gradient; }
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
        return try_dual_phase_impl(n, o, c[spin][e.l], bc, inv, phase);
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
        std::vector<std::vector<double>> wk_by_spin(channels, std::vector<double>(spatial_points, 0.));
        for (int spin = 0; spin < channels; ++spin)
        {
            const int offset = spin * spatial_points;
            for (int k = 0; k < spatial_points; ++k)
            {
                wk_by_spin[spin][k] = kv.wk[offset + k];
            }
        }
        return try_differentiate_edges_full(
            n, spatial_points, occ, edges, wk_by_spin, c, ref_phases, ref_energy, out_energy, out_phases, gradient);
    }
    // Symmetry-reduced differentiation on an explicit subset of stored edges with per-edge
    // string multiplicities, folding chain-rule gradients onto representative k-points via `fold`.
    bool try_differentiate_energy_reduced(
        const std::vector<int> &edge_subset,
        const std::vector<double> &edge_multiplicity,
        const ReducedFold &fold,
        const std::vector<std::vector<double>> *ref_phases,
        double ref_energy,
        double &out_energy,
        std::vector<std::vector<double>> &out_phases)
    {
        std::vector<std::vector<double>> wk_by_spin(channels, std::vector<double>(spatial_points, 0.));
        for (int spin = 0; spin < channels; ++spin)
        {
            const int offset = spin * spatial_points;
            for (int k = 0; k < spatial_points; ++k)
            {
                wk_by_spin[spin][k] = kv.wk[offset + k];
            }
        }
        return try_differentiate_edges_reduced(
            n, spatial_points, occ, edges, edge_subset, edge_multiplicity, wk_by_spin, c, fold,
            ref_phases, ref_energy, out_energy, out_phases, gradient);
    }
    // Convenience overload when Links was constructed with representative strings:
    // evaluates all stored edges weighted by their stored string multiplicity.
    bool try_differentiate_energy_reduced(
        const ReducedFold &fold,
        const std::vector<std::vector<double>> *ref_phases,
        double ref_energy,
        double &out_energy,
        std::vector<std::vector<double>> &out_phases)
    {
        std::vector<int> edge_subset(edges.size());
        std::vector<double> edge_multiplicity(edges.size(), 1.0);
        for (size_t i = 0; i < edges.size(); ++i)
        {
            edge_subset[i] = static_cast<int>(i);
            edge_multiplicity[i] = edges[i].multiplicity;
        }
        return try_differentiate_energy_reduced(
            edge_subset, edge_multiplicity, fold, ref_phases, ref_energy, out_energy, out_phases);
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
