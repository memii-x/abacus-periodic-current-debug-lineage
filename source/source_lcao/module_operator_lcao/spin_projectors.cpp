#include "spin_projectors.h"
#include "operator_fs_utils.h"
#include "projector_blas.h"
#include "source_base/module_external/blas_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <new>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hamilt
{
namespace spin_projectors
{
namespace
{
// The AO/projector overlaps are real and independent of spin. The four
// two-component spin channels differ only in the sparse on-site coefficients.
using Complex = std::complex<double>;
using IntegerImage = ModuleBase::Vector3<int>;
using Real = std::vector<double>;

struct Entry
{
    int p;
    int q;
    int spin;
    Complex d;
};

struct Image
{
    int atom;
    IntegerImage cell;
    int rows;
    int cols;
    int first;
    Real bra;
};

struct Center
{
    int type = 0;
    int stride = 0;
    int required = 0;
    int columns = 0;
    std::vector<Entry> sparse;
    std::vector<Image> images;
    Real ket;

    bool layout(const UnitCell& cell, const Parallel_Orbitals& pv, const AdjacentAtomInfo& near, int center)
    {
        int ia = 0;
        cell.iat2iait(center, &ia, &type);
        auto& pp = cell.atoms[type].ncpp;
        for (int spin = 0; spin < 4; ++spin)
        {
            for (int k = 0; k < pp.non_zero_count_soc[spin]; ++k)
            {
                const int p = pp.index1_soc[spin][k];
                const int q = pp.index2_soc[spin][k];
                if (p < 0 || q < 0) { return false; }
                const Complex* d = nullptr;
                pp.get_d(spin, p, q, d);
                if (!d) { return false; }
                sparse.push_back({p, q, spin, *d});
                stride = std::max(stride, p + 1);
                required = std::max(required, q + 1);
            }
        }
        if (!stride) { return true; }
        images.resize(near.adj_num + 1);
        for (int i = 0; i <= near.adj_num; ++i)
        {
            auto& block = images[i];
            const auto t = near.ntype[i];
            const int nw = cell.atoms[t].nw;
            block.atom = cell.itia2iat(t, near.natom[i]);
            block.cell = near.box[i];
            const auto row = pv.get_indexes_row(block.atom);
            const auto col = pv.get_indexes_col(block.atom);
            if (!paired(row, nw) || !paired(col, nw)) { return false; }
            block.rows = row.size() / 2;
            block.cols = col.size() / 2;
            block.first = columns;
            if (block.cols > std::numeric_limits<int>::max() / 8 - columns) { return false; }
            columns += block.cols;
            block.bra.resize(std::size_t(stride) * block.rows);
        }
        ket.assign(std::size_t(8) * columns * stride, 0.);
        return true;
    }

    bool prepare(const UnitCell& cell, const TwoCenterIntegrator& integrator, const Parallel_Orbitals& pv,
                 const AdjacentAtomInfo& near, int center, int k)
    {
        auto& block = images[k];
        const int t = near.ntype[k];
        const auto& atom = cell.atoms[t];
        const auto position = (cell.get_tau(center) - near.adjacent_tau[k]) * cell.lat0;
        const auto row = pv.get_indexes_row(block.atom);
        const auto col = pv.get_indexes_col(block.atom);
        std::vector<int> ir(atom.nw, -1);
        std::vector<int> ic(atom.nw, -1);
        for (int i = 0; i < block.rows; ++i)
        {
            int& pos = ir[row[2 * i] / 2];
            if (pos >= 0) { return false; }
            pos = i;
        }
        for (int i = 0; i < block.cols; ++i)
        {
            int& pos = ic[col[2 * i] / 2];
            if (pos >= 0) { return false; }
            pos = i;
        }
        std::vector<Real> snap;
        for (int orb = 0; orb < atom.nw; ++orb)
        {
            if (ir[orb] < 0 && ic[orb] < 0) { continue; }
            const auto qn = OperatorForceStress::get_orbital_qn(atom, orb);
            integrator.snap(t, qn.L, qn.N, qn.M, type, position, false, snap);
            if (snap.empty() || snap[0].size() < std::size_t(std::max(stride, required))) { return false; }
            if (ir[orb] >= 0)
            {
                std::copy_n(snap[0].data(), stride, block.bra.data() + std::size_t(ir[orb]) * stride);
            }
            if (ic[orb] < 0) { continue; }
            double* dest = ket.data() + std::size_t(8) * (ic[orb] + block.first) * stride;
            for (const auto& e : sparse)
            {
                double* v = dest + (2 * e.spin) * stride + e.p;
                *v += snap[0][e.q] * e.d.real();
                v[stride] += snap[0][e.q] * e.d.imag();
            }
        }
        return true;
    }

    void apply(HContainer<Complex>& h, int atom, int first, int last, double* work) const
    {
        if (!columns) { return; }
        // For each right AO pack real, imaginary in the original spin
        // order (00, 01, 10, 11). Use transpose, never a spin adjoint.
        const int width = columns * 8;
        for (const auto& left : images)
        {
            if (left.atom != atom) { continue; }
            BlasConnector::gemm_cm('T', 'N', width, last - first, stride, 1., ket.data(), stride,
                                   left.bra.data() + std::size_t(first) * stride, stride, 0., work, width);
            for (const auto& right : images)
            {
                if (!right.cols) { continue; }
                auto* block = h.find_matrix(atom, right.atom, right.cell - left.cell);
                if (!block) { continue; }
                for (int i = first; i < last; ++i)
                {
                    const double* z = work + std::size_t(i - first) * width + right.first * 8;
                    Complex* out = block->get_pointer() + std::size_t(4) * i * right.cols;
                    for (int j = 0; j < right.cols; ++j)
                    {
                        out[0] += Complex(z[0], z[1]);
                        out[1] += Complex(z[2], z[3]);
                        out[2 * right.cols] += Complex(z[4], z[5]);
                        out[2 * right.cols + 1] += Complex(z[6], z[7]);
                        z += 8;
                        out += 2;
                    }
                }
            }
        }
    }
};

} // namespace

bool accumulate(const UnitCell& cell, const TwoCenterIntegrator& integrator, const Parallel_Orbitals& pv,
                const std::vector<AdjacentAtomInfo>& adj, HContainer<Complex>& h)
try
{
    if (h.is_gamma_only() || !h.get_wrapper() || adj.size() != std::size_t(cell.nat)) { return false; }
    // Each strip owns both spin rows of its spatial orbitals, including
    // contributions from distinct centers with the same image difference.
    constexpr int strip = 4;
    std::vector<Center> batches(cell.nat);
    std::vector<std::pair<int, int>> inputs;
    struct Task
    {
        int atom;
        int first;
        int last;
    };
    std::vector<Task> targets;
    int cols = 0;
    for (int i = 0; i < cell.nat; ++i)
    {
        auto& batch = batches[i];
        if (!batch.layout(cell, pv, adj[i], i)) { return false; }
        cols = std::max(cols, batch.columns);
        for (int k = 0; k < int(batch.images.size()); ++k) { inputs.emplace_back(i, k); }
        const int n = pv.get_indexes_row(i).size() / 2;
        for (int first = 0; first < n; first += strip)
        {
            targets.push_back({i, first, std::min(n, first + strip)});
        }
    }
    int invalid = 0;
#pragma omp parallel for schedule(dynamic) reduction(|:invalid)
    for (int p = 0; p < int(inputs.size()); ++p)
    {
        const int i = inputs[p].first;
        try
        {
            if (!batches[i].prepare(cell, integrator, pv, adj[i], i, inputs[p].second)) { invalid = 1; }
        }
        catch (const std::bad_alloc&) { invalid = 1; }
    }
    if (invalid) { return false; }
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    const auto length = std::size_t(8) * cols * strip;
    Real scratch(threads * length + 1);
#pragma omp parallel
    {
        ProjectorBlasScope worker;
        double* work = scratch.data();
#ifdef _OPENMP
        work += omp_get_thread_num() * length;
#endif
#pragma omp for schedule(dynamic)
        for (int i = 0; i < int(targets.size()); ++i)
        {
            const auto& task = targets[i];
            for (const auto& batch : batches)
            {
                batch.apply(h, task.atom, task.first, task.last, work);
            }
        }
    }
    return true;
}
catch (const std::bad_alloc&)
{
    // All allocations precede the first write to the operator matrix.
    return false;
}
} // namespace spin_projectors
} // namespace hamilt
