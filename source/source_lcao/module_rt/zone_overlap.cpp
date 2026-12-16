#include "rt_per_k.h"
#include "rt_serial.h"
#include "zone_overlap.h"
#include "zone_columns.h"


#include "source_base/constants.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif



namespace module_rt
{
namespace
{
using Clock = std::chrono::steady_clock;
using Values = std::vector<ZoneScalar>;
using zone_columns::product;
using zone_columns::worker;

struct ForceWork
{
    Values phase;
    Values block;
    Values z;
    Values weighted;
    Values scratch;
    std::vector<int> pivots;
};

void fold(const CurrentFrame& frame, const ZoneVector& electric, const ZonePair& pair,
          int start, int count, int bank, int spin, const Values& data,
          ForceWork& work, ZoneScalar* buffer, std::size_t stride)
{
    // H keeps every spin entry. S, G and partial-dot may share a scalar layout.
    const int dim = frame.n / spin;
    const int nr = static_cast<int>(pair.images.size());
    const int cols = pair.cols / spin;
    const int rows = pair.rows / spin;
    const int area = rows * cols;
    const int fields = bank < 2 ? 1 : 2;
    const int vectors = fields * count;
    work.phase.resize(nr * vectors);
    for (int r = 0; r < nr; ++r)
    {
        const auto& image = pair.images[r];
        const ZoneVector shift(image.x, image.y, image.z);
        const auto& a = frame.lattice;
        const auto cart = double(image.x) * a[0] + double(image.y) * a[1] + double(image.z) * a[2];
        const ZoneScalar field = std::polar(1.0, (frame.field * cart) * frame.lat0);
        // folding_partial_dot uses cal_dtau(iat1, iat1, R), without an extra i.
        const double partial = (electric * cart) * frame.lat0;
        for (int k = 0; k < count; ++k)
        {
            const int index = k * fields * nr + r;
            const double angle = (frame.points[start + k] * shift) * ModuleBase::TWO_PI;
            const auto value = std::polar(1.0, angle) * field;
            work.phase[index] = value;
            if (fields == 2)
            {
                work.phase[index + nr] = partial * value;
            }
        }
    }
    work.block.resize(area * vectors);
    const auto* src = data.data() + pair.offset / (spin * spin);
    product('N', 'N', area, vectors, nr, src, work.phase.data(), work.block.data());
    for (int k = 0; k < count; ++k)
    {
        for (int d = 0; d < fields; ++d)
        {
            const auto* block = work.block.data() + (k * fields + d) * area;
            auto* output = buffer + k * stride + d * dim * dim + (pair.col / spin) * dim + pair.row / spin;
            for (int j = 0; j < cols; ++j)
            {
                for (int i = 0; i < rows; ++i)
                {
                    output[j * dim + i] = block[i * cols + j];
                }
            }
        }
    }
}

void atom_diagonal(const CurrentFrame& frame, int k, int spin, const std::vector<int>& starts,
                   ZoneScalar* matrices, ForceWork& w, double* out)
{
    const int n = frame.n;
    const int b = frame.bands;
    const int dim = n / spin;
    const int columns = b * spin;
    const int size = dim * dim;
    const auto* c = frame.coefficients.data() + std::size_t(k) * n * b;
    auto* s = matrices + n * n;
    // D^T = C W C^H. Compute D^T H^H S^-1 as C W Z^H with S^H Z = H C.
    // Even the scalar spin block has complex entries at nonzero k.
    product('N', 'N', n, b, n, matrices, c, w.z.data());
    for (int j = 0; j < b; ++j)
    {
        const double weight = frame.weights[k * b + j];
        for (int i = j * n; i < (j + 1) * n; ++i)
        {
            w.weighted[i] = weight * c[i];
        }
    }
    if (spin == 2)
    {
        zone_columns::split_columns(w.z, dim, b, w.scratch.data());
        zone_columns::split_columns(w.weighted, dim, b, w.scratch.data());
    }
    int info = 0;
    zgetrf_(&dim, &dim, s, &dim, w.pivots.data(), &info);
    if (info == 0)
    {
        rt_lapack::getrs("C", &dim, &columns, s, &dim, w.pivots.data(), w.z.data(), &dim, &info);
    }
    if (info)
    {
        throw std::runtime_error("Overlap force metric solve failed");
    }
    auto* l = w.scratch.data();
    auto* q = l + size;
    product('N', 'C', dim, dim, columns, w.weighted.data(), w.z.data(), l);
    if (spin == 2)
    {
        // The solved columns are no longer needed.
        std::copy_n(c, n * b, w.z.data());
        zone_columns::split_columns(w.z, dim, b, q);
        c = w.z.data();
    }
    product('N', 'C', dim, dim, columns, w.weighted.data(), c, q);
    for (int d = 0; d < 3; ++d)
    {
        const auto* g = s + (1 + 2 * d) * size;
        const auto* p = g + size;
        for (std::size_t atom = 0; atom + 1 < starts.size(); ++atom)
        {
            double value = 0.0;
            for (int i = starts[atom] / spin; i < starts[atom + 1] / spin; ++i)
            {
                for (int j = 0; j < dim; ++j)
                {
                    const int u = i + j * dim;
                    const int v = j + i * dim;
                    value += std::real(2.0 * l[u] * g[v] - q[u] * p[v]);
                }
            }
            if (!std::isfinite(value))
            {
                throw std::runtime_error("Nonfinite overlap force");
            }
            out[3 * atom + d] = value;
        }
    }
}

std::vector<double> overlap_terms(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                  const std::vector<int>& starts, CurrentTimes& timing,
                                  const bool spinor, const Values* folded_h, const Values* folded_s)
{
    const int tile = spinor ? 12 : 16;
    const int n = frame.n;
    const int b = frame.bands;
    const int nk = static_cast<int>(frame.points.size());
    if (n <= 0 || (spinor && n % 2) || b <= 0 || b > n || frame.weights.size() != std::size_t(nk) * b
        || frame.coefficients.size() != std::size_t(nk) * n * b || starts.size() < 2
        || starts.front() != 0 || starts.back() != n || !std::is_sorted(starts.begin(), starts.end()))
    {
        throw std::invalid_argument("Overlap force layout");
    }
    const std::size_t square = static_cast<std::size_t>(n) * n;
    if (folded_h && (folded_h->size() != square * nk || folded_s->size() != square * nk))
    {
        throw std::invalid_argument("Scalar overlap endpoint dimensions");
    }
    std::array<Values, 5> compact;
    int spin = spinor ? 2 : 1;
    for (int offset : starts)
    {
        if (offset % 2)
        {
            spin = 1;
        }
    }
    for (int bank = 1; bank < 5 && spin == 2; ++bank)
    {
        compact[bank] = zone_columns::scalar_part(frame.banks[bank]);
        if (compact[bank].empty())
        {
            spin = 1;
        }
    }
    timing.spin = spin;
    const std::size_t area = std::size_t(n / spin) * (n / spin);
    const std::size_t stride = std::size_t(n) * n + 7 * area;
    const std::size_t axes = 3 * (starts.size() - 1);
    std::vector<double> result(nk * axes);
    zone_columns::ColumnStorage workspace(std::min(tile, nk) * stride, !spinor);
    auto& buffer = workspace.values();
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    std::vector<ForceWork> pool(threads);
    for (auto& w : pool)
    {
        w.z.resize(n * b);
        w.weighted.resize(n * b);
        w.pivots.resize(n);
        w.scratch.resize(area + std::max(area, std::size_t(n) * b));
    }
    for (int start = 0; start < nk; start += tile)
    {
        const auto begin = Clock::now();
        const int count = std::min(tile, nk - start);
        workspace.clear(count * stride);
        if (folded_h)
        {
            // LU overwrites S. Keep the accepted endpoint arrays read-only.
            for (int k = 0; k < count; ++k)
            {
                const std::size_t offset = (start + k) * square;
                auto* dest = buffer.data() + k * stride;
                std::copy_n(folded_h->data() + offset, square, dest);
                std::copy_n(folded_s->data() + offset, square, dest + square);
            }
        }
        std::exception_ptr error;
        const int first_bank = folded_h ? 2 : 0;
        for (int bank = first_bank; bank < 5; ++bank)
        {
            const int block_spin = bank == 0 ? 1 : spin;
            const auto& source = block_spin == 1 ? frame.banks[bank].values : compact[bank];
            const auto& pairs = frame.banks[bank].pairs;
            const int blocks = static_cast<int>(pairs.size());
            const std::size_t slot = bank < 2 ? 0 : 1 + 2 * (bank - 2);
            const std::size_t base = bank == 0 ? 0 : std::size_t(n) * n + slot * area;
            auto* target = buffer.data() + base;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
            for (int j = 0; j < blocks; ++j)
            {
                try
                {
                    fold(frame, electric_ry, pairs[j], start, count, bank, block_spin, source,
                         pool[worker()], target, stride);
                }
                catch (...)
                {
#ifdef _OPENMP
#pragma omp critical(zone_overlap_error)
#endif
                    error = std::current_exception();
                }
            }
            if (error)
            {
                std::rethrow_exception(error);
            }
        }
        const auto assembled = Clock::now();
        std::vector<std::exception_ptr> errors(tile);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int k = 0; k < count; ++k)
        {
            run_k_task(errors[k], [&] {
                atom_diagonal(frame, start + k, spin, starts, buffer.data() + k * stride,
                              pool[worker()], result.data() + (start + k) * axes);
            });
        }
        for (int k = 0; k < count; ++k)
        {
            if (errors[k])
            {
                std::rethrow_exception(errors[k]);
            }
        }
        timing.fold += std::chrono::duration<double>(assembled - begin).count();
        timing.trace += std::chrono::duration<double>(Clock::now() - assembled).count();
    }
    return result;
}
} // namespace

std::vector<double> local_overlap(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                  const std::vector<int>& starts, CurrentTimes& timing)
{
    return overlap_terms(frame, electric_ry, starts, timing, true, nullptr, nullptr);
}

std::vector<double> scalar_overlap(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                   const std::vector<int>& starts, CurrentTimes& timing)
{
    return overlap_terms(frame, electric_ry, starts, timing, false, nullptr, nullptr);
}

std::vector<double> scalar_overlap_folded(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                          const std::vector<int>& starts, CurrentTimes& timing,
                                          const std::vector<ZoneScalar>& h, const std::vector<ZoneScalar>& s)
{
    return overlap_terms(frame, electric_ry, starts, timing, false, &h, &s);
}
} // namespace module_rt
