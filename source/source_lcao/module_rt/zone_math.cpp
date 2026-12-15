#include "zone_math.h"

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <string>
#include <limits>
#include <stdexcept>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace module_rt
{
namespace
{
// Limit temporary dense storage independently of the number of k points.
constexpr int tile_width = 16;
using Scalar = ZoneScalar;

int worker_index()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

void multiply(int m, int n, int k, const Scalar* a, const Scalar* b, Scalar* c, bool transpose)
{
    const char order = transpose ? 'T' : 'N';
    const int leading = transpose ? n : k;
    const Scalar one(1.0);
    const Scalar zero(0.0);
    BlasConnector::gemm_cm('N', order, m, n, k, one, a, m, b, leading, zero, c, m);
}

Scalar field_factor(const ZoneImage& r, const ZoneVector& field, const ZonePhases& cell, bool old)
{
    const auto cart = double(r.x) * cell.a1 + double(r.y) * cell.a2 + double(r.z) * cell.a3;
    double argument = field * cart * cell.lat0;
    if (old)
    {
        // The historical operator was already transported to the current images.
        argument = (field * cell.a1) * cell.lat0 * r.x + (field * cell.a2) * cell.lat0 * r.y
                   + (field * cell.a3) * cell.lat0 * r.z;
    }
    return std::polar(1.0, argument);
}

void pauli(const ZoneMap& map, const ZoneBlocks& raw, std::vector<double>& result)
{
    // y = Im(up,down) - Im(down,up) in the conjugated-first convention.
    result.resize(raw.size());
    for (const auto& block : map.pairs())
    {
        const int area = block.rows * block.cols;
        const int stride = block.cols;
        for (std::size_t r = 0; r < block.images.size(); ++r)
        {
            const int base = block.offset + r * area;
            for (int i = 0; i < block.rows; i += 2)
            {
                for (int j = 0; j < block.cols; j += 2)
                {
                    const int u = base + i * stride + j;
                    const int v = u + stride;
                    result[u] = std::real(raw[u] + raw[v + 1]);
                    result[u + 1] = std::real(raw[u + 1] + raw[v]);
                    result[v] = std::imag(raw[u + 1] - raw[v]);
                    result[v + 1] = std::real(raw[u] - raw[v + 1]);
                }
            }
        }
    }
}
} // namespace

ZoneMath::ZoneMath(const ZoneDimensions& shape, const ZoneGeometry& graphs, const ZonePhases& fields)
    : ZoneMath(shape, graphs, fields, false, false)
{
}

ZoneMath::ZoneMath(const ZoneDimensions& shape, const ZoneGeometry& graphs, const ZonePhases& fields,
                   bool series, bool planes)
    : shape_(shape), graphs_(graphs), fields_(fields), use_series_(series)
{
    const int n = shape_.n;
    if (n <= 0 || n > std::numeric_limits<int>::max() / 7 / n
        || shape_.occupied <= 0 || shape_.occupied > n || shape_.weights.size() != shape_.points.size()
        || !std::isfinite(shape_.dt_au) || shape_.dt_au <= 0)
    {
        throw std::invalid_argument("Zone dimensions or time step");
    }
    square_ = n * n;
    columns_ = n * shape_.occupied;
    const int local = static_cast<int>(shape_.points.size());
    const int width = std::min(tile_width, local);
    points_.reserve(width);
    for (int k = 0; k < width; ++k)
    {
        points_.emplace_back(n, shape_.occupied);
    }
#ifdef _OPENMP
    threads_ = omp_get_max_threads();
#endif
    if (planes)
    {
        plane_ = ZonePlane::create(n, graphs_.h, shape_.points, threads_);
    }
    scratch_.resize(threads_);
    std::size_t largest = 0;
    std::size_t area = 0;
    for (const ZoneMap* graph : {&graphs_.old_h, &graphs_.old_s, &graphs_.h, &graphs_.s, &graphs_.density})
    {
        for (const auto& block : graph->pairs())
        {
            const std::size_t size = std::size_t(block.rows) * block.cols;
            area = std::max(area, size);
            largest = std::max(largest, size * block.images.size());
        }
    }
    for (Buffer& work : scratch_)
    {
        work.packed.resize(area * width);
        work.output.resize(std::max(area * width, largest));
    }
    stage_h_ = phases(graphs_.h, fields_.stage, false);
    stage_s_ = phases(graphs_.s, fields_.stage, false);
    arrival_h_ = phases(graphs_.h, fields_.arrival, false);
    arrival_s_ = phases(graphs_.s, fields_.arrival, false);
    left_h_ = phases(graphs_.old_h, fields_.stage, true);
    left_s_ = phases(graphs_.old_s, fields_.stage, true);
    density_ = phases(graphs_.density, fields_.arrival, false);
}

ZoneMath::Table ZoneMath::phases(const ZoneMap& graph, const ZoneVector& field, bool old) const
{
    Table table;
    for (const auto& block : graph.pairs())
    {
        const std::size_t nr = block.images.size();
        table.pairs.emplace_back(nr * shape_.points.size());
        ZoneBlocks& z = table.pairs.back();
        for (std::size_t r = 0; r < nr; ++r)
        {
            const ZoneImage& image = block.images[r];
            const ZoneVector shift(image.x, image.y, image.z);
            const Scalar phase = field_factor(image, field, fields_, old);
            for (std::size_t k = 0; k < shape_.points.size(); ++k)
            {
                const double arg = (shape_.points[k] * shift) * ModuleBase::TWO_PI;
                double sn = 0.0;
                double cs = 0.0;
                ModuleBase::libm::sincos(arg, &sn, &cs);
                z[k * nr + r] = Scalar(cs, sn) * phase;
            }
        }
    }
    return table;
}

void ZoneMath::fold(const ZoneMap& graph, const Table& phase, const ZoneBlocks& values, int slot)
{
    if (values.size() != static_cast<std::size_t>(graph.size()))
    {
        throw std::invalid_argument("Zone real-space operator size");
    }
    for (int k = 0; k < count_; ++k)
    {
        Scalar* a = points_[k].input.data() + square_ * slot;
        std::fill_n(a, square_, Scalar(0));
    }
    const int size = static_cast<int>(graph.pairs().size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads_)
#endif
    for (int t = 0; t < size; ++t)
    {
        const ZonePair& p = graph.pairs()[t];
        const int area = p.rows * p.cols;
        const int nr = static_cast<int>(p.images.size());
        const Scalar* x = values.data() + p.offset;
        const Scalar* z = phase.pairs[t].data() + std::size_t(start_) * nr;
        Scalar* y = scratch_[worker_index()].output.data();
        multiply(area, count_, nr, x, z, y, false);
        for (int k = 0; k < count_; ++k)
        {
            Scalar* dst = points_[k].input.data() + slot * square_ + p.col * shape_.n + p.row;
            const Scalar* src = y + std::size_t(k) * area;
            for (int j = 0; j < p.cols; ++j)
            {
                for (int i = 0; i < p.rows; ++i)
                {
                    dst[j * shape_.n + i] = src[i * p.cols + j];
                }
            }
        }
    }
}

void ZoneMath::solve(const ZoneBlocks& previous, ZoneTrial& out, bool reuse)
{
    std::exception_ptr errors[tile_width];
    MetricResult metrics[tile_width];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
    for (int k = 0; k < count_; ++k)
    {
        try
        {
            const int local = start_ + k;
            const std::size_t start = std::size_t(local) * columns_;
            DenseKWorkspace& point = points_[k];
            const Scalar* input = previous.data() + start;
            double* energy = out.energies.data() + std::size_t(local) * shape_.occupied;
            if (reuse)
            {
                Scalar* first = point.input.data();
                const Scalar* last = first + 2 * square_;
                if (plane_)
                {
                    first = plane_->stage(local);
                    last = plane_->arrival(local);
                }
                const TrialHamiltonian h{first, last};
                auto* report = use_series_ ? &metrics[k] : nullptr;
                point.propagate_interval(shape_.dt_au, energy, input, interval_[local], h, report);
            }
            else
            {
                std::copy_n(input, columns_, point.input.data() + 6 * square_);
                point.propagate(shape_.dt_au, energy);
            }
            Scalar* dest = out.coefficients.data() + start;
            std::copy_n(point.result.data(), columns_, dest);
            const double weight = shape_.weights[local];
            for (int i = 0; i < columns_; ++i)
            {
                point.tmp[i] = std::conj(dest[i]) * weight;
            }
            // The stage H workspace is dead. Use it for weighted DMK.
            multiply(shape_.n, shape_.n, shape_.occupied, point.tmp.data(), dest, point.input.data(), true);
        }
        catch (...)
        {
            errors[k] = std::current_exception();
        }
    }
    for (int k = 0; k < count_; ++k)
    {
        out.series_hits += metrics[k].used;
        out.max_defect_squared = std::max(out.max_defect_squared, metrics[k].defect_squared);
        if (!errors[k])
        {
            continue;
        }
        try
        {
            std::rethrow_exception(errors[k]);
        }
        catch (const std::exception& cause)
        {
            const int global_k = shape_.first_k + start_ + k;
            throw std::runtime_error("Zone k=" + std::to_string(global_k) + " " + cause.what());
        }
    }
}

void ZoneMath::add_density(ZoneBlocks& total)
{
    const int size = static_cast<int>(graphs_.density.pairs().size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads_)
#endif
    for (int t = 0; t < size; ++t)
    {
        const ZonePair& p = graphs_.density.pairs()[t];
        const int area = p.rows * p.cols;
        const int nr = static_cast<int>(p.images.size());
        Buffer& work = scratch_[worker_index()];
        for (int k = 0; k < count_; ++k)
        {
            const Scalar* d = points_[k].input.data() + p.col * shape_.n + p.row;
            Scalar* packed = work.packed.data() + std::size_t(k) * area;
            for (int i = 0; i < p.rows; ++i)
            {
                for (int j = 0; j < p.cols; ++j)
                {
                    packed[i * p.cols + j] = d[i + j * shape_.n];
                }
            }
        }
        const Scalar* z = density_.pairs[t].data() + std::size_t(start_) * nr;
        multiply(area, nr, count_, work.packed.data(), z, work.output.data(), true);
        for (int i = 0; i < area * nr; ++i)
        {
            total[p.offset + i] += work.output[i];
        }
    }
}

void ZoneMath::bind_interval(const ZoneBlocks& s, const ZoneBlocks& old_h, const ZoneBlocks& old_s,
                             ZoneBlocks previous, bool fixed_right)
{
    const int nk = static_cast<int>(shape_.points.size());
    if (previous.size() != std::size_t(nk) * columns_ || !interval_.empty())
    {
        throw std::invalid_argument("Invalid or repeated zone interval");
    }
    std::vector<DenseInterval> prepared(nk);
    for (start_ = 0; start_ < nk; start_ += count_)
    {
        count_ = std::min(tile_width, nk - start_);
        fold(graphs_.s, stage_s_, s, 1);
        fold(graphs_.s, arrival_s_, s, 3);
        fold(graphs_.old_h, left_h_, old_h, 4);
        fold(graphs_.old_s, left_s_, old_s, 5);
        std::exception_ptr errors[tile_width];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
        for (int k = 0; k < count_; ++k)
        {
            const int local = start_ + k;
            try
            {
                const auto* c = previous.data() + std::size_t(local) * columns_;
                points_[k].prepare_interval(c, fixed_right, prepared[local]);
            }
            catch (...)
            {
                errors[k] = std::current_exception();
            }
        }
        for (int k = 0; k < count_; ++k)
        {
            if (errors[k])
            {
                std::rethrow_exception(errors[k]);
            }
        }
    }
    interval_.swap(prepared);
    left_.swap(previous);
}

std::size_t ZoneMath::interval_elements() const
{
    std::size_t total = 0;
    for (const auto& op : interval_)
    {
        total += op.h_left.size() + op.midpoint.size() + op.arrival.size() + op.right.size();
    }
    return total;
}

int ZoneMath::scalar_metrics() const
{
    int count = 0;
    for (const auto& op : interval_)
    {
        count += 4 * op.midpoint.size() == std::size_t(square_);
        count += 4 * op.arrival.size() == std::size_t(square_);
    }
    return count;
}

void ZoneMath::propose(const ZoneOperators& op, const ZoneBlocks& previous, ZoneTrial& out)
{
    sweep(op.h, &op, previous, out);
}

void ZoneMath::propose_interval(const ZoneBlocks& h, ZoneTrial& out)
{
    if (interval_.size() != shape_.points.size())
    {
        throw std::logic_error("Missing zone interval");
    }
    sweep(h, nullptr, left_, out);
}

void ZoneMath::sweep(const ZoneBlocks& h, const ZoneOperators* full, const ZoneBlocks& previous, ZoneTrial& out)
{
    const int nk = static_cast<int>(shape_.points.size());
    if (previous.size() != std::size_t(nk) * columns_)
    {
        throw std::invalid_argument("Zone left coefficient size");
    }
    out.coefficients.resize(previous.size());
    out.energies.resize(std::size_t(nk) * shape_.occupied);
    ZoneBlocks total(graphs_.density.size());
    out.series_hits = 0;
    out.max_defect_squared = 0.0;
    out.plane_points = plane_ && !full ? plane_->size() : 0;
    for (start_ = 0; start_ < nk; start_ += count_)
    {
        count_ = std::min(tile_width, nk - start_);
        if (out.plane_points)
        {
            const int offset = start_ % out.plane_points;
            count_ = std::min(count_, out.plane_points - offset);
            if (offset == 0)
            {
                plane_->fold(start_, h, stage_h_.pairs, arrival_h_.pairs);
            }
        }
        else
        {
            fold(graphs_.h, stage_h_, h, 0);
            fold(graphs_.h, arrival_h_, h, 2);
        }
        if (full)
        {
            fold(graphs_.s, stage_s_, full->s, 1);
            fold(graphs_.s, arrival_s_, full->s, 3);
            fold(graphs_.old_h, left_h_, full->old_h, 4);
            fold(graphs_.old_s, left_s_, full->old_s, 5);
        }
        solve(previous, out, !full);
        add_density(total);
    }
    pauli(graphs_.density, total, out.pauli);
}
} // namespace module_rt
