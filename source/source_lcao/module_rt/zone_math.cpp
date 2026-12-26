#include "rt_per_k.h"
#include "zone_sampling.h"
#include "accepted.h"
#include "fstream"
#include "zone_math.h"
#include "zone_policy.h"
#include "fixed_sewing_frame.h"
#include "startup.h"

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <cstdlib>
#include <cstring>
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


// Native convention is weight * conj(C) * transpose(C). Form the upper
// triangle of its conjugate, then mirror with no second matrix product.
void occupied_density(int n,int bands,double w,const Scalar* cols,Scalar* out){
    const double zero=0.;
    zherk_("U","N",&n,&bands,&w,cols,&n,&zero,out,&n);
    for(int j=0;j<n;++j){
        for(int i=0;i<j;++i){
            const Scalar a=out[i+j*n];
            out[j+i*n]=a;
            out[i+j*n]=std::conj(a);
        }
    }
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

// Operators are already folded at the Hamiltonian's own propagation or
// arrival phase. Both CN Hamiltonians use the stage frame but different
// electric connections. Band energy uses physical arrival H, without a connection.
void prepare_fixed_frame(DenseKWorkspace& point, const FixedSewingStep& frame)
{
    const int n = point.n;
    const int area = n * n;
    Scalar* stage_h = point.input.data();
    Scalar* stage_s = stage_h + area;
    Scalar* end_h = stage_s + area;
    Scalar* end_s = end_h + area;
    Scalar* old_h = end_s + area;
    Scalar* old_s = old_h + area;
    Scalar* left = old_s + area;
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const int index = i + j * n;
            const Scalar u = std::conj(frame.propagation_phases[i]) * frame.propagation_phases[j];
            const Scalar v = std::conj(frame.endpoint_phases[i]) * frame.endpoint_phases[j];
            stage_s[index] *= u;
            old_s[index] *= u;
            stage_h[index] = u * stage_h[index] - stage_s[index] * frame.connection_ry[j];
            old_h[index] = u * old_h[index] - old_s[index] * frame.history_connection_ry[j];
            end_s[index] *= v;
            end_h[index] *= v;
        }
    }
    for (int j = 0; j < point.bands; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            left[i + j * n] *= std::conj(frame.initial_phases[i]);
        }
    }
}

bool finite_point(const DenseKWorkspace& point, const double* energy)
{
    for (int j = 0; j < point.bands; ++j)
    {
        if (!std::isfinite(energy[j]))
        {
            return false;
        }
    }
    for (const Scalar& c : point.result)
    {
        if (!std::isfinite(c.real()) || !std::isfinite(c.imag()))
        {
            return false;
        }
    }
    return true;
}

// Each folded tile has the maximum exchange width. Restrict the CN solve,
// endpoint Gram, weighted Lowdin rotation and energy to the physical prefix.
void solve_weighted_point(DenseKWorkspace& tile, const Scalar* left, double dt_au,
                          const std::vector<double>& weights, const DenseInterval* fixed,
                          Scalar* coefficients, double* energy)
{
    const int n = tile.n;
    const int b = static_cast<int>(weights.size());
    const std::size_t count = std::size_t(n) * b;
    tile.propagate_weighted(dt_au, energy, left, weights, fixed);
    std::fill(tile.result.begin() + count, tile.result.end(), Scalar{});
    std::fill(energy + b, energy + tile.bands, 0.0);
    if (!finite_point(tile, energy))
    {
        throw std::runtime_error("Nonfinite weighted zone point");
    }
    std::copy(tile.result.begin(), tile.result.end(), coefficients);

    // Same orientation and physical weights as the host DMK and dmk_channel.
    // The first tile matrix is the input to the ordinary real-space backfold.
    for (int j = 0; j < b; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const std::size_t index = std::size_t(j) * n + i;
            tile.tmp[index] = weights[j] * std::conj(tile.result[index]);
        }
    }
    const Scalar one(1.0);
    const Scalar zero(0.0);
    BlasConnector::gemm_cm('N', 'T', n, n, b, one, tile.tmp.data(), n,
                           tile.result.data(), n, zero, tile.input.data(), n);
}

void pauli(const ZoneMap& map, const ZoneBlocks& raw, std::vector<double>& result)
{
    // y = Im(up,down) - Im(down,up) in the conjugated-first convention.
    result.resize(raw.size());
    const int pairs = static_cast<int>(map.pairs().size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(raw.size() >= 65536 && pairs > 1)
#endif
    for (int pair = 0; pair < pairs; ++pair)
    {
        const auto& block = map.pairs()[pair];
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
                   bool series, bool planes, ZoneBlocks* workspace)
    : shape_(shape), graphs_(graphs), fields_(fields), use_series_(series),
      arena_(graphs.density.kind() == ZoneBasis::Scalar
             && zone_policy::selected(std::getenv("ABACUS_RT_WORK"), "arena", zone_policy::automatic()))
{
    const int n = shape_.n;
    if (n <= 0 || n > std::numeric_limits<int>::max() / 7 / n
        || shape_.occupied <= 0 || shape_.occupied > n
        || (shape_.band_weights.empty() && shape_.weights.size() != shape_.points.size())
        || !std::isfinite(shape_.dt_au) || shape_.dt_au <= 0)
    {
        throw std::invalid_argument("Zone dimensions or time step");
    }
    if (!shape_.band_weights.empty())
    {
        if (series || planes || fields_.frame || shape_.band_weights.size() != shape_.points.size()
            || graphs_.h.kind() != ZoneBasis::Scalar || graphs_.s.kind() != ZoneBasis::Scalar
            || graphs_.old_h.kind() != ZoneBasis::Scalar || graphs_.old_s.kind() != ZoneBasis::Scalar
            || graphs_.density.kind() != ZoneBasis::Scalar)
        {
            throw std::invalid_argument("Weighted zone requires ordinary scalar full folding");
        }
        for (const auto& prefix : shape_.band_weights)
        {
            if (prefix.empty() || prefix.size() > static_cast<std::size_t>(shape_.occupied))
            {
                throw std::invalid_argument("Invalid zone occupied prefix");
            }
            for (double value : prefix)
            {
                if (!std::isfinite(value) || value <= 0.0)
                {
                    throw std::invalid_argument("Invalid zone band weight");
                }
            }
        }
    }
    if (fields_.frame)
    {
        const FixedSewingStep& f = *fields_.frame;
        const std::size_t size = n;
        if (f.initial_phases.size() != size || f.propagation_phases.size() != size
            || f.endpoint_phases.size() != size || f.connection_ry.size() != size
            || f.history_connection_ry.size() != size)
        {
            throw std::invalid_argument("Fixed frame does not span the zone basis");
        }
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
        plane_ = ZonePlane::create(n, graphs_.h, shape_.points, threads_, workspace);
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
    // The Bloch factor depends only on k and the lattice translation.
    // Share it across atom pairs and the seven folds of this interval. The
    // field factor still uses the appropriate time and image convention.
    std::map<std::array<int, 3>, ZoneBlocks> bloch;
    const auto phases = [&](const ZoneMap& graph, const ZoneVector& field, bool old, Table& table)
    {
        table.pairs.reserve(graph.pairs().size());
        for (const auto& block : graph.pairs())
        {
            const std::size_t nr = block.images.size();
            table.pairs.emplace_back(nr * shape_.points.size());
            ZoneBlocks& z = table.pairs.back();
            for (std::size_t r = 0; r < nr; ++r)
            {
                const ZoneImage& image = block.images[r];
                auto& row = bloch[{{image.x, image.y, image.z}}];
                if (row.empty())
                {
                    const ZoneVector shift(image.x, image.y, image.z);
                    row.reserve(shape_.points.size());
                    for (const auto& point : shape_.points)
                    {
                        const double arg = (point * shift) * ModuleBase::TWO_PI;
                        double sn = 0.0;
                        double cs = 0.0;
                        ModuleBase::libm::sincos(arg, &sn, &cs);
                        row.emplace_back(cs, sn);
                    }
                }
                const Scalar phase = field_factor(image, field, fields_, old);
                for (std::size_t k = 0; k < row.size(); ++k) { z[k * nr + r] = row[k] * phase; }
            }
        }
    };
    phases(graphs_.h, fields_.stage, false, stage_h_);
    phases(graphs_.s, fields_.stage, false, stage_s_);
    phases(graphs_.h, fields_.arrival, false, arrival_h_);
    phases(graphs_.s, fields_.arrival, false, arrival_s_);
    phases(graphs_.old_h, fields_.stage, true, left_h_);
    phases(graphs_.old_s, fields_.stage, true, left_s_);
    phases(graphs_.density, fields_.arrival, false, density_);
}

void ZoneMath::set_connection(ZoneBlocks values)
{
    if (fields_.frame || !interval_.empty() || values.size() != static_cast<std::size_t>(graphs_.s.size()))
    {
        throw std::invalid_argument("Invalid moving-basis interval");
    }
    connection_ = std::move(values);
}

void ZoneMath::set_midpoint_connection(const ZoneMap& support, ZoneBlocks values)
{
    if (fields_.frame || !interval_.empty() || !connection_.empty() || midpoint_graph_
        || support.kind() != graphs_.s.kind() || values.size() != static_cast<std::size_t>(support.size()))
    {
        throw std::invalid_argument("Invalid midpoint connection");
    }
    // Only a changed support needs its own stage table. Keep the arrival
    // metric, physical Hamiltonian and their optimized transforms intact.
    midpoint_graph_.reset(new ZoneMap(support));
    const std::size_t width = std::min<std::size_t>(tile_width, shape_.points.size());
    std::size_t capacity = 0;
    for (const auto& pair : support.pairs())
    {
        const std::size_t nr = pair.images.size();
        const std::size_t area = std::size_t(pair.rows) * pair.cols;
        capacity = std::max(capacity, area * std::max(nr, width));
        midpoint_phase_.pairs.emplace_back(nr * shape_.points.size());
        auto& phases = midpoint_phase_.pairs.back();
        for (std::size_t r = 0; r < nr; ++r)
        {
            const auto& image = pair.images[r];
            const ZoneVector shift(image.x, image.y, image.z);
            const Scalar gauge = field_factor(image, fields_.stage, fields_, false);
            for (std::size_t k = 0; k < shape_.points.size(); ++k)
            {
                const double angle = (shape_.points[k] * shift) * ModuleBase::TWO_PI;
                phases[k * nr + r] = std::polar(1.0, angle) * gauge;
            }
        }
    }
    for (auto& work : scratch_)
    {
        if (work.output.size() < capacity) { work.output.resize(capacity); }
    }
    connection_ = std::move(values);
}

void ZoneMath::fold_metrics(const ZoneBlocks& s, const ZoneBlocks& old_h, const ZoneBlocks& old_s)
{
    const Fold metrics[] = {{graphs_.s, stage_s_, s, 1},
                            {graphs_.s, arrival_s_, s, 3},
                            {graphs_.old_h, left_h_, old_h, 4},
                            {graphs_.old_s, left_s_, old_s, 5}};
    fold_batch(metrics, nullptr, false);

    // CN adds 2P to the completed private left slot. The midpoint can
    // have a different support, so this is a separate dependent pass.
    if (!connection_.empty())
    {
        const auto& support = midpoint_graph_ ? *midpoint_graph_ : graphs_.s;
        const auto& phases = midpoint_graph_ ? midpoint_phase_ : stage_s_;
        const Fold motion[] = {{support, phases, connection_, 4}};
        fold_batch(motion, nullptr, true);
    }
}

// The same k owners can have fewer atom pairs than worker threads.
// Pool independent operators and time levels before assigning pairs.
// Each (slot, pair) has a disjoint destination, including the last k tile.
template<std::size_t N>
void ZoneMath::fold_batch(const Fold (&jobs)[N], const int* ids, bool add)
{
    std::size_t cuts[N+1] = {};
    for (std::size_t i = 0; i < N; ++i)
    {
        const auto& job = jobs[i];
        if (job.values.size() != static_cast<std::size_t>(job.graph.size()))
        {
            throw std::invalid_argument("Zone real-space operator size");
        }
        cuts[i+1] = cuts[i] + job.graph.pairs().size();
    }
    const int clear = add ? 0 : count_ * static_cast<int>(N);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads_)
#endif
    {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int idx = 0; idx < clear; ++idx)
        {
            const int slot = jobs[idx / count_].slot;
            std::fill_n(points_[idx % count_].input.data() + square_ * slot, square_, Scalar{});
        }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::size_t idx = 0; idx < cuts[N]; ++idx)
        {
            std::size_t op = 0;
            while (idx >= cuts[op+1]) { ++op; }
            const auto& job = jobs[op];
            const auto t = idx - cuts[op];
            const ZonePair& p = job.graph.pairs()[t];
            const int area = p.rows * p.cols;
            const int nr = static_cast<int>(p.images.size());
            const Scalar* x = job.values.data() + p.offset;
            const auto& phases = job.phases.pairs[t];
            const Scalar* z = phases.data() + std::size_t(start_) * nr;
            ZoneBlocks sub;
            if (ids)
            {
                sub.resize(std::size_t(nr)*count_);
                for (int v = 0; v < count_; ++v)
                {
                    std::copy_n(phases.data()+std::size_t(ids[v])*nr, nr, sub.data()+std::size_t(v)*nr);
                }
                z = sub.data();
            }
            Scalar* y = scratch_[worker_index()].output.data();
            multiply(area, count_, nr, x, z, y, false);
            for (int k = 0; k < count_; ++k)
            {
                Scalar* dst = points_[k].input.data() + job.slot * square_ + p.col * shape_.n + p.row;
                const Scalar* src = y + std::size_t(k) * area;
                for (int j = 0; j < p.cols; ++j)
                {
                    for (int i = 0; i < p.rows; ++i)
                    {
                        Scalar& value = dst[j * shape_.n + i];
                        if (add) { value += 2.0 * src[i * p.cols + j]; }
                        else { value = src[i * p.cols + j]; }
                    }
                }
            }
        }
    }
}

// The first solve consumed the stage Hamiltonian. Refold just this k from
// the current real-space operator without touching any neighbouring plane slot.
double ZoneMath::retry_point(int local, const ZoneBlocks& current_h, DenseKWorkspace& point, double* energy) const
{
    const int n = shape_.n;
    DenseKWorkspace backup(n, shape_.occupied);
    const auto& pairs = graphs_.h.pairs();
    for (std::size_t t = 0; t < pairs.size(); ++t)
    {
        const ZonePair& p = pairs[t];
        const int area = p.rows * p.cols;
        const std::size_t nr = p.images.size();
        const std::size_t start = std::size_t(local) * nr;
        for (std::size_t r = 0; r < nr; ++r)
        {
            const Scalar* source = current_h.data() + p.offset + r * area;
            const Scalar stage = stage_h_.pairs[t][start + r];
            const Scalar arrival = arrival_h_.pairs[t][start + r];
            for (int i = 0; i < p.rows; ++i)
            {
                for (int j = 0; j < p.cols; ++j)
                {
                    const int dst = p.row + i + (p.col + j) * n;
                    const Scalar value = source[i * p.cols + j];
                    backup.input[dst] += stage * value;
                    backup.input[2 * square_ + dst] += arrival * value;
                }
            }
        }
    }
    // Expand both overlaps and take the spectral Lowdin path for this point.
    const Scalar* left = left_.data() + std::size_t(local) * columns_;
    backup.propagate_interval(shape_.dt_au, energy, left, interval_[local]);
    if (!finite_point(backup, energy))
    {
        throw std::runtime_error("Nonfinite zone point after spectral retry");
    }
    // The retry replaces the original candidate in the reported pre-Lowdin norm.
    double defect_squared = 0.0;
    for (int j = 0; j < backup.bands; ++j)
    {
        backup.gram[j * (backup.bands + 1)] -= 1.0;
    }
    for (const Scalar& deviation : backup.gram)
    {
        defect_squared += std::norm(deviation);
    }
    point.result.swap(backup.result);
    return defect_squared;
}

void ZoneMath::solve(const ZoneBlocks& previous, ZoneTrial& out, const ZoneBlocks* current_h,
                     bool form_density)
{
    const bool reuse = current_h != nullptr;
    int recovered[tile_width] = {};
    const bool paired_here=reuse && plane_ && plane_->paired() && startup::same(graphs_.h,graphs_.density);
    std::vector<std::exception_ptr> errors(tile_width);
    std::vector<MetricResult> metrics(tile_width);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
    for (int k = 0; k < count_; ++k)
    {
        run_k_task(errors[k], [&] {
            const int local = start_ + k;
            const std::size_t start = std::size_t(local) * columns_;
            DenseKWorkspace& point = points_[k];
            const Scalar* input = previous.data() + start;
            double* energy = out.energies.data() + std::size_t(local) * shape_.occupied;
            if (!shape_.band_weights.empty())
            {
                Scalar* dest = out.coefficients.data() + start;
                const auto* fixed = reuse ? &interval_[local] : nullptr;
                solve_weighted_point(point, input, shape_.dt_au, shape_.band_weights[local], fixed, dest, energy);
                return;
            }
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
                if (fields_.frame)
                {
                    prepare_fixed_frame(point, *fields_.frame);
                }
                point.propagate(shape_.dt_au, energy);
                if (fields_.frame)
                {
                    const auto to_physical = SewingFrameDirection::ToPhysical;
                    fixed_sewing_frame_coefficients(fields_.frame->endpoint_phases, shape_.occupied,
                                                    to_physical, point.result);
                }
            }
            // Check the candidate before HERK reuses its stage slot for density.
            if (!finite_point(point, energy))
            {
                if (!reuse || (!use_series_ && !plane_))
                {
                    throw std::runtime_error("Nonfinite zone point");
                }
                metrics[k].defect_squared = retry_point(local, *current_h, point, energy);
                metrics[k].used = false;
                recovered[k] = 1;
            }
            Scalar* dest = out.coefficients.data() + start;
            std::copy_n(point.result.data(), columns_, dest);
            if (!form_density)
            {
                return;
            }
            const double weight = shape_.weights[local];
            if(paired_here){
                auto* uv=plane_->stage(local);
                const double zero=0.;
                const int n=shape_.n,b=shape_.occupied;
                zherk_("U","N",&n,&b,&weight,dest,&n,&zero,uv,&n);
                for(int j=0;j<n;++j)for(int i=0;i<j;++i)uv[j+i*n]=std::conj(uv[i+j*n]);
            }else
            occupied_density(shape_.n,shape_.occupied,weight,dest,point.input.data());
        });
    }
    for (int k = 0; k < count_; ++k)
    {
        out.recovered_k += recovered[k];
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

// Re(D z) = [Re D, Im D] [Re z, -Im z]^T. Each pair writes disjoint
// images. Pack once in the existing complex tile, including a short tail.
void ZoneMath::real_density(const ZonePair& p, const ZoneScalar* z, Buffer& work, double* result) const
{
    const int area = p.rows * p.cols;
    const int nr = static_cast<int>(p.images.size());
    double* a = reinterpret_cast<double*>(work.packed.data());
    double* b = work.phase.data();
    for (int k = 0; k < count_; ++k)
    {
        const Scalar* d = points_[k].input.data() + p.col * shape_.n + p.row;
        for (int i = 0; i < p.rows; ++i)
        {
            for (int j = 0; j < p.cols; ++j)
            {
                const Scalar value = d[i + j * shape_.n];
                const int at = k * area + i * p.cols + j;
                a[at] = value.real();
                a[at + count_ * area] = value.imag();
            }
        }
        for (int r = 0; r < nr; ++r)
        {
            const int at = k * nr + r;
            b[at] = z[at].real();
            b[at + count_ * nr] = -z[at].imag();
        }
    }
    const double beta = start_ == 0 ? 0.0 : 1.0;
    const int columns = 2 * count_;
    BlasConnector::gemm_cm('N', 'T', area, nr, columns, 1.0, a, area, b, nr, beta, result, area);
}

void ZoneMath::add_density(ZoneBlocks& total, const int* ids, double* scalar)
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
        if (scalar && !ids && !work.phase.empty())
        {
            const auto* phase = density_.pairs[t].data() + std::size_t(start_) * nr;
            real_density(p, phase, work, scalar + p.offset);
            continue;
        }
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
        ZoneBlocks sub;
        if(ids) {
            sub.resize(nr*count_);
            for(int v=0;v<count_;++v)
                std::copy_n(density_.pairs[t].data()+std::size_t(ids[v])*nr,nr,sub.data()+v*nr);
            z=sub.data();
        }
        multiply(area, nr, count_, work.packed.data(), z, work.output.data(), true);
        // Each pair owns disjoint image blocks. Keep the same complex
        // product and k tile order, but accumulate only the requested part.
        const int length = area * nr;
        if (!scalar)
        {
            for (int i = 0; i < length; ++i)
            {
                total[p.offset + i] += work.output[i];
            }
        }
        else if (start_ == 0)
        {
            for (int i = 0; i < length; ++i)
            {
                scalar[p.offset + i] = 0.0 + work.output[i].real();
            }
        }
        else
        {
            for (int i = 0; i < length; ++i)
            {
                scalar[p.offset + i] += work.output[i].real();
            }
        }
    }
}

void ZoneMath::probe(const ZoneBlocks& h, const ZoneBlocks& anchor, const zone_sampling::Sample& sample,
                     std::vector<double>& out)
{
    const int nk = static_cast<int>(shape_.points.size());
    if (anchor.size() != left_.size() || static_cast<int>(interval_.size()) != nk)
    {
        throw std::logic_error("Trial response requires the full anchor on this k owner");
    }
    const auto pick = sample.local(shape_.first_k, nk);
    const int selected = static_cast<int>(pick.size());
    ZoneBlocks total(graphs_.density.size());
    for (start_ = 0; start_ < selected; start_ += count_)
    {
        count_ = std::min(tile_width, selected - start_);
        const int* ids=pick.data()+start_;
        const Fold probe[] = {{graphs_.h, stage_h_, h, 0}};
        fold_batch(probe, ids, false);

        std::vector<std::exception_ptr> errors(tile_width);
#pragma omp parallel for schedule(static) num_threads(threads_)
        for(int k=0;k<count_;++k)
        {
            run_k_task(errors[k], [&] {
                const int l=ids[k];
                auto& p=points_[k];
                const auto off=std::size_t(l)*columns_;

                const TrialHamiltonian now{p.input.data(),nullptr};
                MetricResult report;
                p.propagate_interval(shape_.dt_au,nullptr,left_.data()+off,interval_[l],now,&report);
                auto d=[&](const ZoneScalar* c,ZoneScalar* dest) {
                    const double weight = sample.stride * shape_.weights[l];
                    occupied_density(shape_.n, shape_.occupied, weight, c, dest);
                };
                d(p.result.data(),p.input.data());
                d(anchor.data()+off,p.input.data()+square_);
                for(int i=0;i<square_;++i) p.input[i]-=p.input[i+square_];
            });
        }
        for(int k=0;k<count_;++k) if(errors[k]) std::rethrow_exception(errors[k]);
        add_density(total, ids, nullptr);
    }
    pauli(graphs_.density,total,out);
}

void ZoneMath::bind_interval(const ZoneBlocks& s, const ZoneBlocks& old_h, const ZoneBlocks& old_s,
                             ZoneBlocks previous, bool fixed_right)
{
    const int nk = static_cast<int>(shape_.points.size());
    if (fields_.frame || (fixed_right && !shape_.band_weights.empty())
        || previous.size() != std::size_t(nk) * columns_ || !interval_.empty())
    {
        throw std::invalid_argument("Invalid or repeated zone interval");
    }
    if (fixed_right && direct_scalar())
    {
        std::size_t images = 0;
        for (const auto& p : graphs_.density.pairs()) { images = std::max(images, p.images.size()); }
        const std::size_t length = 2 * images * std::min(tile_width, nk);
        for (auto& work : scratch_) { work.phase.resize(length); }
    }
    std::vector<DenseInterval> prepared(nk);
    if (!midpoint_graph_ && graphs_.s.kind() == ZoneBasis::Spinor && !fixed_right
        && startup::bind(connection_, shape_, graphs_, s, old_s, old_h, stage_s_.pairs, arrival_s_.pairs,
                         left_s_.pairs, left_h_.pairs, plane_.get(), threads_, prepared))
    {
        interval_.swap(prepared);
        left_.swap(previous);
        return;
    }
    for (start_ = 0; start_ < nk; start_ += count_)
    {
        count_ = std::min(tile_width, nk - start_);
        fold_metrics(s, old_h, old_s);
        std::vector<std::exception_ptr> errors(tile_width);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
        for (int k = 0; k < count_; ++k)
        {
            const int local = start_ + k;
            run_k_task(errors[k], [&] {
                const auto* c = previous.data() + std::size_t(local) * columns_;
                points_[k].prepare_interval(c, fixed_right, prepared[local]);
            });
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
    sweep(op.h, &op, previous, out, true);
}

void ZoneMath::propose_representatives(const ZoneOperators& op, const ZoneBlocks& previous, ZoneTrial& out)
{
    if (!fields_.frame)
    {
        throw std::logic_error("Representative propagation requires a fixed sewing frame");
    }
    sweep(op.h, &op, previous, out, false);
}

void ZoneMath::propose_interval(const ZoneBlocks& h, ZoneTrial& out)
{
    if (interval_.size() != shape_.points.size())
    {
        throw std::logic_error("Missing zone interval");
    }
    sweep(h, nullptr, left_, out, true);
}

void ZoneMath::sweep(const ZoneBlocks& h, const ZoneOperators* full, const ZoneBlocks& previous,
                     ZoneTrial& out, bool form_density)
{
    if (!shape_.band_weights.empty() && !form_density)
    {
        throw std::logic_error("Weighted zone requires density feedback");
    }
    const ZoneBlocks* current_h = full ? nullptr : &h;
    const int nk = static_cast<int>(shape_.points.size());
    if (previous.size() != std::size_t(nk) * columns_)
    {
        throw std::invalid_argument("Zone left coefficient size");
    }
    out.coefficients.resize(previous.size());
    out.energies.resize(std::size_t(nk) * shape_.occupied);
    const std::size_t size = form_density ? graphs_.density.size() : 0;
    const bool arena = form_density && arena_;

    out.plane_points = plane_ && !full ? plane_->size() : 0;
    // Plane transforms still need a complex workspace. Empty owners
    // must explicitly contribute zeros, including after a previous call.
    const bool direct_real = arena && !out.plane_points && nk > 0 && size > 0;
    double* scalar = nullptr;
    if (direct_real)
    {
        out.pauli.resize(size);
        scalar = out.pauli.data();
    }
    const bool shared_workspace = arena && !direct_real;
    const std::size_t shared_slot = threads_;
    if (shared_workspace && scratch_.size() == shared_slot)
    {
        scratch_.emplace_back();
    }
    const std::size_t transient = arena ? 0 : size;
    ZoneBlocks temporary(transient);
    ZoneBlocks& total = shared_workspace ? scratch_[shared_slot].output : temporary;
    if (shared_workspace)
    {
        if (total.size() != size)
        {
            total.assign(size, Scalar{});
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
            for (std::size_t i = 0; i < size; ++i)
            {
                total[i] = Scalar{};
            }
        }
    }
    out.series_hits = 0;
    out.recovered_k = 0;
    out.max_defect_squared = 0.0;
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
            const Fold current[] = {{graphs_.h, stage_h_, h, 0}, {graphs_.h, arrival_h_, h, 2}};
            fold_batch(current, nullptr, false);
        }
        if (full)
        {
            fold_metrics(full->s, full->old_h, full->old_s);
        }
        solve(previous, out, current_h, form_density);
        if (!form_density)
        {
            continue;
        }
        if(out.plane_points && plane_->paired() && startup::same(graphs_.h,graphs_.density)){
            const int tail=start_+count_;
            if(tail%out.plane_points==0)plane_->density(tail-out.plane_points,total,density_.pairs,tail==nk);
        }
        else
        {
            add_density(total, nullptr, scalar);
        }
    }
    if (direct_real)
    {
        return;
    }
    if (!form_density)
    {
        out.pauli.clear();
        return;
    }
    if (graphs_.density.kind() == ZoneBasis::Scalar)
    {
        // Each collinear spin has its own real D(R). Weights already include
        // any scalar spin degeneracy. The occupied density is conjugated first.
        out.pauli.resize(total.size());
#ifdef _OPENMP
        if (arena)
        {
#pragma omp parallel for schedule(static) num_threads(threads_)
            for (std::size_t j = 0; j < size; ++j)
            {
                out.pauli[j] = total[j].real();
            }
            return;
        }
#endif
        for (std::size_t j = 0; j < total.size(); ++j)
        {
            out.pauli[j] = total[j].real();
        }
        return;
    }
    pauli(graphs_.density, total, out.pauli);

    if (out.keep_density) { out.density.swap(total); }
}
// The recovery regression calls this specialization from another translation unit.
template void ZoneMath::fold_batch<2>(const Fold (&)[2], const int*, bool);
} // namespace module_rt
