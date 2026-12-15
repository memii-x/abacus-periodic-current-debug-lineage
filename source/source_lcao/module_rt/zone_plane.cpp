#include "zone_plane.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#ifdef __FFTW3
#include <fftw3.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace module_rt
{
namespace
{
constexpr int width = 128;

int period(double step, int limit)
{
    const double fraction = step - std::floor(step);
    if (!(fraction > 0))
    {
        return 0;
    }
    const double length = std::round(1.0 / fraction);
    if (length < 2 || length > limit)
    {
        return 0;
    }
    return static_cast<int>(length);
}

bool fits(double delta)
{
    return std::abs(delta - std::round(delta)) <= 1.e-14;
}

bool rectangular(const std::vector<ZoneVector>& points, int& nx, int& ny)
{
    const int count = static_cast<int>(points.size());
    if (count < 4)
    {
        return false;
    }
    nx = period(points[1].x - points[0].x, count / 2);
    if (!nx)
    {
        return false;
    }
    ny = period(points[nx].y - points[0].y, count / nx);
    if (!ny || count % (nx * ny))
    {
        return false;
    }
    for (int k = 0; k < count; ++k)
    {
        const auto& base = points[k - k % (nx * ny)];
        const auto diff = points[k] - base;
        if (!fits(diff.x - double(k % nx) / nx) || !fits(diff.y - double((k / nx) % ny) / ny)
            || !fits(diff.z))
        {
            return false;
        }
    }
    return true;
}

int residue(int x, int n)
{
    const int r = x % n;
    return r < 0 ? r + n : r;
}

struct Tile
{
    int pair;
    int offset;
};
} // namespace

struct ZonePlane::Data
{
    int plane = 0;
    int n = 0;
    std::size_t square = 0;
    const ZoneMap* graph = nullptr;
    Values dense;
    std::vector<std::vector<int>> bins;
    std::vector<Tile> tiles;
    std::vector<Values> workers;
#ifdef __FFTW3
    std::vector<fftw_plan> plans;

    ~Data()
    {
        for (auto plan : plans)
        {
            fftw_destroy_plan(plan);
        }
    }
#endif
};

ZonePlane::ZonePlane() = default;
ZonePlane::~ZonePlane() = default;

std::unique_ptr<ZonePlane> ZonePlane::create(int n, const ZoneMap& h,
                                            const std::vector<ZoneVector>& points, int threads)
{
#ifdef __FFTW3
    int nx = 0;
    int ny = 0;
    if (!rectangular(points, nx, ny))
    {
        return {};
    }
    std::unique_ptr<ZonePlane> out(new ZonePlane);
    out->data_.reset(new Data);
    auto& d = *out->data_;
    d.plane = nx * ny;
    d.n = n;
    d.square = std::size_t(n) * n;
    d.graph = &h;
    d.dense.resize(2 * d.square * d.plane);
    int dims[] = {ny, nx};
    d.workers.resize(threads);
    d.plans.reserve(threads);
    // Plans are made outside the worker region. Leave the host's FFTW settings alone.
    for (auto& work : d.workers)
    {
        work.resize(std::size_t(width) * d.plane);
        auto* raw = reinterpret_cast<fftw_complex*>(work.data());
        auto plan = fftw_plan_many_dft(2, dims, width, raw, nullptr, width, 1, raw, nullptr,
                                       width, 1, FFTW_BACKWARD, FFTW_ESTIMATE);
        if (!plan)
        {
            return {};
        }
        d.plans.push_back(plan);
    }
    d.bins.resize(h.pairs().size());
    for (std::size_t t = 0; t < h.pairs().size(); ++t)
    {
        const auto& pair = h.pairs()[t];
        for (const auto& image : pair.images)
        {
            const int bin = residue(image.x, nx) + nx * residue(image.y, ny);
            d.bins[t].push_back(bin);
        }
        const int count = pair.rows * pair.cols;
        for (int offset = 0; offset < count; offset += width)
        {
            d.tiles.push_back({static_cast<int>(t), offset});
        }
    }
    return out;
#else
    return {};
#endif
}

int ZonePlane::size() const
{
    return data_->plane;
}

ZoneScalar* ZonePlane::stage(int local)
{
    return data_->dense.data() + 2 * data_->square * (local % data_->plane);
}

const ZoneScalar* ZonePlane::arrival(int local) const
{
    return data_->dense.data() + data_->square * (2 * (local % data_->plane) + 1);
}

void ZonePlane::fold(int start, const Values& h, const std::vector<Values>& stage,
                     const std::vector<Values>& arrival)
{
#ifdef __FFTW3
    auto& d = *data_;
    if (h.size() != static_cast<std::size_t>(d.graph->size()))
    {
        throw std::invalid_argument("Zone plane Hamiltonian size");
    }
    const int jobs = static_cast<int>(d.tiles.size());
    const int threads = static_cast<int>(d.workers.size());
    std::fill(d.dense.begin(), d.dense.end(), ZoneScalar{});
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 2) num_threads(threads)
#endif
    for (int job = 0; job < jobs; ++job)
    {
        int id = 0;
#ifdef _OPENMP
        id = omp_get_thread_num();
#endif
        auto& work = d.workers[id];
        const int t = d.tiles[job].pair;
        const int off = d.tiles[job].offset;
        const auto& p = d.graph->pairs()[t];
        const int area = p.rows * p.cols;
        const int count = std::min(width, area - off);
        const int images = static_cast<int>(p.images.size());
        int index[width];
        for (int i = 0; i < count; ++i)
        {
            index[i] = (p.col + (off + i) % p.cols) * d.n + p.row + (off + i) / p.cols;
        }
        for (int field = 0; field < 2; ++field)
        {
            std::fill(work.begin(), work.end(), ZoneScalar{});
            const auto& table = field == 0 ? stage[t] : arrival[t];
            // Keep the full R in both phases, including the plane origin.
            // Only the remaining in-plane Fourier factor is periodic in R.
            const auto* phase = table.data() + std::size_t(start) * images;
            for (int r = 0; r < images; ++r)
            {
                const auto* src = h.data() + p.offset + r * area + off;
                auto* dst = work.data() + std::size_t(d.bins[t][r]) * width;
                for (int i = 0; i < count; ++i)
                {
                    dst[i] += src[i] * phase[r];
                }
            }
            fftw_execute(d.plans[id]);
            for (int k = 0; k < d.plane; ++k)
            {
                auto* dst = d.dense.data() + (2 * k + field) * d.square;
                const auto* src = work.data() + std::size_t(k) * width;
                for (int i = 0; i < count; ++i)
                {
                    dst[index[i]] = src[i];
                }
            }
        }
    }
#endif
}
} // namespace module_rt
