#include "zone_plane.h"
#include "startup.h"
#include "source_base/module_external/blas_connector.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "source_base/spatial_kernel_scope.h"
#include <cstdlib>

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
    bool borrowed = false;
    std::vector<std::vector<int>> other;
    bool complete=false,paired=false;
    std::vector<std::vector<int>> bins;
    std::vector<Tile> tiles;
    std::vector<Values> workers;
#ifdef __FFTW3
    std::vector<fftw_plan> plans;
    bool four = false;

    // The four local residues are ordered (00,10,01,11). A length-two
    // transform has only real signs, for both directions. The per-image
    // factors outside this routine still carry the complete plane origin
    // and the respective stage or endpoint field.
    void transform(int worker, int count)
    {
        if (!four)
        {
            fftw_execute(plans[worker]);
            return;
        }
        auto* w = workers[worker].data();
        for (int i = 0; i < count; ++i)
        {
            const auto plus0 = w[i] + w[i + width];
            const auto minus0 = w[i] - w[i + width];
            const auto plus1 = w[i + 2 * width] + w[i + 3 * width];
            const auto minus1 = w[i + 2 * width] - w[i + 3 * width];
            w[i] = plus0 + plus1;
            w[i + width] = minus0 + minus1;
            w[i + 2 * width] = plus0 - plus1;
            w[i + 3 * width] = minus0 - minus1;
        }
    }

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
                                            const std::vector<ZoneVector>& points, int threads,
                                            Values* workspace)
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
    d.four = nx == 2 && ny == 2 && h.kind() == ZoneBasis::Scalar;
    // A dense plane holds one full matrix per residue. Sparse image lists
    // can cost less to sum directly. Keep the four-point sign transform.
    if (!d.four && h.kind() == ZoneBasis::Scalar && !std::getenv("ABACUS_RT_INTERVAL")
        && ModuleBase::SpatialKernelScope::enabled()
        && !ModuleBase::SpatialKernelScope::covers(h.size(), n, d.plane))
    {
        return {};
    }
    d.n = n;
    d.square = std::size_t(n) * n;
    d.graph = &h;
    int dims[] = {ny, nx};
    d.workers.resize(threads);
    d.plans.reserve(threads);
    // Plans are made outside the worker region. Leave the host's FFTW settings alone.
    for (auto& work : d.workers)
    {
        work.resize(std::size_t(width) * d.plane);
        if (d.four) { continue; }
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

    std::size_t populated=0;
    d.paired=true;
    d.other.resize(h.pairs().size());
    for(std::size_t t=0;t<h.pairs().size();++t){
        const auto& a=h.pairs()[t];
        populated+=a.rows*a.cols;
        if(a.row<=a.col)continue;
        for(const auto& b:h.pairs()){
            if(b.row!=a.col||b.col!=a.row||b.rows!=a.cols||b.cols!=a.rows)continue;
            for(auto v:a.images){
                for(int r=0;r<int(b.images.size());++r){
                    auto u=b.images[r];
                    if(u.x==-v.x&&u.y==-v.y&&u.z==-v.z){
                        d.other[t].push_back(b.offset+r*b.rows*b.cols);break;
                    }
                }
            }
        }
        if(d.other[t].size()!=a.images.size())d.paired=false;
    }
    d.complete=populated==d.square;

    // Build all plans and index maps before taking ownership. A failed
    // plane plan leaves the caller's ordinary staging area untouched.
    const auto required = 2 * d.square * d.plane;
    // The source vector is not referenced after the swap. Never retain
    // a larger allocation than the caller had already reserved.
    d.borrowed = workspace && workspace->size() >= required;
    if (d.borrowed) { d.dense.swap(*workspace); }
    else { d.dense.resize(required); }
    return out;
#else
    return {};
#endif
}

void ZonePlane::release_to(Values& workspace)
{
    if (data_->borrowed)
    {
        data_->dense.swap(workspace);
        data_->borrowed = false;
    }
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
    if (!d.complete) { std::fill_n(d.dense.begin(), 2 * d.square * d.plane, ZoneScalar{}); }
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
        for (int field = 0; field < (&stage==&arrival?1:2); ++field)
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
            d.transform(id, count);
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

void ZonePlane::density(int start,Values& out,const std::vector<Values>& phase,bool last){
#ifdef __FFTW3
    auto& d=*data_;
    const int jobs=d.tiles.size(),threads=d.workers.size();
    if(out.size()!=std::size_t(d.graph->size())||!d.paired)throw std::invalid_argument("unaligned paired density");
#pragma omp parallel for schedule(dynamic,2) num_threads(threads)
    for(int z=0;z<jobs;z++){
        const int t=d.tiles[z].pair,off=d.tiles[z].offset;
        const auto& a=d.graph->pairs()[t];
        if(a.row>a.col)continue;
        int id = 0;
#ifdef _OPENMP
        id = omp_get_thread_num();
#endif
        const int nr = a.images.size();
        const int area=a.cols*a.rows,count=std::min(width,area-off);
        auto& work=d.workers[id];
        // Physical P is column-major. The native D_ij=conj(C_i) C_j
        // is exactly the same memory interpreted as row-major.
        for(int k=0;k<d.plane;++k){
            const auto* src=stage(k)+a.row*d.n+a.col;
            auto* dst=work.data()+k*width;
            int copied=0;
            while(copied<count){
                const int h=off+copied, row=h/a.cols,col=h%a.cols;
                const int length=std::min(a.cols-col,count-copied);
                std::copy_n(src+row*d.n+col,length,dst+copied);
                copied+=length;
            }
            std::fill(dst+count,dst+width,ZoneScalar{});
        }
        d.transform(id, count);
        const auto* factors=phase[t].data()+std::size_t(start)*nr;
        for(int r=0;r<nr;++r){
            const auto* src=work.data()+std::size_t(d.bins[t][r])*width;
            auto* dst=out.data()+a.offset+area*r+off;
            const auto w=factors[r];
            for(int i=0;i<count;++i)dst[i]+=src[i]*w;
        }
    }
    if(last){
#pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for(int t=0;t<int(d.graph->pairs().size());++t){
            const auto& a=d.graph->pairs()[t];
            if(a.row<=a.col)continue;
            for(int r=0;r<int(a.images.size());++r){
                const auto* src=out.data()+d.other[t][r];
                auto* dst=out.data()+a.offset+r*a.rows*a.cols;
                for(int i=0;i<a.rows;++i)for(int j=0;j<a.cols;++j)dst[i*a.cols+j]=std::conj(src[j*a.rows+i]);
            }
        }
    }
#endif
}
bool ZonePlane::paired()const{return data_->paired;}

namespace startup
{
bool same(const ZoneMap& left, const ZoneMap& right)
{
    if (left.size() != right.size() || left.pairs().size() != right.pairs().size()) { return false; }
    for (std::size_t j = 0; j < left.pairs().size(); ++j)
    {
        const auto& x = left.pairs()[j];
        const auto& y = right.pairs()[j];
        if (x.row != y.row || x.col != y.col || x.rows != y.rows || x.cols != y.cols
            || x.offset != y.offset || x.images.size() != y.images.size())
        {
            return false;
        }
        for (std::size_t t = 0; t < x.images.size(); ++t)
        {
            const auto& a = x.images[t];
            const auto& b = y.images[t];
            if (a.x != b.x || a.y != b.y || a.z != b.z) { return false; }
        }
    }
    return true;
}

namespace
{
// An exact decomposition is required for every entry. No cutoff is
// applied to a weak spin component of the metric or moving connection.
bool scalar_part(const ZoneMap& graph, const ZoneBlocks& in, ZoneBlocks& out, int threads)
{
    if (in.size() != std::size_t(graph.size()) || in.size() % 4) { return false; }
    out.resize(in.size() / 4);
    int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) reduction(| : failed) num_threads(threads) if(in.size() >= 65536)
#endif
    for (int t = 0; t < static_cast<int>(graph.pairs().size()); ++t)
    {
        const auto& p = graph.pairs()[t];
        if ((p.row | p.col | p.rows | p.cols) % 2 || p.offset % 4)
        {
            failed = 1;
            continue;
        }
        auto* dst = out.data() + p.offset / 4;
        const auto* src = in.data() + p.offset;
        for (int i = 0; i < p.rows * int(p.images.size()); i += 2)
        {
            const auto* row = src + i * p.cols;
            for (int j = 0; j < p.cols; j += 2)
            {
                failed |= row[j] != row[p.cols + j + 1] || row[j + 1] != ZoneScalar{} || row[p.cols + j] != ZoneScalar{};
                *dst++ = row[j];
            }
        }
    }
    return !failed;
}

enum class Target { Midpoint, Arrival, Connection };

// Fold one spin-independent operator. Its storage is row-major inside
// each image. The destination is column-major in the dense k workspace.
void fold_scalar(const ZoneMap& graph,
                 const ZoneBlocks& values,
                 const std::vector<ZoneBlocks>& phases,
                 int n,
                 int threads,
                 Target target,
                 std::vector<DenseInterval>& out)
{
    constexpr int batch = 32;
    const int nk = static_cast<int>(out.size());
    const int m = n / 2;
    const int count = static_cast<int>(graph.pairs().size());
    int largest = 0;
    for (const auto& pair : graph.pairs())
    {
        largest = std::max(largest, pair.rows / 2 * (pair.cols / 2));
    }
    const std::size_t span = std::size_t(largest) * std::min(batch, nk);
    ZoneBlocks work(span * threads);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
#endif
    for (int t = 0; t < count; ++t)
    {
        const auto& pair = graph.pairs()[t];
        const int rows = pair.rows / 2;
        const int cols = pair.cols / 2;
        const int area = rows * cols;
        const int images = static_cast<int>(pair.images.size());
        auto* panel = work.data();
#ifdef _OPENMP
        panel += std::size_t(omp_get_thread_num()) * span;
#endif
        for (int base = 0; base < nk; base += batch)
        {
            const int width = std::min(batch, nk - base);
            const auto* phase = phases[t].data() + std::size_t(base) * images;
            BlasConnector::gemm_cm('N', 'N', area, width, images, ZoneScalar(1),
                                   values.data() + pair.offset / 4, area, phase, images,
                                   ZoneScalar(0), panel, area);
            for (int k = 0; k < width; ++k)
            {
                auto& metric = out[base + k];
                const auto* value = panel + std::size_t(k) * area;
                if (target == Target::Connection)
                {
                    // CN averages the left and right H. Only the private
                    // left operand gets 2P. The endpoint H remains physical.
                    auto* dst = metric.h_left.data() + pair.col * n + pair.row;
                    for (int j = 0; j < cols; ++j)
                    {
                        for (int i = 0; i < rows; ++i)
                        {
                            const int index = 2 * (j*n + i);
                            const auto correction = 2.0 * value[i*cols + j];
                            dst[index] += correction;
                            dst[index + n + 1] += correction;
                        }
                    }
                }
                else
                {
                    auto& matrix = target == Target::Arrival ? metric.arrival : metric.midpoint;
                    auto* dst = matrix.data() + (pair.col / 2) * m + pair.row / 2;
                    for (int j = 0; j < cols; ++j)
                    {
                        for (int i = 0; i < rows; ++i)
                        {
                            const auto element = value[i*cols + j];
                            if (target == Target::Arrival) { dst[j*m + i] = element; }
                            else { dst[j*m + i] += 0.5 * element; }
                        }
                    }
                }
            }
        }
    }
}
} // namespace

bool bind(const ZoneBlocks& connection,
          const ZoneDimensions& shape,
          const ZoneGeometry& graph,
          const ZoneBlocks& overlap,
          const ZoneBlocks& previous_s,
          const ZoneBlocks& previous_h,
          const std::vector<ZoneBlocks>& stage,
          const std::vector<ZoneBlocks>& arrival,
          const std::vector<ZoneBlocks>& prior_s,
          const std::vector<ZoneBlocks>& prior_h,
          ZonePlane* plane,
          int threads,
          std::vector<DenseInterval>& out)
{
    if (!plane || shape.n % 2 || !same(graph.old_h, graph.h)) { return false; }
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    ZoneBlocks motion;
    ZoneBlocks current;
    ZoneBlocks previous;
    if ((!connection.empty() && !scalar_part(graph.s, connection, motion, threads))
        || !scalar_part(graph.s, overlap, current, threads)
        || !scalar_part(graph.old_s, previous_s, previous, threads))
    {
        return false;
    }

    const int n = shape.n;
    const int m = n / 2;
    const int nk = static_cast<int>(shape.points.size());
    const int width = plane->size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int i = 0; i < nk; ++i)
    {
        out[i].midpoint.resize(m*m);
        out[i].arrival.resize(m*m);
        out[i].h_left.resize(n*n);
    }
    const auto t1 = Clock::now();
    fold_scalar(graph.s, current, stage, n, threads, Target::Midpoint, out);
    fold_scalar(graph.s, current, arrival, n, threads, Target::Arrival, out);
    fold_scalar(graph.old_s, previous, prior_s, n, threads, Target::Midpoint, out);
    const auto t2 = Clock::now();
    for (int left = 0; left < nk; left += width)
    {
        plane->fold(left, previous_h, prior_h, prior_h);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
        for (int k = left; k < left + width; ++k) { std::copy_n(plane->stage(k), n*n, out[k].h_left.data()); }
    }
    if (!motion.empty()) { fold_scalar(graph.s, motion, stage, n, threads, Target::Connection, out); }
    const auto t3 = Clock::now();
    std::ostringstream log;
    log << std::scientific << std::setprecision(12) << "RT_START first=" << shape.first_k << " nk=" << nk
        << " m=" << m << " old=" << previous.size() << " new=" << current.size() << " plane=" << width
        << " init=" << std::chrono::duration<double>(t1 - t0).count()
        << " S=" << std::chrono::duration<double>(t2 - t1).count()
        << " H=" << std::chrono::duration<double>(t3 - t2).count()
        << " total=" << std::chrono::duration<double>(t3 - t0).count() << " motion=" << motion.size();
    std::cout << log.str() << std::endl;
    return true;
}
} // namespace startup

} // namespace module_rt
