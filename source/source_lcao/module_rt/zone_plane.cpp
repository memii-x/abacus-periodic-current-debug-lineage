#include "zone_plane.h"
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
    d.dense.resize(2 * d.square * d.plane);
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
    if(!d.complete)std::fill(d.dense.begin(), d.dense.end(), ZoneScalar{});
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

} // namespace module_rt
