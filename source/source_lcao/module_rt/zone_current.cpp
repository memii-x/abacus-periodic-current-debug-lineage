#include "rt_per_k.h"
#include "rt_serial.h"
#include "zone_columns.h"
#include "zone_policy.h"

#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif




namespace module_rt
{
namespace zone_columns
{
using Scalar = ZoneScalar;
using Values = std::vector<Scalar>;
using Clock = std::chrono::steady_clock;
constexpr int width = 12;
constexpr int spin_slots = 7;
constexpr int metric = 4;
constexpr int position = 8;

namespace
{
Values& column_storage()
{
    static thread_local Values spare;
    return spare;
}
} // namespace

ColumnStorage::ColumnStorage(std::size_t elements, bool scalar) : reuse_(false)
{
    const char* mode = scalar ? std::getenv("ABACUS_RT_WORK") : nullptr;
    reuse_ = scalar && zone_policy::selected(mode, "arena", zone_policy::automatic());
    if (reuse_)
    {
        data_.swap(column_storage());
    }
    if (data_.size() < elements)
    {
        data_.resize(elements);
    }
}

ColumnStorage::~ColumnStorage()
{
    if (reuse_)
    {
        data_.swap(column_storage());
    }
}

void ColumnStorage::clear(std::size_t length)
{
    if (!reuse_)
    {
        std::fill_n(data_.data(), length, Scalar{});
        return;
    }
    Scalar* ptr = data_.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(length > 65536)
#endif
    for (std::size_t i = 0; i < length; ++i)
    {
        ptr[i] = Scalar{};
    }
}

struct Scratch
{
    std::vector<int> pivots;
    Values left;
    Values right;
    Values weighted;
    Values products;
    Values phases;
    Values projections;
    Values block;

    void prepare_solve(int n, int bands)
    {
        pivots.resize(n);
        left.resize(n * bands);
        right.resize(n * bands);
        weighted.resize(n * bands);
    }

    void prepare(int n, int bands)
    {
        prepare_solve(n, bands);
        products.resize(3 * n * n);
    }
};

int worker()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

void product(char first, char second, int m, int n, int k, const Scalar* a, const Scalar* b, Scalar* c)
{
    const int lda = first == 'N' ? m : k;
    const int ldb = second == 'N' ? k : n;
    BlasConnector::gemm_cm(first, second, m, n, k, Scalar(1), a, lda, b, ldb, Scalar(0), c, m);
}

void phases(const CurrentFrame& frame, const ZonePair& pair, int start, int count, int columns, Values& out)
{
    const int nr = static_cast<int>(pair.images.size());
    out.resize(nr * count * columns);
    for (int j = 0; j < nr; ++j)
    {
        const auto& r = pair.images[j];
        const auto& a = frame.lattice;
        const ZoneVector shift(r.x, r.y, r.z);
        const ZoneVector cart = double(r.x) * a[0] + double(r.y) * a[1] + double(r.z) * a[2];
        const Scalar field = std::polar(1.0, (frame.field * cart) * frame.lat0);
        for (int k = 0; k < count; ++k)
        {
            const double angle = (frame.points[start + k] * shift) * ModuleBase::TWO_PI;
            const Scalar phase = std::polar(1.0, angle) * field;
            const int p = k * columns * nr + j;
            out[p] = phase;
            for (int d = 1; d < columns; ++d)
            {
                out[p + d * nr] = phase * Scalar(0, cart[d - 1] * frame.lat0);
            }
        }
    }
}

// Only compress an operator after an exact check of every spin block.
// Keep the complex phase even for a scalar overlap or position operator.
Values scalar_part(const CurrentBank& bank)
{
    Values small(bank.values.size() / 4);
    for (const auto& p : bank.pairs)
    {
        if ((p.row | p.col | p.rows | p.cols | p.offset) % 2 || p.offset % 4)
        {
            return {};
        }
        std::size_t out = p.offset / 4;
        const int rows = static_cast<int>(p.images.size()) * p.rows;
        for (int i = 0; i < rows; i += 2)
        {
            const Scalar* row = bank.values.data() + p.offset + i * p.cols;
            for (int j = 0; j < p.cols; j += 2)
            {
                if (row[j] != row[p.cols + j + 1] || row[j + 1] != Scalar{} || row[p.cols + j] != Scalar{})
                {
                    return {};
                }
                small[out++] = row[j];
            }
        }
    }
    return small;
}

void fold_pair(const CurrentFrame& frame, int bank, const ZonePair& pair, int start, int count,
               Scratch& work, Values& dense, const Values& small, std::size_t stride)
{
    const int n = frame.n;
    const int columns = bank < 2 ? 4 : 1;
    const int slot = bank < 2 ? bank * 4 : position + bank - 2;
    const int spin = small.empty() ? 1 : 2;
    const int dim = n / spin;
    const std::size_t offset = bank == 0 ? 0 : metric * n * n + (slot - metric) * dim * dim;
    const int area = pair.rows * pair.cols / (spin * spin);
    const auto& source = small.empty() ? frame.banks[bank].values : small;
    const int images = static_cast<int>(pair.images.size());
    phases(frame, pair, start, count, columns, work.phases);
    work.block.resize(area * count * columns);
    product('N', 'N', area, count * columns, images, source.data() + pair.offset / (spin * spin),
            work.phases.data(), work.block.data());
    for (int k = 0; k < count; ++k)
    {
        for (int d = 0; d < columns; ++d)
        {
            const Scalar* src = work.block.data() + (k * columns + d) * area;
            Scalar* dst = dense.data() + k * stride + offset + d * dim * dim
                        + (pair.col / spin) * dim + pair.row / spin;
            const int cols = pair.cols / spin;
            for (int j = 0; j < cols; ++j)
            {
                for (int i = 0; i < pair.rows / spin; ++i)
                {
                    dst[j * dim + i] = src[i * cols + j];
                }
            }
        }
    }
}

// Move spin from the AO index to the column index. For S = S0 tensor I,
// both spin components share one factorization, even with SOC in H.
void split_columns(Values& x, int dim, int bands, Scalar* scratch)
{
    for (int j = 0; j < bands; ++j)
    {
        for (int i = 0; i < dim; ++i)
        {
            const int offset = 2 * (j * dim + i);
            scratch[2 * j * dim + i] = x[offset];
            scratch[(2 * j + 1) * dim + i] = x[offset + 1];
        }
    }
    std::copy_n(scratch, x.size(), x.data());
}

void solve(int n, int b, Scalar* s, const Scalar* h, const Scalar* c, Scratch& work, int spin)
{
    // The endpoint H need not be Hermitian. Y and Z share a factorization,
    // but solve two different equations, S^H Y = H^H C and S Z = H C.
    product('C', 'N', n, b, n, h, c, work.left.data());
    product('N', 'N', n, b, n, h, c, work.right.data());
    const int dim = n / spin;
    const int columns = b * spin;
    if (spin == 2)
    {
        split_columns(work.left, dim, b, work.products.data());
        split_columns(work.right, dim, b, work.products.data());
    }
    int info = 0;
    zgetrf_(&dim, &dim, s, &dim, work.pivots.data(), &info);
    if (info == 0)
    {
        rt_lapack::getrs("C", &dim, &columns, s, &dim, work.pivots.data(), work.left.data(), &dim, &info);
    }
    if (info == 0)
    {
        rt_lapack::getrs("N", &dim, &columns, s, &dim, work.pivots.data(), work.right.data(), &dim, &info);
    }
    if (info != 0)
    {
        throw std::runtime_error("Zone current overlap solve failed");
    }
}

ZoneVector trace(const CurrentFrame& frame, int k, Scalar* matrices, Scratch& work, int spin)
{
    const int n = frame.n;
    const int b = frame.bands;
    const int nn = n * n;
    const Scalar* c = frame.coefficients.data() + std::size_t(k) * n * b;
    solve(n, b, matrices + metric * nn, matrices, c, work, spin);
    for (int band = 0; band < b; ++band)
    {
        const double w = frame.weights[k * b + band];
        for (int i = band * n; i < (band + 1) * n; ++i)
        {
            work.weighted[i] = w * c[i];
        }
    }

    // Move the three traces onto C W C^H, C W Y^H, Z W C^H. The final
    // elementwise sum uses transposed indices, without a second conjugation.
    Scalar* p = work.products.data();
    Scalar* l = p + nn;
    Scalar* r = l + nn;
    product('N', 'C', n, n, b, work.weighted.data(), c, p);
    const int dim = n / spin;
    const int area = dim * dim;
    if (spin == 2)
    {
        split_columns(work.weighted, dim, b, l);
    }
    // H derivatives keep all spin entries. The other two products only need
    // their spin trace if every S and position block was exactly scalar.
    product('N', 'C', dim, dim, b * spin, work.weighted.data(), work.left.data(), l);
    product('N', 'C', dim, dim, b * spin, work.right.data(), work.weighted.data(), r);
    ZoneVector answer;
    for (int d = 0; d < 3; ++d)
    {
        const Scalar* dh = matrices + (1 + d) * nn;
        const Scalar* ds = matrices + metric * nn + (1 + d) * area;
        const Scalar* x = matrices + metric * nn + (position - metric + d) * area;
        double value = 0;
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                value += std::real(p[i * n + j] * dh[j * n + i]);
            }
        }
        for (int j = 0; j < dim; ++j)
        {
            for (int i = 0; i < dim; ++i)
            {
                const int u = j * dim + i;
                const int v = i * dim + j;
                value -= std::real(l[v] * ds[u]) + std::imag((l[v] - r[v]) * x[u]);
            }
        }
        if (!std::isfinite(value))
        {
            throw std::runtime_error("Nonfinite zone current");
        }
        answer[d] = -0.5 * value;
    }
    return answer;
}
} // namespace zone_columns

std::vector<ZoneVector> local_current(const CurrentFrame& frame, CurrentTimes& elapsed)
{
    using namespace zone_columns;
    const int n = frame.n;
    const int b = frame.bands;
    const int nk = static_cast<int>(frame.points.size());
    if (n < 1 || n % 2 || b < 1 || b > n || frame.weights.size() != std::size_t(nk) * b
        || frame.coefficients.size() != std::size_t(nk) * n * b)
    {
        throw std::invalid_argument("Zone current column dimensions");
    }
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    int spin = 2;
    std::array<Values, 5> compact;
    for (int t = 1; t < 5; ++t)
    {
        compact[t] = scalar_part(frame.banks[t]);
        if (compact[t].empty())
        {
            spin = 1;
            for (auto& buffer : compact)
            {
                buffer.clear();
            }
            break;
        }
    }
    elapsed.spin = spin;
    std::vector<Scratch> pool(threads);
    for (auto& work : pool)
    {
        work.prepare(n, b);
    }
    std::vector<ZoneVector> currents(nk);
    const std::size_t dim = n / spin;
    const std::size_t stride = std::size_t(n) * n * metric + dim * dim * spin_slots;
    Values dense(std::min(width, nk) * stride);
    for (int start = 0; start < nk; start += width)
    {
        const int count = std::min(width, nk - start);
        const auto begin = Clock::now();
        std::fill_n(dense.begin(), count * stride, Scalar{});
        std::exception_ptr failure;
        for (int t = 0; t < 5; ++t)
        {
            const auto& pairs = frame.banks[t].pairs;
            const int blocks = static_cast<int>(pairs.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
            for (int j = 0; j < blocks; ++j)
            {
                try
                {
                    fold_pair(frame, t, pairs[j], start, count, pool[worker()], dense, compact[t], stride);
                }
                catch (...)
                {
#ifdef _OPENMP
#pragma omp critical(zone_current_error)
#endif
                    failure = std::current_exception();
                }
            }
            if (failure)
            {
                std::rethrow_exception(failure);
            }
        }
        const auto assembled = Clock::now();
        std::vector<std::exception_ptr> errors(width);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int k = 0; k < count; ++k)
        {
            run_k_task(errors[k], [&] {
                currents[start + k] = trace(frame, start + k, dense.data() + k * stride, pool[worker()], spin);
            });
        }
        for (int k = 0; k < count; ++k)
        {
            if (errors[k])
            {
                std::rethrow_exception(errors[k]);
            }
        }
        elapsed.fold += std::chrono::duration<double>(assembled - begin).count();
        elapsed.trace += std::chrono::duration<double>(Clock::now() - assembled).count();
    }
    return currents;
}
namespace zone_columns {

// Dual derivative evaluation. Keep only the two undifferentiated matrices.
// After the column solves replace H,S with P,L and keep L-R in a third slot.
void moments(const CurrentFrame& frame, int k, Scalar* h, Scratch& work, int spin,
             const std::vector<ZoneScalar>& columns)
{
    const int n=frame.n,b=frame.bands,m=n/spin;
    const int nn=n*n,mm=m*m;
    auto* s=h+nn;
    const auto* c=columns.data()+std::size_t(k)*n*b;
    solve(n,b,s,h,c,work,spin);
    for(int j=0;j<b;++j){
        const double w=frame.weights[k*b+j];
        for(int i=j*n;i<(j+1)*n;++i)work.weighted[i]=w*c[i];
    }
    product('N','C',n,n,b,work.weighted.data(),c,h);
    if(spin==2)split_columns(work.weighted,m,b,work.products.data());
    product('N','C',m,m,b*spin,work.weighted.data(),work.left.data(),s);
    product('N','C',m,m,b*spin,work.right.data(),work.weighted.data(),s+mm);
    for(int i=0;i<mm;++i)s[mm+i]=s[i]-s[mm+i];
}

void tile_pair(const CurrentFrame& frame,int t,const ZonePair& p,int start,int nk,
            const Values& small,Scratch& w,Values& dense,int stride,ZoneVector* sum)
{
    const int n=frame.n,spin=small.empty()?1:2;
    const int m=n/spin, nr=p.images.size();
    const int a=p.rows/spin,b=p.cols/spin,area=a*b,i=p.row/spin,j=p.col/spin;
    const int base=t==0?0:n*n+(t>=2?m*m:0);
    const Scalar* x=(small.empty()?frame.banks[t].values:small).data()+p.offset/(spin*spin);
    phases(frame,p,start,nk,1,w.phases);
    w.block.resize(area*nk);
    if(!sum){
        product('N','N',area,nk,nr,x,w.phases.data(),w.block.data());
        for(int k=0;k<nk;++k){
            auto* dst=dense.data()+k*stride+base+j*m+i;
            auto* src=w.block.data()+area*k;
            for(int r=0;r<a;++r)for(int c=0;c<b;++c)dst[c*m+r]=src[r*b+c];
        }
        return;
    }
    // Real-space blocks are row-major. A column-major trace weight P(j,i)
    // therefore arrives as a contiguous row here. The transpose is NOT an adjoint.
    for(int k=0;k<nk;++k){
        const auto* src=dense.data()+k*stride+base+i*m+j;
        auto* dst=w.block.data()+k*area;
        for(int r=0;r<a;++r)std::copy_n(src+r*m,b,dst+r*b);
    }
    w.projections.resize(nr*nk);
    product('T','N',nr,nk,area,x,w.block.data(),w.projections.data());
    if(t<2){
        const double scale=(t==0?.5:-.5)*frame.lat0;
        for(int r=0;r<nr;r++){
            auto v=p.images[r];
            ZoneVector d=scale*(double(v.x)*frame.lattice[0]+double(v.y)*frame.lattice[1]+double(v.z)*frame.lattice[2]);
            for(int k=0;k<nk;k++){
                auto z=std::imag(w.projections[k*nr+r]*w.phases[k*nr+r]);
                sum[k]+=z*d;
            }
        }
    }else{
        for(int k=0;k<nk;k++){
            double tmp=0;
            for(int r=0;r<nr;r++)tmp+=std::imag(w.projections[k*nr+r]*w.phases[k*nr+r]);
            sum[k][t-2]+=.5*tmp;
        }
    }
}
} // namespace zone_columns

namespace
{
std::vector<ZoneVector> contract_columns(const CurrentFrame& frame, CurrentTimes& elapsed, int spin,
                                         const std::vector<ZoneScalar>& columns)
{
    using namespace zone_columns;
    constexpr int tile=32;
    const int nk = frame.points.size();
    const int n = frame.n;
    const int b = frame.bands;
    if(n<1||n%spin||b<1||b>n||frame.weights.size()!=std::size_t(nk)*b||
       columns.size()!=std::size_t(nk)*n*b)throw std::invalid_argument("Current dimensions");
    // The caller still publishes the global current and retains the banks.
    if (nk == 0) { return {}; }
    std::array<Values,5> small;
    if (spin == 2)
    {
        for (int t = 1; t < 5; ++t)
        {
            small[t] = scalar_part(frame.banks[t]);
            if (small[t].empty()) { return local_current(frame, elapsed); }
        }
    }
    elapsed.spin = spin;
    const int m = n / spin;
    const int stride = n * n + 2 * m * m;
    int workers = 1;
#ifdef _OPENMP
    workers = omp_get_max_threads();
#endif
    std::vector<Scratch> pool(workers);
    for (auto& a : pool)
    {
        if (spin == 1)
        {
            // Scalar moments write all products directly into the output tile.
            a.prepare_solve(n, b);
        }
        else
        {
            a.prepare(n, b);
        }
    }
    ColumnStorage workspace(std::size_t(std::min(tile, nk)) * stride, spin == 1);
    auto& dense = workspace.values();
    std::vector<ZoneVector> answer(nk);
    struct Id{int t,j;};
    std::vector<Id> tasks;
    int before=0;
    for(int t=0;t<5;t++){
        for(int j=0;j<int(frame.banks[t].pairs.size());++j)tasks.push_back({t,j});
        if(t==1)before=tasks.size();
    }
    std::vector<ZoneVector> partial(tasks.size()*tile);
    for(int start=0;start<nk;start+=tile){
        const int count=std::min(tile,nk-start);
        auto begin=Clock::now();
        workspace.clear(std::size_t(count) * stride);
        std::fill(partial.begin(),partial.end(),ZoneVector());
        std::vector<std::exception_ptr> errors(std::max<int>(tile,tasks.size()));
        for(int pass=0;pass<2;pass++){
            const int stop=pass?int(tasks.size()):before;
#pragma omp parallel for schedule(dynamic,1)
            for(int idx=0;idx<stop;idx++){
                try {
                    const int t=tasks[idx].t,j=tasks[idx].j;
                    tile_pair(frame,t,frame.banks[t].pairs[j],start,count,small[t],pool[worker()],
                         dense,stride,pass?partial.data()+idx*tile:nullptr);
                }catch(...){errors[idx]=std::current_exception();}
            }
            for(auto& err:errors)if(err)std::rethrow_exception(err);
            if(!pass){
                const auto built=Clock::now();
                elapsed.fold+=std::chrono::duration<double>(built-begin).count();
#pragma omp parallel for schedule(static)
                for(int k=0;k<count;k++){
                    try{
                        const int point = start + k;
                        auto* matrices = dense.data() + k * stride;
                        moments(frame, point, matrices, pool[worker()], spin, columns);
                    }catch(...){errors[k]=std::current_exception();}
                }
                for(auto& err:errors)if(err)std::rethrow_exception(err);
                begin=Clock::now();
                elapsed.trace+=std::chrono::duration<double>(begin-built).count();
            }
        }
        for(int k=0;k<count;++k){
            auto& u=answer[start+k];
            for(int i=0;i<int(tasks.size());++i)u+=partial[i*tile+k];
            for(int d=0;d<3;++d)if(!std::isfinite(u[d]))throw std::runtime_error("Nonfinite derivative");
        }
        elapsed.fold+=std::chrono::duration<double>(Clock::now()-begin).count();
    }
    return answer;
}
} // namespace

std::vector<ZoneVector> dual_current(const CurrentFrame& frame, CurrentTimes& elapsed)
{
    return contract_columns(frame, elapsed, 2, frame.coefficients);
}

std::vector<ZoneVector> scalar_current(const CurrentFrame& frame, CurrentTimes& elapsed)
{
    return scalar_current(frame, elapsed, frame.coefficients);
}

std::vector<ZoneVector> scalar_current(const CurrentFrame& frame, CurrentTimes& elapsed,
                                       const std::vector<ZoneScalar>& columns)
{
    return contract_columns(frame, elapsed, 1, columns);
}
} // namespace module_rt
