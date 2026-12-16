#include "source_base/global_function.h"
#include "source_base/timer.h"
#include "source_basis/module_pw/kernels/pw_op.h"
#include "source_base/module_fft/fft_bundle.h"
#include "pw_basis.h"
#include "pw_gatherscatter.h"
#include "stick_scope.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include <cstdint>
#include <type_traits>
#include <vector>
#if defined(__linux__) && defined(__MPI)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <cassert>
#include <complex>

namespace ModulePW
{
namespace
{
#if defined(__linux__) && defined(__MPI)
bool reserve_sticks(StickScope& scope, std::size_t bytes, const Parallel::ParaWorld& world)
{
    if (bytes <= scope.bytes) { return true; }
    // Use only a node-local mapping accessible to all members of this pool.
    // Reserve backing space before touching it. There is no persistent name.
    int fd = -1;
    std::string path;
    if (!world.rank())
    {
        char file[] = "/dev/shm/abacus-fft-XXXXXX";
        fd = mkstemp(file);
        if (fd >= 0)
        {
            const int status = scope.local ? ftruncate(fd, bytes) : posix_fallocate(fd, 0, bytes);
            if (!status) { path = file; }
            else { unlink(file); }
        }
    }
    Parallel::bcast_string(path, world);
    if (world.rank() && !path.empty()) { fd = open(path.c_str(), O_RDWR | O_CLOEXEC | O_NOFOLLOW); }
    struct stat info = {};
    void* data = MAP_FAILED;
    if (fd >= 0 && !path.empty() && !fstat(fd, &info) && info.st_uid == geteuid()
        && info.st_size == static_cast<off_t>(bytes))
    {
        // Allocate from the thread pinned to each rank, on page
        // boundaries. Map only after backing has been reserved.
        const std::size_t chunk = bytes/world.size();
        if (!scope.local || !posix_fallocate(fd, chunk*world.rank(), chunk))
        {
            data = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        }
    }
    if (fd >= 0) { close(fd); }
    int failed = data == MAP_FAILED;
    Parallel::reduce_all(failed, world);
    if (!world.rank() && !path.empty()) { unlink(path.c_str()); }
    if (failed)
    {
        if (data != MAP_FAILED) { munmap(data, bytes); }
        scope.unavailable = true;
        return false;
    }
    scope.storage.reset(data, [bytes](void* p) { munmap(p, bytes); });
    scope.bytes = bytes;
    return true;
}
#endif

template<class T>
class StickView
{
    using Value = std::complex<T>;

  public:
    StickView(const PW_Basis& pw, Value*& local) : pw_(pw)
    {
#if defined(__linux__) && defined(__MPI)
        auto* scope = StickScope::current();
        if (!scope || scope->unavailable || !std::is_same<T,double>::value
            || pw.gamma_only || pw.poolnproc <= 1) { return; }
        world_ = Parallel::ParaWorld::make_mpi_ptr("FFT", pw.pool_world);
        // For the single buffer the collective below must precede
        // every transform. Alternating buffers only need it on growth.
        const bool skip = !local || !pw.nst_per || !pw.istot2ixy || pw.nplane <= 0 || pw.nst <= 0
                   || pw.poolrank != world_->rank() || pw.poolnproc != world_->size()
                   || reinterpret_cast<std::uintptr_t>(local)%sizeof(Value) != 0;
        int shift = skip ? -1 : int(reinterpret_cast<std::uintptr_t>(local)%64/sizeof(Value));
        std::size_t bytes = 0;
        if (scope->local)
        {
            if (!pw.nst_per || !pw.numz || (!scope->shifts.empty() && int(scope->shifts.size()) != pw.poolnproc)
                || *std::min_element(pw.nst_per,pw.nst_per+pw.poolnproc) <= 0
                || *std::min_element(pw.numz,pw.numz+pw.poolnproc) <= 0) { return; }
            const auto max_sticks = *std::max_element(pw.nst_per,pw.nst_per+pw.poolnproc);
            const auto pitch = StickScope::local_pitch(max_sticks, pw.nz, getpagesize());
            bytes = 2*pitch*pw.poolnproc;
        }
        else
        {
            for (int i = 0; i < pw.poolnproc; ++i)
            {
                bytes += (StickScope::pitch(pw.nst_per[i], pw.nz)+4)*sizeof(Value);
            }
        }
        if (!scope->local || bytes > scope->bytes)
        {
            scope->shifts.resize(pw.poolnproc);
            Parallel::allgather_int(shift, scope->shifts.data(), *world_);
            ++scope->gathers;
            if (std::find(scope->shifts.begin(), scope->shifts.end(), -1) != scope->shifts.end())
            {
                if (scope->local) { scope->unavailable = true; }
                return;
            }
            if (!reserve_sticks(*scope, bytes, *world_)) { return; }
        }
        scope_ = scope;
        auto* base = static_cast<Value*>(scope->storage.get());
        segments_.resize(pw.poolnproc);
        const auto stride = scope->bytes/(2*sizeof(Value)*pw.poolnproc);
        const int slot = (scope->forward+scope->backward)%2;
        if (scope->local) { base += stride*slot; }
        for (int i = 0; i < pw.poolnproc; ++i)
        {
            segments_[i] = base + scope->shifts[i];
            if (i+1 < pw.poolnproc)
            {
                base += scope->local ? 2*stride : StickScope::pitch(pw.nst_per[i], pw.nz) + 4;
            }
        }
        // A different PW grid may own scratch at a different alignment.
        // In that case execute its FFT in the native array and stage locally.
        if (shift != scope->shifts[pw.poolrank])
        {
            staged_ = segments_[pw.poolrank];
            ++scope->staged;
            return;
        }
        local = segments_[pw.poolrank];
#endif
    }

    template<class Original>
    void transfer(Value* in, Value* out, bool forward, Original original)
    {
        if (!scope_) { original(in,out); return; }
        const auto& pw = pw_;
        int& calls = forward ? scope_->forward : scope_->backward;
        std::vector<Value> expected;
        if (calls++ == 0)
        {
            const int size = std::max(pw.nrxx,pw.nst*pw.nz);
            std::vector<Value> copy(size);
            expected.resize(size);
            std::copy_n(in, forward ? pw.nrxx : pw.nst*pw.nz, copy.data());
            original(copy.data(),expected.data());
        }
        // Planes write disjoint z intervals into every owner's sticks.
        // The inverse reads those intervals only after all z FFTs finish.
        if (!forward)
        {
            if (staged_) { std::copy_n(in, pw.nst*pw.nz, staged_); }
#pragma omp parallel for schedule(static)
            for (int t = 0; t < pw.nrxx; ++t) { out[t] = Value(); }
            Parallel::barrier(*world_);
        }
        Value* planes = forward ? in : out;
        const int n = pw.nplane;
#pragma omp parallel
        {
            // Visit the local segment first and rotate the starting
            // owner to avoid all processes starting on the same pages.
            const int start = scope_->local ? pw.poolrank : 0;
            int first = 0;
            for (int i = 0; i < start; ++i) { first += pw.nst_per[i]; }
            for (int k = 0; k < pw.poolnproc; ++k)
            {
                const int rank = (start+k)%pw.poolnproc;
                if (rank == 0) { first = 0; }
                Value* sticks = segments_[rank] + pw.startz_current;
                const int count = pw.nst_per[rank];
#pragma omp for schedule(static) nowait
                for (int j = 0; j < count; ++j)
                {
                    Value* column = planes + pw.istot2ixy[first+j]*n;
                    Value* line = sticks + j*pw.nz;
                    if (forward) { std::copy_n(column, n, line); }
                    else { std::copy_n(line, n, column); }
                }
                first += count;
            }
        }
        if (forward)
        {
            Parallel::barrier(*world_);
            if (staged_) { std::copy_n(staged_, pw.nst*pw.nz, out); }
        }
        if (!expected.empty())
        {
            const int count = forward ? pw.nst*pw.nz : pw.nrxx;
            int bad = !std::equal(out,out+count,expected.begin());
            Parallel::reduce_all(bad,*world_);
            ++scope_->checks;
            if (bad)
            {
                std::copy_n(expected.data(), count, out);
                scope_->mismatch = bad;
                scope_->unavailable = true;
            }
        }
    }

  private:
    const PW_Basis& pw_;
    Value* staged_ = nullptr;
    StickScope* scope_ = nullptr;
    std::unique_ptr<Parallel::ParaWorld> world_;
    std::vector<Value*> segments_;
};

constexpr int pw_transform_cache_block = 128;

inline int block_end(const int begin, const int size)
{
    return std::min(begin + pw_transform_cache_block, size);
}
} // namespace

//     const base_device::DEVICE_CPU* PW_Basis::get_default_device_ctx() {
//         static const base_device::DEVICE_CPU* default_device_cpu;
//     return default_device_cpu;
// }
/**
 * @brief Transform real-space data to reciprocal-space plane-wave coefficients (complex input).
 * @details
 * Performs the forward 3D FFT with MPI parallel transposition for non-gamma-only calculations.
 * Computes: c(g) = (1/N) * sum_r f(r) * exp(-i g·r)
 *
 * This is the #1 hotspot function in ABACUS, accounting for 22-30% of total SCF runtime.
 * The implementation uses a 2D domain decomposition strategy:
 * 1. Copy input real-space data to FFT buffer (z-slab distributed, O(nrxx))
 * 2. In-place 2D FFT on each xy-plane (fftxyfor, independent per process)
 * 3. MPI_Alltoallv transposition: xy-planes → z-sticks (gatherp_scatters)
 *    - Communication volume: O(nst_per * nz * sizeof(complex))
 * 4. In-place 1D FFT along each z-stick (fftzfor)
 * 5. Extract plane-wave coefficients: out[ig] = auxg[ig2isz[ig]] / nxyz
 *
 * @tparam FPTYPE Floating-point precision (float or double)
 * @param in  Input real-space array, shape (nplane, ny, nx) in z-slab distribution
 *            Each MPI process holds nplane xy-planes, for nrxx = nplane*nx*ny local elements
 * @param out Output reciprocal-space array, shape (npw) — plane-wave coefficients
 *            Only stores coefficients for G-vectors on this process (stick distribution)
 * @param add If true, add scaled result to existing out[]; if false, overwrite out[]
 * @param factor Scaling factor applied when add=true: out[ig] += factor * c(g)
 * @note The 1/nxyz normalization is always applied regardless of add/factor
 * @note For gamma-only calculations, use the real-input overload (r2c FFT path)
 * @see recip2real() for the inverse transform, gatherp_scatters() for MPI communication
 */
template <typename FPTYPE>
void PW_Basis::real2recip(const std::complex<FPTYPE>* in,
                          std::complex<FPTYPE>* out,
                          const bool add,
                          const FPTYPE factor) const
{
    ModuleBase::timer::start(this->classname, "real2recip");

    assert(this->gamma_only == false);
    const int nrxx_ = this->nrxx;
    const int npw_ = this->npw;
    const int nxyz_ = this->nxyz;
    const int* ig2isz_ = this->ig2isz;
    const std::complex<FPTYPE>* in_ = in;
    std::complex<FPTYPE>* auxr = this->fft_bundle.get_auxr_data<FPTYPE>();
    std::complex<FPTYPE>* auxg = this->fft_bundle.get_auxg_data<FPTYPE>();
    StickView<FPTYPE> view(*this, auxg);
    ModuleBase::timer::start(this->classname, "real2recip_copy_r");
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
    {
        const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int ir = ib; ir < iend; ++ir)
        {
            auxr[ir] = in_[ir];
        }
    }
    ModuleBase::timer::end(this->classname, "real2recip_copy_r");
    this->fft_bundle.fftxyfor(auxr, auxr);

    view.transfer(auxr, auxg, true, [this](std::complex<FPTYPE>* a, std::complex<FPTYPE>* b)
    {
        this->gatherp_scatters(a, b);
    });

    this->fft_bundle.fftzfor(auxg, auxg);

    ModuleBase::timer::start(this->classname, "real2recip_copy_g");
    if (add)
    {
        FPTYPE tmpfac = factor / FPTYPE(nxyz_);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ig = ib; ig < iend; ++ig)
            {
                out[ig] += tmpfac * auxg[ig2isz_[ig]];
            }
        }
    }
    else
    {
        FPTYPE tmpfac = 1.0 / FPTYPE(nxyz_);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ig = ib; ig < iend; ++ig)
            {
                out[ig] = tmpfac * auxg[ig2isz_[ig]];
            }
        }
    }
    ModuleBase::timer::end(this->classname, "real2recip_copy_g");
    ModuleBase::timer::end(this->classname, "real2recip");
}

/**
 * @brief Transform real-valued real-space data to reciprocal-space (gamma-only or non-gamma).
 * @details
 * Two code paths depending on gamma_only flag:
 * - gamma_only=true:  Uses r2c FFT (fftxyr2c). Only half the FFT grid is stored (fftnx = nx/2+1),
 *   exploiting Hermitian symmetry to save ~50% memory and computation.
 * - gamma_only=false: Converts real input to complex, then follows the same 3D FFT path as
 *   the complex-input overload (fftxyfor → gatherp_scatters → fftzfor).
 *
 * @tparam FPTYPE Floating-point precision (float or double)
 * @param in  Input real-space array (real-valued), shape (nplane, ny, nx) in z-slab distribution
 * @param out Output reciprocal-space plane-wave coefficients (complex)
 * @param add  If true, accumulate scaled result into out[]; if false, overwrite
 * @param factor Scaling factor for add mode
 * @see real2recip(const std::complex<FPTYPE>*, ...) for the complex-input variant
 */
template <typename FPTYPE>
void PW_Basis::real2recip(const FPTYPE* in, std::complex<FPTYPE>* out, const bool add, const FPTYPE factor) const
{
    ModuleBase::timer::start(this->classname, "real2recip");
    const int nrxx_ = this->nrxx;
    const int npw_ = this->npw;
    const int nxyz_ = this->nxyz;
    const int* ig2isz_ = this->ig2isz;
    const int nx_ = this->nx;
    const int ny_ = this->ny;
    const int nplane_ = this->nplane;
    const FPTYPE* in_ = in;
    std::complex<FPTYPE>* auxr = this->fft_bundle.get_auxr_data<FPTYPE>();
    std::complex<FPTYPE>* auxg = this->fft_bundle.get_auxg_data<FPTYPE>();
    StickView<FPTYPE> view(*this, auxg);
    FPTYPE* rspace = this->fft_bundle.get_rspace_data<FPTYPE>();
    ModuleBase::timer::start(this->classname, "real2recip_copy_r");
    if (this->gamma_only)
    {
        const int npy = ny_ * nplane_;
        const int nreal = nx_ * npy;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < nreal; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, nreal);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ir = ib; ir < iend; ++ir)
            {
                rspace[ir] = in_[ir];
            }
        }

        ModuleBase::timer::end(this->classname, "real2recip_copy_r");
        this->fft_bundle.fftxyr2c(rspace, auxr);
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ir = ib; ir < iend; ++ir)
            {
                auxr[ir] = std::complex<FPTYPE>(in_[ir], 0);
            }
        }
        ModuleBase::timer::end(this->classname, "real2recip_copy_r");
        this->fft_bundle.fftxyfor(auxr, auxr);
    }
    view.transfer(auxr, auxg, true, [this](std::complex<FPTYPE>* a, std::complex<FPTYPE>* b)
    {
        this->gatherp_scatters(a, b);
    });

    this->fft_bundle.fftzfor(auxg, auxg);

    ModuleBase::timer::start(this->classname, "real2recip_copy_g");
    if (add)
    {
        FPTYPE tmpfac = factor / FPTYPE(nxyz_);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ig = ib; ig < iend; ++ig)
            {
                out[ig] += tmpfac * auxg[ig2isz_[ig]];
            }
        }
    }
    else
    {
        FPTYPE tmpfac = 1.0 / FPTYPE(nxyz_);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ig = ib; ig < iend; ++ig)
            {
                out[ig] = tmpfac * auxg[ig2isz_[ig]];
            }
        }
    }
    ModuleBase::timer::end(this->classname, "real2recip_copy_g");
    ModuleBase::timer::end(this->classname, "real2recip");
}

/**
 * @brief Transform reciprocal-space plane-wave coefficients to real-space data (complex output).
 * @details
 * Performs the inverse 3D FFT — the reverse of real2recip():
 * f(r) = sum_g c(g) * exp(i g·r)
 *
 * Algorithm (reverse of real2recip):
 * 1. Zero-fill the FFT stick buffer (nst*nz elements), then scatter: auxg[ig2isz[ig]] = in[ig]
 * 2. Backward 1D FFT along each z-stick (fftzbac)
 * 3. MPI_Alltoallv transposition: sticks → xy-planes (gathers_scatterp, reverse direction)
 * 4. Backward 2D FFT on each xy-plane (fftxybac)
 * 5. Copy/extract real-space result: out[ir] = auxr[ir]
 *
 * @tparam FPTYPE Floating-point precision (float or double)
 * @param in  Input reciprocal-space array, shape (npw) — plane-wave coefficients in stick distribution
 * @param out Output real-space array, shape (nplane, ny, nx) in z-slab distribution
 * @param add If true, add scaled result to existing out[]; if false, overwrite
 * @param factor Scaling factor for add mode: out[ir] += factor * f(r)
 * @note No 1/nxyz normalization factor is applied (unlike real2recip)
 * @see real2recip() for the forward transform, gathers_scatterp() for MPI communication
 */
template <typename FPTYPE>
void PW_Basis::recip2real(const std::complex<FPTYPE>* in,
                          std::complex<FPTYPE>* out,
                          const bool add,
                          const FPTYPE factor) const
{
    ModuleBase::timer::start(this->classname, "recip2real");
    assert(this->gamma_only == false);
    const int nst_ = this->nst;
    const int nz_ = this->nz;
    const int npw_ = this->npw;
    const int nrxx_ = this->nrxx;
    const int* ig2isz_ = this->ig2isz;
    const int nstnz_ = nst_ * nz_;
    std::complex<FPTYPE>* auxg = this->fft_bundle.get_auxg_data<FPTYPE>();
    StickView<FPTYPE> view(*this, auxg);
    std::complex<FPTYPE>* auxr = this->fft_bundle.get_auxr_data<FPTYPE>();
    ModuleBase::timer::start(this->classname, "recip2real_copy_g");
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib = 0; ib < nstnz_; ib += pw_transform_cache_block)
    {
        const int iend = block_end(ib, nstnz_);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i = ib; i < iend; ++i)
        {
            auxg[i] = std::complex<FPTYPE>(0, 0);
        }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
    {
        const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int ig = ib; ig < iend; ++ig)
        {
            auxg[ig2isz_[ig]] = in[ig];
        }
    }
    ModuleBase::timer::end(this->classname, "recip2real_copy_g");
    this->fft_bundle.fftzbac(auxg, auxg);

    view.transfer(auxg, auxr, false, [this](std::complex<FPTYPE>* a, std::complex<FPTYPE>* b)
    {
        this->gathers_scatterp(a, b);
    });

    this->fft_bundle.fftxybac(auxr, auxr);

    ModuleBase::timer::start(this->classname, "recip2real_copy_r");
    if (add)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ir = ib; ir < iend; ++ir)
            {
                out[ir] += factor * auxr[ir];
            }
        }
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
        {
            const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ir = ib; ir < iend; ++ir)
            {
                out[ir] = auxr[ir];
            }
        }
    }
    ModuleBase::timer::end(this->classname, "recip2real_copy_r");
    ModuleBase::timer::end(this->classname, "recip2real");
}

/**
 * @brief Transform reciprocal-space to real-valued real-space (gamma-only or non-gamma).
 * @details
 * Two code paths:
 * - gamma_only=true:  Uses c2r FFT (fftxyc2r) to exploit Hermitian symmetry. After backward 1D FFT
 *   and MPI transposition, applies c2r FFT producing real-valued output directly.
 * - gamma_only=false: Follows the standard complex path (fftzbac → gathers_scatterp → fftxybac),
 *   then extracts the real part of the complex result.
 *
 * @tparam FPTYPE Floating-point precision (float or double)
 * @param in  Input reciprocal-space plane-wave coefficients (complex)
 * @param out Output real-space array (real-valued)
 * @param add If true, accumulate scaled result into out[]; if false, overwrite
 * @param factor Scaling factor for add mode
 * @see recip2real(const std::complex<FPTYPE>*, std::complex<FPTYPE>*, ...) for complex output
 */
template <typename FPTYPE>
void PW_Basis::recip2real(const std::complex<FPTYPE>* in, FPTYPE* out, const bool add, const FPTYPE factor) const
{
    ModuleBase::timer::start(this->classname, "recip2real");
    const int nst_ = this->nst;
    const int nz_ = this->nz;
    const int npw_ = this->npw;
    const int nrxx_ = this->nrxx;
    const int nx_ = this->nx;
    const int ny_ = this->ny;
    const int nplane_ = this->nplane;
    const int* ig2isz_ = this->ig2isz;
    const int nstnz_ = nst_ * nz_;
    std::complex<FPTYPE>* auxg = this->fft_bundle.get_auxg_data<FPTYPE>();
    StickView<FPTYPE> view(*this, auxg);
    std::complex<FPTYPE>* auxr = this->fft_bundle.get_auxr_data<FPTYPE>();
    FPTYPE* rspace = this->fft_bundle.get_rspace_data<FPTYPE>();
    ModuleBase::timer::start(this->classname, "recip2real_copy_g");
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib = 0; ib < nstnz_; ib += pw_transform_cache_block)
    {
        const int iend = block_end(ib, nstnz_);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i = ib; i < iend; ++i)
        {
            auxg[i] = std::complex<FPTYPE>(0, 0);
        }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib = 0; ib < npw_; ib += pw_transform_cache_block)
    {
        const int iend = block_end(ib, npw_);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int ig = ib; ig < iend; ++ig)
        {
            auxg[ig2isz_[ig]] = in[ig];
        }
    }
    ModuleBase::timer::end(this->classname, "recip2real_copy_g");
    this->fft_bundle.fftzbac(auxg, auxg);

    view.transfer(auxg, auxr, false, [this](std::complex<FPTYPE>* a, std::complex<FPTYPE>* b)
    {
        this->gathers_scatterp(a, b);
    });

    if (this->gamma_only)
    {
        this->fft_bundle.fftxyc2r(auxr, rspace);

        const int npy = ny_ * nplane_;
        const int nreal = nx_ * npy;

        ModuleBase::timer::start(this->classname, "recip2real_copy_r");
        if (add)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ib = 0; ib < nreal; ib += pw_transform_cache_block)
            {
                const int iend = block_end(ib, nreal);
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int ir = ib; ir < iend; ++ir)
                {
                    out[ir] += factor * rspace[ir];
                }
            }
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ib = 0; ib < nreal; ib += pw_transform_cache_block)
            {
                const int iend = block_end(ib, nreal);
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int ir = ib; ir < iend; ++ir)
                {
                    out[ir] = rspace[ir];
                }
            }
        }
        ModuleBase::timer::end(this->classname, "recip2real_copy_r");
    }
    else
    {
        this->fft_bundle.fftxybac(auxr, auxr);
        ModuleBase::timer::start(this->classname, "recip2real_copy_r");
        if (add)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
            {
                const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int ir = ib; ir < iend; ++ir)
                {
                    out[ir] += factor * auxr[ir].real();
                }
            }
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ib = 0; ib < nrxx_; ib += pw_transform_cache_block)
            {
                const int iend = block_end(ib, nrxx_);
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int ir = ib; ir < iend; ++ir)
                {
                    out[ir] = auxr[ir].real();
                }
            }
        }
        ModuleBase::timer::end(this->classname, "recip2real_copy_r");
    }
    ModuleBase::timer::end(this->classname, "recip2real");
}
template void PW_Basis::real2recip<float>(const float* in,
                                          std::complex<float>* out,
                                          const bool add,
                                          const float factor) const; // in:(nplane,nx*ny)  ; out(nz, ns)
template void PW_Basis::real2recip<float>(const std::complex<float>* in,
                                          std::complex<float>* out,
                                          const bool add,
                                          const float factor) const; // in:(nplane,nx*ny)  ; out(nz, ns)
template void PW_Basis::recip2real<float>(const std::complex<float>* in,
                                          float* out,
                                          const bool add,
                                          const float factor) const; // in:(nz, ns)  ; out(nplane,nx*ny)
template void PW_Basis::recip2real<float>(const std::complex<float>* in,
                                          std::complex<float>* out,
                                          const bool add,
                                          const float factor) const;

template void PW_Basis::real2recip<double>(const double* in,
                                           std::complex<double>* out,
                                           const bool add,
                                           const double factor) const; // in:(nplane,nx*ny)  ; out(nz, ns)
template void PW_Basis::real2recip<double>(const std::complex<double>* in,
                                           std::complex<double>* out,
                                           const bool add,
                                           const double factor) const; // in:(nplane,nx*ny)  ; out(nz, ns)
template void PW_Basis::recip2real<double>(const std::complex<double>* in,
                                           double* out,
                                           const bool add,
                                           const double factor) const; // in:(nz, ns)  ; out(nplane,nx*ny)
template void PW_Basis::recip2real<double>(const std::complex<double>* in,
                                           std::complex<double>* out,
                                           const bool add,
                                           const double factor) const;
} // namespace ModulePW
