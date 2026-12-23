#include "pauli_panel.h"
#include "panel_support.h"
#if defined(__AVX512F__)
#include <immintrin.h>
#endif
#include "source_base/ylmcoef.h"
#include <algorithm>
#ifdef ABACUS_GINT_XSMM
#include <libxsmm.h>
#endif
#include "source_base/module_external/blas_connector.h"

namespace ModuleGint
{
// The product has only thirteen useful columns. Keep the accumulation
// for sixteen mesh points in registers across all left images instead of
// writing a padded row of sixteen doubles after each atom pair.
#if defined(__AVX512F__)
namespace
{
// An 8 by 8 transpose from rows of 13 to rows of 16. Two overlapping
// windows cover the columns without ever loading an unused 14th value.
void transpose_eight(const double* src, double* dst)
{
    __m512d a[8];
    __m512d b[8];
    __m512d c[8];
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(8)
#endif
    for (int i = 0; i < 8; ++i)
    {
        a[i] = _mm512_loadu_pd(src + 13 * i);
    }
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(4)
#endif
    for (int i = 0; i < 8; i += 2)
    {
        b[i] = _mm512_unpacklo_pd(a[i], a[i + 1]);
        b[i + 1] = _mm512_unpackhi_pd(a[i], a[i + 1]);
    }
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(2)
#endif
    for (int i = 0; i < 8; i += 4)
    {
        c[i] = _mm512_shuffle_f64x2(b[i], b[i + 2], 0x88);
        c[i + 1] = _mm512_shuffle_f64x2(b[i + 1], b[i + 3], 0x88);
        c[i + 2] = _mm512_shuffle_f64x2(b[i], b[i + 2], 0xdd);
        c[i + 3] = _mm512_shuffle_f64x2(b[i + 1], b[i + 3], 0xdd);
    }
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(4)
#endif
    for (int i = 0; i < 4; ++i)
    {
        _mm512_storeu_pd(dst + 16 * i, _mm512_shuffle_f64x2(c[i], c[i + 4], 0x88));
        _mm512_storeu_pd(dst + 16 * (i + 4), _mm512_shuffle_f64x2(c[i], c[i + 4], 0xdd));
    }
}

void deposit_thirteen(const PanelTile& tile, const double* dm, double* work, double* rho)
{
    for (int m = 0; m < tile.rows; m += 16)
    {
        for (const PanelAtom& atom : tile.atoms)
        {
            const double* src = tile.orbitals.data() + atom.start * tile.rows + 13 * m;
            double* dest = work + atom.start * 16;
            for (int p : {0, 8})
            {
                transpose_eight(src + 13 * p, dest + p);
                transpose_eight(src + 13 * p + 5, dest + p + 5 * 16);
            }
        }

        __m512d sum0 = _mm512_setzero_pd();
        __m512d sum1 = _mm512_setzero_pd();
        std::size_t next = 0;
        for (int j = 0; j < static_cast<int>(tile.atoms.size()); ++j)
        {
            __m512d lo[13];
            __m512d hi[13];
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(13)
#endif
            for (int i = 0; i < 13; ++i)
            {
                lo[i] = _mm512_setzero_pd();
                hi[i] = _mm512_setzero_pd();
            }

            while (next < tile.density.size() && tile.density[next].right == j)
            {
                const PanelPair& pair = tile.density[next++];
                const int begin = std::max(0, pair.first - m);
                const int end = std::min(16, pair.first + pair.rows - m);
                if (begin >= end)
                {
                    continue;
                }
                // Clip the left orbitals before multiplying, including at 8- and 16-row boundaries.
                const unsigned int active = (1u << end) - (1u << begin);
                const double* x = work + tile.atoms[pair.left].start * 16;
                const double* d = dm + PanelLayout::offset(pair.offset);
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma nounroll
#endif
                for (int u = 0; u < 13; ++u)
                {
                    const __m512d a = _mm512_maskz_loadu_pd(active & 255, x);
                    const __m512d b = _mm512_maskz_loadu_pd(active >> 8, x + 8);
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(13)
#endif
                    for (int i = 0; i < 13; ++i)
                    {
                        const __m512d v = _mm512_set1_pd(d[i]);
                        lo[i] = _mm512_fmadd_pd(a, v, lo[i]);
                        hi[i] = _mm512_fmadd_pd(b, v, hi[i]);
                    }
                    d += 16;
                    x += 16;
                }
            }

            const double* y = work + tile.atoms[j].start * 16;
            __m512d first = _mm512_setzero_pd();
            __m512d second = _mm512_setzero_pd();
#if defined(__INTEL_COMPILER) || defined(__clang__)
#pragma unroll(13)
#endif
            for (int i = 0; i < 13; ++i)
            {
                first = _mm512_add_pd(first, _mm512_mul_pd(_mm512_loadu_pd(y + 16 * i), lo[i]));
                second = _mm512_add_pd(second, _mm512_mul_pd(_mm512_loadu_pd(y + 16 * i + 8), hi[i]));
            }
            sum0 = _mm512_add_pd(sum0, first);
            sum1 = _mm512_add_pd(sum1, second);
        }
        double values[16];
        _mm512_storeu_pd(values, sum0);
        _mm512_storeu_pd(values + 8, sum1);
        for (int i = 0; i < 16; ++i)
        {
            rho[tile.index[m + i]] += values[i];
        }
    }
}
} // namespace
#endif

bool panel_density_13(const PanelTile& tile, const double* dm, double* work, double* rho)
{
#if defined(__AVX512F__)
    if (tile.rows != 64 || tile.atoms.empty() || !work)
    {
        return false;
    }
    for (const PanelAtom& atom : tile.atoms)
    {
        if (atom.width != 13)
        {
            return false;
        }
    }
    deposit_thirteen(tile, dm, work, rho);
    return true;
#else
    (void)tile;
    (void)dm;
    (void)work;
    (void)rho;
    return false;
#endif
}

namespace
{
bool multiply(bool transpose,
              int m,
              int n,
              int k,
              const double* a,
              const double* b,
              double* c,
              bool jit,
              std::array<PauliPanel::KernelSlot, PauliPanel::kernel_cache_size>& cache)
{
    // The contiguous four-channel side is the leading dimension. Only
    // the second operand is transposed in the local potential integral.
    const int ldb = transpose ? n : k;
#ifdef ABACUS_GINT_XSMM
    if (jit)
    {
        const std::uint64_t key = (static_cast<std::uint64_t>(transpose ? 1U : 0U) << 60)
                                  | (static_cast<std::uint64_t>(m) << 40)
                                  | (static_cast<std::uint64_t>(n) << 20)
                                  | static_cast<std::uint64_t>(k);
        const std::size_t bucket = static_cast<std::size_t>((key * 11400714819323198485ULL) >> 56);
        PauliPanel::KernelSlot& slot = cache[bucket];
        libxsmm_gemmfunction fn = nullptr;
        if (slot.key == key)
        {
            fn = reinterpret_cast<libxsmm_gemmfunction>(slot.fn);
        }
        else
        {
            const libxsmm_gemm_shape shape = libxsmm_create_gemm_shape(
                m, n, k, m, ldb, m, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64,
                LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
            const libxsmm_bitfield flags = transpose ? LIBXSMM_GEMM_FLAG_TRANS_B : LIBXSMM_GEMM_FLAG_NONE;
            fn = libxsmm_dispatch_gemm(shape, flags, LIBXSMM_GEMM_PREFETCH_NONE);
            slot.key = key;
            slot.fn = reinterpret_cast<PauliPanel::KernelSlot::KernelFn>(fn);
        }
        if (fn)
        {
            libxsmm_gemm_param p{};
            p.a.primary = const_cast<double*>(a);
            p.b.primary = const_cast<double*>(b);
            p.c.primary = c;
            fn(&p);
            return true;
        }
    }
#else
    (void)cache;
#endif
    BlasConnector::gemm_cm('N', transpose ? 'T' : 'N', m, n, k, 1.0, a, m, b, ldb, 1.0, c, m);
    return false;
}
} // namespace

// Two s, two p and one d shell in the same order as Atom::set_index.
// Save three coefficients for the angular gradient and one radial derivative
// per shell. In particular a zero quadrature weight does not require division.
void SpdGradient::prepare(double px, double py, double pz, double r,
                          const double* f, const double* df, double weight, double* phi)
{
    using ModuleBase::ylmcoef;
    x = px;
    y = py;
    z = pz;
    const double inv = 1.0 / r;
    const double powers[5] = {1.0, 1.0, inv, inv, inv * inv};
    double scale[5];
    for (int h = 0; h < 5; ++h)
    {
        const int l = h / 2;
        scale[h] = f[h] * powers[h];
        radial[h] = (df[h] - l * f[h] * inv) * powers[h] * inv;
    }
    angular[0] = scale[2];
    angular[1] = scale[3];
    angular[2] = scale[4];

    // Solid harmonics use the true coordinates even when the radial
    // interpolation clamps the distance at the origin.
    const double rx = -ylmcoef[1] * x;
    const double ry = -ylmcoef[1] * y;
    const double rz = ylmcoef[1] * z;
    const double rr = ylmcoef[0] * (x * x + y * y + z * z);
    const double d0 = ylmcoef[2] * z * rz - ylmcoef[3] * rr;
    phi[0] = weight * scale[0] * ylmcoef[0];
    phi[1] = weight * scale[1] * ylmcoef[0];
    phi[2] = weight * scale[2] * rz;
    phi[3] = weight * scale[2] * rx;
    phi[4] = weight * scale[2] * ry;
    phi[5] = weight * scale[3] * rz;
    phi[6] = weight * scale[3] * rx;
    phi[7] = weight * scale[3] * ry;
    phi[8] = weight * scale[4] * d0;
    phi[9] = weight * scale[4] * ylmcoef[4] * z * rx;
    phi[10] = weight * scale[4] * ylmcoef[4] * z * ry;
    phi[11] = weight * scale[4] * (ylmcoef[5] * d0 - ylmcoef[6] * rr - ylmcoef[4] * x * rx);
    phi[12] = -weight * scale[4] * ylmcoef[4] * x * ry;
}

// For Q = sum_m v_m R_2m, homogeneity gives Q = r . grad(Q) / 2.
// Reconstruct this one contracted polynomial instead of 5 gradient triples.
void SpdGradient::add(const double* v, double& fx, double& fy, double& fz) const
{
    using ModuleBase::ylmcoef;
    const double p = ylmcoef[1];
    const double h = p * ylmcoef[4];
    const double d0 = v[8] + ylmcoef[5] * v[11];
    const double iso = -2.0 * ylmcoef[0] * (ylmcoef[3] * d0 + ylmcoef[6] * v[11]);
    const double qx = iso * x + h * (2 * x * v[11] + y * v[12] - z * v[9]);
    const double qy = iso * y + h * (x * v[12] - z * v[10]);
    const double qz = iso * z + 2 * p * ylmcoef[2] * z * d0 - h * (x * v[9] + y * v[10]);
    const double dp1 = z * v[2] - x * v[3] - y * v[4];
    const double dp2 = z * v[5] - x * v[6] - y * v[7];
    const double dr = ylmcoef[0] * (v[0] * radial[0] + v[1] * radial[1])
        + p * (radial[2] * dp1 + radial[3] * dp2)
        + 0.5 * radial[4] * (x * qx + y * qy + z * qz);
    fx += x * dr - p * (angular[0] * v[3] + angular[1] * v[6]) + angular[2] * qx;
    fy += y * dr - p * (angular[0] * v[4] + angular[1] * v[7]) + angular[2] * qy;
    fz += z * dr + p * (angular[0] * v[2] + angular[1] * v[5]) + angular[2] * qz;
}

void PauliPanel::pack(PanelTile& tile, const double* phi)
{
    auto& orbitals = tile.orbitals;
    orbitals.resize(std::size_t(tile.rows)*tile.cols);
    for (const auto& atom : tile.atoms)
    {
        double* dest = orbitals.data()+atom.start*tile.rows;
        for (int p = 0; p < tile.rows; ++p)
        {
            std::copy_n(phi+p*tile.cols+atom.start, atom.width, dest+p*atom.width);
        }
    }
}

// The old column-major upper-triangle SYMM reads the row-major lower
// triangle of each Pauli component. Keep the two spin indices in place.
void panel_diagonal(double* block, int n)
{
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            for (int s = 0; s < 4; ++s)
            {
                const int low = (2*i+s/2)*(2*n)+2*j+s%2;
                const int high = (2*j+s/2)*(2*n)+2*i+s%2;
                const double v = 0.5*block[low];
                block[low]=v;
                block[high]=v;
            }
        }
    }
}

void PauliPanel::density(const PanelTile& tile, const double* dm, double* const* rho, bool jit)
{
    // Reinterpret a 2*ni by 2*nj native block as ni by 4*nj. The first
    // half contains alternating charge and x, the second half y and z.
    const std::vector<double>& orbitals = tile.orbitals;
    std::size_t p = 0;
    const std::size_t pair_count = tile.density.size();
    for (int j = 0; j < static_cast<int>(tile.atoms.size()); ++j)
    {
        std::size_t p_end = p;
        int min_row = tile.rows;
        int max_row = 0;
        while (p_end < pair_count && tile.density[p_end].right == j)
        {
            const PanelPair& pair = tile.density[p_end];
            if (pair.rows > 0)
            {
                min_row = std::min(min_row, pair.first);
                max_row = std::max(max_row, pair.first + pair.rows);
            }
            ++p_end;
        }
        if (min_row >= max_row)
        {
            p = p_end;
            continue;
        }
        const PanelAtom& aj = tile.atoms[j];
        const int n = aj.width;
        const int stride = 4 * n;
        const std::size_t needed = static_cast<std::size_t>(tile.rows) * static_cast<std::size_t>(stride);
        if (product.size() < needed)
        {
            product.resize(needed);
        }
        std::fill_n(product.data() + static_cast<std::size_t>(min_row) * stride,
                    static_cast<std::size_t>(max_row - min_row) * stride,
                    0.0);
        while (p < p_end)
        {
            const PanelPair& pair = tile.density[p++];
            if (pair.rows <= 0)
            {
                continue;
            }
            const PanelAtom& ai = tile.atoms[pair.left];
            const double* x = orbitals.data() + ai.start * tile.rows + pair.first * ai.width;
            dispatched += multiply(false, stride, pair.rows, ai.width, dm + 4 * pair.offset, x,
                                   product.data() + pair.first * stride, jit, kernel_cache);
        }
        for (int k = min_row; k < max_row; ++k)
        {
            const double* a = orbitals.data() + aj.start * tile.rows + k * n;
            const double* y = product.data() + k * stride;
            double v0 = 0.0;
            double vx = 0.0;
            double vy = 0.0;
            double vz = 0.0;
            for (int t = 0; t < n; ++t)
            {
                const double at = a[t];
                v0 += at * y[2 * t];
                vx += at * y[2 * t + 1];
                vy += at * y[2 * n + 2 * t];
                vz += at * y[2 * n + 2 * t + 1];
            }
            const int q = tile.index[k];
            rho[0][q] += 2.0 * v0;
            rho[1][q] += 2.0 * vx;
            rho[2][q] += 2.0 * vy;
            rho[3][q] += 2.0 * vz;
        }
    }
}

void PauliPanel::potential(const PanelTile& tile, const double* const* v, double dr3, double* target, bool jit)
{
    const std::vector<double>& orbitals = tile.orbitals;
    std::size_t p = 0;
    const std::size_t pair_count = tile.potential.size();
    for (int j = 0; j < static_cast<int>(tile.atoms.size()); ++j)
    {
        std::size_t p_end = p;
        int min_row = tile.rows;
        int max_row = 0;
        while (p_end < pair_count && tile.potential[p_end].right == j)
        {
            const PanelPair& pair = tile.potential[p_end];
            if (pair.rows > 0)
            {
                min_row = std::min(min_row, pair.first);
                max_row = std::max(max_row, pair.first + pair.rows);
            }
            ++p_end;
        }
        if (min_row >= max_row)
        {
            p = p_end;
            continue;
        }
        const PanelAtom& aj = tile.atoms[j];
        const int n = aj.width;
        const int stride = 4 * n;
        const std::size_t needed = static_cast<std::size_t>(tile.rows) * static_cast<std::size_t>(stride);
        if (product.size() < needed)
        {
            product.resize(needed);
        }
        for (int k = min_row; k < max_row; ++k)
        {
            const int q = tile.index[k];
            const double* phi = orbitals.data() + aj.start * tile.rows + k * n;
            for (int s = 0; s < 4; ++s)
            {
                double* y = product.data() + k * stride + s * n;
                const double value = v[s][q] * dr3;
                for (int t = 0; t < n; ++t)
                {
                    y[t] = phi[t] * value;
                }
            }
        }
        while (p < p_end)
        {
            const PanelPair& pair = tile.potential[p++];
            if (pair.rows <= 0)
            {
                continue;
            }
            const PanelAtom& ai = tile.atoms[pair.left];
            const double* x = orbitals.data() + ai.start * tile.rows + pair.first * ai.width;
            dispatched += multiply(true, stride, ai.width, pair.rows, product.data() + pair.first * stride, x,
                                   target + 4 * pair.offset, jit, kernel_cache);
        }
    }
}

void panel_merge_block(const std::vector<std::vector<double>>& partial, double* const* target,
                       int rows, int cols, std::size_t offset, std::size_t reverse, std::size_t size)
{
    const std::size_t base = 4 * offset;
    const bool has_reverse = reverse != size;
    const std::size_t rev_base = has_reverse ? 4 * reverse : 0;
    for (int i = 0; i < rows; ++i)
    {
        for (int s = 0; s < 4; ++s)
        {
            double* result = target[s] + i * cols;
            std::fill_n(result, cols, 0.0);
            const std::size_t fwd_row = base + static_cast<std::size_t>(4 * i + s) * cols;
            for (const std::vector<double>& v : partial)
            {
                const double* src = v.data() + fwd_row;
                for (int j = 0; j < cols; ++j)
                {
                    result[j] += src[j];
                }
                if (has_reverse)
                {
                    for (int j = 0; j < cols; ++j)
                    {
                        result[j] += v[rev_base + static_cast<std::size_t>(4 * j + s) * rows + i];
                    }
                }
            }
        }
    }
}
} // namespace ModuleGint
