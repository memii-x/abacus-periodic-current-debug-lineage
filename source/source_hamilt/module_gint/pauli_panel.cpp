#include "pauli_panel.h"
#include <algorithm>
#ifdef ABACUS_GINT_XSMM
#include <libxsmm.h>
#endif
#include "source_base/module_external/blas_connector.h"

namespace ModuleGint
{
namespace
{
bool multiply(bool transpose, int m, int n, int k, const double* a, const double* b, double* c, bool jit)
{
    // The contiguous four-channel side is the leading dimension. Only
    // the second operand is transposed in the local potential integral.
    const int ldb = transpose ? n : k;
#ifdef ABACUS_GINT_XSMM
    if (jit)
    {
        const auto shape = libxsmm_create_gemm_shape(m, n, k, m, ldb, m, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64,
                                                      LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
        const auto flags = transpose ? LIBXSMM_GEMM_FLAG_TRANS_B : LIBXSMM_GEMM_FLAG_NONE;
        const auto fn = libxsmm_dispatch_gemm(shape, flags, LIBXSMM_GEMM_PREFETCH_NONE);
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
#endif
    BlasConnector::gemm_cm('N', transpose ? 'T' : 'N', m, n, k, 1.0, a, m, b, ldb, 1.0, c, m);
    return false;
}
} // namespace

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
    const auto& orbitals = tile.orbitals;
    std::size_t p = 0;
    for (int j = 0; j < static_cast<int>(tile.atoms.size()); ++j)
    {
        const PanelAtom& aj = tile.atoms[j];
        const int n = aj.width;
        const int stride = 4 * n;
        product.assign(tile.rows*stride, 0.0);
        while (p < tile.density.size() && tile.density[p].right == j)
        {
            const auto& pair = tile.density[p++];
            const auto& ai = tile.atoms[pair.left];
            const double* x = orbitals.data()+ai.start*tile.rows+pair.first*ai.width;
            dispatched += multiply(false, stride, pair.rows, ai.width, dm+4*pair.offset, x,
                     product.data()+pair.first*stride, jit);
        }
        for (int k = 0; k < tile.rows; ++k)
        {
            const double* a = orbitals.data()+aj.start*tile.rows+k*n;
            const double* y = product.data()+k*stride;
            double v0 = 0;
            double vx = 0;
            double vy = 0;
            double vz = 0;
            for (int t = 0; t < n; ++t)
            {
                v0 += a[t]*y[2*t];
                vx += a[t]*y[2*t+1];
                vy += a[t]*y[2*n+2*t];
                vz += a[t]*y[2*n+2*t+1];
            }
            const int q = tile.index[k];
            rho[0][q] += 2*v0;
            rho[1][q] += 2*vx;
            rho[2][q] += 2*vy;
            rho[3][q] += 2*vz;
        }
    }
}

void PauliPanel::potential(const PanelTile& tile, const double* const* v, double dr3, double* target, bool jit)
{
    const auto& orbitals = tile.orbitals;
    std::size_t p = 0;
    for (int j = 0; j < static_cast<int>(tile.atoms.size()); ++j)
    {
        const auto& aj = tile.atoms[j];
        const int n = aj.width;
        const int stride = 4 * n;
        product.resize(tile.rows*stride);
        for (int k = 0; k < tile.rows; ++k)
        {
            const int q = tile.index[k];
            const double* phi = orbitals.data()+aj.start*tile.rows+k*n;
            for (int s = 0; s < 4; ++s)
            {
                double* y = product.data()+k*stride+s*n;
                const double value = v[s][q]*dr3;
                for (int t = 0; t < n; ++t)
                {
                    y[t] = phi[t]*value;
                }
            }
        }
        while (p < tile.potential.size() && tile.potential[p].right == j)
        {
            const auto& pair = tile.potential[p++];
            const auto& ai = tile.atoms[pair.left];
            const double* x = orbitals.data()+ai.start*tile.rows+pair.first*ai.width;
            dispatched += multiply(true, stride, ai.width, pair.rows, product.data()+pair.first*stride, x,
                     target+4*pair.offset, jit);
        }
    }
}

void panel_merge(const std::vector<std::vector<double>>& partial, double* const* target,
                 int rows, int cols, std::size_t offset, std::size_t reverse, std::size_t size)
{
    for (int i = 0; i < rows; ++i)
    {
        for (int s = 0; s < 4; ++s)
        {
            double* result = target[s] + offset + i * cols;
            for (int j = 0; j < cols; ++j)
            {
                double value = 0;
                for (const auto& v : partial)
                {
                    value += v[4 * offset + (4 * i + s) * cols + j];
                    if (reverse != size)
                    {
                        value += v[4 * reverse + (4 * j + s) * rows + i];
                    }
                }
                result[j] = value;
            }
        }
    }
}
} // namespace ModuleGint
