#include "k_owner_dense.h"

#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"

#include <cmath>
#include <stdexcept>
#include <string>

#ifndef MKL_ILP64
// The experimental dense owner uses the LP64 driver. The ILP64 build keeps
// the established ScaLAPACK path until its serial driver is supported.
extern "C" void zgesv_(const int*, const int*, std::complex<double>*, const int*, int*,
                       std::complex<double>*, const int*, int*);
#endif

namespace module_rt
{
DenseKWorkspace::DenseKWorkspace(int basis, int occupied) : n(basis), bands(occupied)
{
    if (n <= 0 || bands <= 0 || bands > n)
    {
        throw std::invalid_argument("Invalid dense k dimensions");
    }
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t block = static_cast<std::size_t>(n) * bands;
    input.resize(6 * square + block);
    result.resize(block);
    rhs.resize(block);
    tmp.resize(block);
    gram.resize(static_cast<std::size_t>(bands) * bands);
    pivots.resize(n);
}

void DenseKWorkspace::propagate(double dt_au, double* energy_ry)
{
    propagate_bound(dt_au, energy_ry, nullptr);
}

void DenseKWorkspace::propagate_bound(double dt_au, double* energy_ry, const Scalar* fixed)
{
#ifdef MKL_ILP64
    throw std::logic_error("Dense k propagation requires an LP64 LAPACK driver");
#else
    const std::size_t square = static_cast<std::size_t>(n) * n;
    Scalar* a = input.data();
    Scalar* b = a + square;
    const Scalar* end_h = b + square;
    const Scalar* end_s = fixed ? fixed + square : end_h + square;
    const Scalar* left_h = end_s + square;
    const Scalar* left_s = input.data() + 5 * square;
    const Scalar* left_c = fixed ? fixed + 3 * square : left_s + square;

    // The Ry Hamiltonian contributes dt_au/4 times its midpoint average.
    // Both left operators already use this interval's propagation phase.
    const Scalar alpha(0.0, 0.125 * dt_au);
    for (std::size_t j = 0; j < square; ++j)
    {
        const Scalar h = alpha * (left_h[j] + a[j]);
        const Scalar s = fixed ? fixed[j] : 0.5 * (left_s[j] + b[j]);
        a[j] = s + h;
        b[j] = s - h;
    }

    const Scalar one(1.0, 0.0);
    const Scalar zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'N', n, bands, n, one, b, n, left_c, n, zero, rhs.data(), n);
    int info = 0;
    zgesv_(&n, &bands, a, &n, pivots.data(), rhs.data(), &n, &info);
    if (info != 0)
    {
        const std::string message = "Dense k CN ZGESV info=" + std::to_string(info);
        throw std::runtime_error(message);
    }

    BlasConnector::gemm_cm('N', 'N', n, bands, n, one, end_s, n, rhs.data(), n, zero, tmp.data(), n);
    BlasConnector::gemm_cm('C', 'N', bands, bands, n, one, rhs.data(), n, tmp.data(), n, zero, gram.data(), bands);
    const std::vector<double> equal_weights;
    const auto transform = occupied_metric_transform(bands, gram, equal_weights, 1.0e-12, true, nullptr);
    BlasConnector::gemm_cm('N', 'N', n, bands, bands, one, rhs.data(), n, transform.data(), bands,
                           zero, result.data(), n);

    // The caller excludes Eij output. Only its real diagonal is consumed.
    BlasConnector::gemm_cm('N', 'N', n, bands, n, one, end_h, n, result.data(), n, zero, tmp.data(), n);
    for (int j = 0; j < bands; ++j)
    {
        double e = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const std::size_t p = static_cast<std::size_t>(j) * n + i;
            e += (std::conj(result[p]) * tmp[p]).real();
        }
        energy_ry[j] = e;
    }
#endif
}
}
