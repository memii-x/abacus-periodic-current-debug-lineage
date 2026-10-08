#include "metric_root_jet.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void require(const bool ok, const char* message)
{
    if (!ok)
    {
        throw std::runtime_error(message);
    }
}

void validate(const Matrix& a, const std::size_t size)
{
    require(a.size() == size, "Invalid metric root-jet shape");
    for (const Complex& z : a)
    {
        require(std::isfinite(z.real()) && std::isfinite(z.imag()), "Nonfinite metric root-jet matrix");
    }
}

double norm(const Matrix& a)
{
    double result = 0.0;
    for (const Complex& z : a)
    {
        result = std::hypot(result, std::abs(z));
    }
    require(std::isfinite(result), "Metric root-jet norm overflow");
    return result;
}

Matrix product(const int n, const Matrix& a, const Matrix& b)
{
    Matrix result(a.size());
    BlasConnector::gemm_cm('N', 'N', n, n, n, Complex(1.0, 0.0), a.data(), n,
                           b.data(), n, Complex(0.0, 0.0), result.data(), n);
    validate(result, a.size());
    return result;
}

Matrix adjoint(const int n, const Matrix& a)
{
    Matrix result(a.size());
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t i = static_cast<std::size_t>(col) * n + row;
            const std::size_t j = static_cast<std::size_t>(row) * n + col;
            result[i] = std::conj(a[j]);
        }
    }
    return result;
}

void add(Matrix& a, const Matrix& b, const double weight)
{
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        a[i] += weight * b[i];
    }
    validate(a, a.size());
}

double residual(Matrix a, const Matrix& b)
{
    add(a, b, -1.0);
    return norm(a) / std::max(1.0, norm(b));
}
}

MetricRootJet metric_root_jet(const int n, const std::array<Matrix, 4>& overlap,
                              const MetricRootJetSettings& settings)
{
    require(n > 0 && n <= std::numeric_limits<int>::max() / 3
            && std::isfinite(settings.eigenvalue_floor) && settings.eigenvalue_floor > 0.0
            && std::isfinite(settings.hermitian_tolerance) && settings.hermitian_tolerance > 0.0
            && std::isfinite(settings.residual_tolerance) && settings.residual_tolerance > 0.0,
            "Invalid metric root-jet dimensions/settings");
    const std::size_t count = static_cast<std::size_t>(n) * n;
    for (const Matrix& matrix : overlap)
    {
        validate(matrix, count);
        const Matrix conjugate = adjoint(n, matrix);
        require(residual(matrix, conjugate) <= settings.hermitian_tolerance,
                "Non-Hermitian overlap time derivative");
    }
    Matrix vectors(overlap[0]);
    std::vector<double> values(n);
    const int work_size = std::max(1, 2 * n - 1);
    Matrix work(work_size);
    std::vector<double> real_work(std::max(1, 3 * n - 2));
    const char job = 'V';
    const char triangle = 'U';
    int info = 0;
    zheev_(&job, &triangle, &n, vectors.data(), &n, values.data(), work.data(), &work_size, real_work.data(), &info);
    require(info == 0 && std::isfinite(values.front()) && std::isfinite(values.back())
            && values.front() > settings.eigenvalue_floor, "Metric root-jet eigensolve/positivity failed");
    std::vector<double> roots(n);
    Matrix scaled(vectors);
    Matrix inverse_scaled(vectors);
    for (int col = 0; col < n; ++col)
    {
        roots[col] = std::sqrt(values[col]);
        for (int row = 0; row < n; ++row)
        {
            const std::size_t i = static_cast<std::size_t>(col) * n + row;
            scaled[i] *= roots[col];
            inverse_scaled[i] /= roots[col];
        }
    }
    const Matrix vh = adjoint(n, vectors);
    MetricRootJet result;
    result.eigensolves = 1;
    result.derivatives[0] = product(n, scaled, vh);
    result.inverse_root = product(n, inverse_scaled, vh);
    const auto sylvester = [&](const Matrix& rhs) {
        const Matrix left = product(n, vh, rhs);
        Matrix projected = product(n, left, vectors);
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                const std::size_t i = static_cast<std::size_t>(col) * n + row;
                projected[i] /= roots[row] + roots[col];
            }
        }
        const Matrix back_left = product(n, vectors, projected);
        return product(n, back_left, vh);
    };
    result.derivatives[1] = sylvester(overlap[1]);
    const Matrix first_square = product(n, result.derivatives[1], result.derivatives[1]);
    Matrix second_rhs(overlap[2]);
    add(second_rhs, first_square, -2.0);
    result.derivatives[2] = sylvester(second_rhs);
    const Matrix first_second = product(n, result.derivatives[1], result.derivatives[2]);
    const Matrix second_first = product(n, result.derivatives[2], result.derivatives[1]);
    Matrix third_rhs(overlap[3]);
    add(third_rhs, first_second, -3.0);
    add(third_rhs, second_first, -3.0);
    result.derivatives[3] = sylvester(third_rhs);

    for (int order = 0; order < 4; ++order)
    {
        Matrix reconstructed = product(n, result.derivatives[0], result.derivatives[order]);
        if (order > 0)
        {
            const Matrix right = product(n, result.derivatives[order], result.derivatives[0]);
            add(reconstructed, right, 1.0);
        }
        if (order == 2)
        {
            add(reconstructed, first_square, 2.0);
        }
        if (order == 3)
        {
            add(reconstructed, first_second, 3.0);
            add(reconstructed, second_first, 3.0);
        }
        result.reconstruction_residuals[order] = residual(reconstructed, overlap[order]);
        require(result.reconstruction_residuals[order] <= settings.residual_tolerance,
                "Metric root-jet derivative reconstruction failed");
        const Matrix conjugate = adjoint(n, result.derivatives[order]);
        require(residual(result.derivatives[order], conjugate) <= settings.hermitian_tolerance,
                "Metric root-jet derivative symmetry failed");
    }
    Matrix identity(count);
    for (int i = 0; i < n; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * n + i;
        identity[index] = 1.0;
    }
    const Matrix inverse_product = product(n, result.inverse_root, result.derivatives[0]);
    result.inverse_residual = residual(inverse_product, identity);
    require(result.inverse_residual <= settings.residual_tolerance, "Metric root-jet inverse reconstruction failed");
    return result;
}
}
