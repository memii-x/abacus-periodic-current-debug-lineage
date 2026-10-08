#include "metric_connection.h"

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

double norm(const Matrix& a)
{
    double result = 0.0;
    for (const Complex& value : a)
    {
        result = std::hypot(result, std::abs(value));
    }
    if (!std::isfinite(result))
    {
        throw std::runtime_error("Metric connection norm overflow");
    }
    return result;
}

void finite(const Matrix& a)
{
    for (const Complex& value : a)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::invalid_argument("Nonfinite metric connection input or intermediate");
        }
    }
}

Matrix adjoint(const int n, const Matrix& a)
{
    Matrix result(a.size());
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t target = static_cast<std::size_t>(col) * n + row;
            const std::size_t source = static_cast<std::size_t>(row) * n + col;
            result[target] = std::conj(a[source]);
        }
    }
    return result;
}

Matrix multiply(const int n, const Matrix& a, const Matrix& b)
{
    Matrix result(a.size(), Complex(0.0, 0.0));
    BlasConnector::gemm_cm('N', 'N', n, n, n, Complex(1.0, 0.0), a.data(), n,
                           b.data(), n, Complex(0.0, 0.0), result.data(), n);
    finite(result);
    return result;
}

Matrix combine(const Matrix& a, const Matrix& b, const double sign)
{
    Matrix result(a.size());
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        result[i] = a[i] + sign * b[i];
    }
    finite(result);
    return result;
}

void hermitian(const int n, const Matrix& a, const double tolerance)
{
    const Matrix conjugate = adjoint(n, a);
    const Matrix difference = combine(a, conjugate, -1.0);
    const double relative = norm(difference) / std::max(1.0, norm(a));
    if (relative > tolerance)
    {
        throw std::invalid_argument("Non-Hermitian metric or metric derivative");
    }
}

double relative_residual(const Matrix& difference, const double scale)
{
    if (!std::isfinite(scale))
    {
        throw std::runtime_error("Metric connection residual scale overflow");
    }
    const double value = norm(difference) / std::max(1.0, scale);
    if (!std::isfinite(value))
    {
        throw std::runtime_error("Nonfinite metric connection residual");
    }
    return value;
}
}

MetricConnection metric_connection(
    const int basis_size,
    const Matrix& metric,
    const Matrix& metric_derivative,
    const Matrix& coefficient_generator,
    const MetricConnectionSettings& settings)
{
    if (basis_size <= 0 || basis_size > std::numeric_limits<int>::max() / 3
        || !std::isfinite(settings.eigenvalue_floor) || settings.eigenvalue_floor <= 0.0
        || !std::isfinite(settings.hermitian_tolerance) || settings.hermitian_tolerance <= 0.0
        || !std::isfinite(settings.residual_tolerance) || settings.residual_tolerance <= 0.0)
    {
        throw std::invalid_argument("Invalid metric connection dimension or settings");
    }
    const std::size_t count = static_cast<std::size_t>(basis_size) * basis_size;
    if (metric.size() != count || metric_derivative.size() != count || coefficient_generator.size() != count)
    {
        throw std::invalid_argument("Invalid metric connection matrix shape");
    }
    finite(metric);
    finite(metric_derivative);
    finite(coefficient_generator);
    hermitian(basis_size, metric, settings.hermitian_tolerance);
    hermitian(basis_size, metric_derivative, settings.hermitian_tolerance);

    Matrix eigenvectors(metric);
    std::vector<double> eigenvalues(basis_size);
    const int workspace_size = std::max(1, 2 * basis_size - 1);
    Matrix workspace(workspace_size);
    std::vector<double> real_workspace(std::max(1, 3 * basis_size - 2));
    const char job = 'V';
    const char triangle = 'U';
    int info = 0;
    zheev_(&job, &triangle, &basis_size, eigenvectors.data(), &basis_size, eigenvalues.data(),
           workspace.data(), &workspace_size, real_workspace.data(), &info);
    if (info != 0 || !std::isfinite(eigenvalues.front()) || !std::isfinite(eigenvalues.back())
        || eigenvalues.front() <= settings.eigenvalue_floor)
    {
        throw std::runtime_error("Metric connection eigensolve failed or metric is not positive definite");
    }
    std::vector<double> roots(basis_size);
    Matrix scaled(eigenvectors);
    Matrix inverse_scaled(eigenvectors);
    for (int col = 0; col < basis_size; ++col)
    {
        roots[col] = std::sqrt(eigenvalues[col]);
        for (int row = 0; row < basis_size; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(col) * basis_size + row;
            scaled[index] *= roots[col];
            inverse_scaled[index] /= roots[col];
        }
    }
    const Matrix eigenvectors_adjoint = adjoint(basis_size, eigenvectors);
    MetricConnection result;
    result.root = multiply(basis_size, scaled, eigenvectors_adjoint);
    result.inverse_root = multiply(basis_size, inverse_scaled, eigenvectors_adjoint);
    result.smallest_eigenvalue = eigenvalues.front();
    result.largest_eigenvalue = eigenvalues.back();

    const Matrix derivative_times_vectors = multiply(basis_size, metric_derivative, eigenvectors);
    Matrix derivative_eigenbasis = multiply(basis_size, eigenvectors_adjoint, derivative_times_vectors);
    for (int col = 0; col < basis_size; ++col)
    {
        for (int row = 0; row < basis_size; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(col) * basis_size + row;
            derivative_eigenbasis[index] /= roots[row] + roots[col];
        }
    }
    const Matrix derivative_left = multiply(basis_size, eigenvectors, derivative_eigenbasis);
    result.root_derivative = multiply(basis_size, derivative_left, eigenvectors_adjoint);

    const Matrix root_square = multiply(basis_size, result.root, result.root);
    const Matrix root_difference = combine(root_square, metric, -1.0);
    result.root_residual = relative_residual(root_difference, norm(metric));
    const Matrix root_derivative_left = multiply(basis_size, result.root, result.root_derivative);
    const Matrix root_derivative_right = multiply(basis_size, result.root_derivative, result.root);
    const Matrix sylvester_sum = combine(root_derivative_left, root_derivative_right, 1.0);
    const Matrix sylvester_difference = combine(sylvester_sum, metric_derivative, -1.0);
    result.sylvester_residual = relative_residual(sylvester_difference, norm(metric_derivative));

    const Matrix lc_adjoint = adjoint(basis_size, coefficient_generator);
    const Matrix compatibility_left = multiply(basis_size, lc_adjoint, metric);
    const Matrix compatibility_right = multiply(basis_size, metric, coefficient_generator);
    const Matrix compatibility_sum = combine(compatibility_left, compatibility_right, 1.0);
    const Matrix compatibility_total = combine(compatibility_sum, metric_derivative, 1.0);
    const double compatibility_scale = norm(compatibility_left) + norm(compatibility_right) + norm(metric_derivative);
    result.compatibility_residual = relative_residual(compatibility_total, compatibility_scale);

    const Matrix generator_left = multiply(basis_size, result.root, coefficient_generator);
    const Matrix physical_left = multiply(basis_size, generator_left, result.inverse_root);
    const Matrix physical_connection = multiply(basis_size, result.root_derivative, result.inverse_root);
    result.physical_generator = combine(physical_left, physical_connection, 1.0);
    const Matrix physical_adjoint = adjoint(basis_size, result.physical_generator);
    const Matrix physical_sum = combine(result.physical_generator, physical_adjoint, 1.0);
    result.antihermitian_residual = relative_residual(physical_sum, norm(result.physical_generator));
    if (result.root_residual > settings.residual_tolerance
        || result.sylvester_residual > settings.residual_tolerance
        || result.compatibility_residual > settings.residual_tolerance
        || result.antihermitian_residual > settings.residual_tolerance)
    {
        throw std::runtime_error("Metric connection compatibility or reconstruction failed");
    }
    return result;
}
}
