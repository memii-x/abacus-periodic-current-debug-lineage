#include "actual_map_defect_jet.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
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

double norm(const Matrix& a)
{
    double value = 0.0;
    for (const Complex& z : a)
    {
        value = std::hypot(value, std::abs(z));
    }
    require(std::isfinite(value), "Nonfinite defect-jet norm");
    return value;
}

void validate(const Matrix& a, const std::size_t size)
{
    require(a.size() == size, "Invalid defect-jet matrix shape");
    for (const Complex& z : a)
    {
        require(std::isfinite(z.real()) && std::isfinite(z.imag()), "Nonfinite defect-jet matrix");
    }
}

Matrix product(const int n, const Matrix& a, const Matrix& b)
{
    Matrix result(a.size());
    BlasConnector::gemm_cm('N', 'N', n, n, n, Complex(1.0, 0.0), a.data(), n,
                           b.data(), n, Complex(0.0, 0.0), result.data(), n);
    validate(result, a.size());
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

Matrix scale(Matrix a, const double weight)
{
    for (Complex& z : a)
    {
        z *= weight;
    }
    validate(a, a.size());
    return a;
}

void symmetry(const int n, const Matrix& a, const double sign, const double tolerance)
{
    Matrix error(a.size());
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(col) * n + row;
            const std::size_t transposed = static_cast<std::size_t>(row) * n + col;
            error[index] = a[index] - sign * std::conj(a[transposed]);
        }
    }
    const double relative = norm(error) / std::max(1.0, norm(a));
    require(relative <= tolerance, "Inconsistent Hermitian root or anti-Hermitian physical jet");
}

double residual(Matrix a, const Matrix& expected)
{
    add(a, expected, -1.0);
    return norm(a) / std::max(1.0, norm(expected));
}
}

ActualMapJetDefect actual_map_defect_jet(const int n, const ActualMapJet& jet, const double tolerance)
{
    require(n > 0 && std::isfinite(tolerance) && tolerance > 0.0, "Invalid defect-jet dimension/tolerance");
    const std::size_t size = static_cast<std::size_t>(n) * n;
    for (const Matrix& matrix : jet.root_derivatives)
    {
        validate(matrix, size);
        symmetry(n, matrix, 1.0, tolerance);
    }
    for (const Matrix& matrix : jet.physical_derivatives)
    {
        validate(matrix, size);
        symmetry(n, matrix, -1.0, tolerance);
    }
    validate(jet.inverse_root, size);
    symmetry(n, jet.inverse_root, 1.0, tolerance);
    validate(jet.coefficient_generator, size);
    validate(jet.stage_quadratic_coefficient, size);
    Matrix chol(jet.root_derivatives[0]);
    const char triangle = 'U';
    int info = 0;
    zpotrf_(&triangle, &n, chol.data(), &n, &info);
    require(info == 0, "Defect-jet root is not positive definite");
    Matrix identity(size);
    for (int i = 0; i < n; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * n + i;
        identity[index] = 1.0;
    }
    const Matrix inverse_product = product(n, jet.inverse_root, jet.root_derivatives[0]);
    require(residual(inverse_product, identity) <= tolerance, "Defect-jet inverse/root mismatch");

    const double positive_weights[] = {1.0, 0.5, 0.125, 1.0 / 48};
    const double negative_weights[] = {1.0, -0.5, 0.125, -1.0 / 48};
    std::array<Matrix, 4> plus;
    std::array<Matrix, 4> minus;
    std::array<Matrix, 4> inverse;
    for (int degree = 0; degree < 4; ++degree)
    {
        plus[degree] = scale(jet.root_derivatives[degree], positive_weights[degree]);
        minus[degree] = scale(jet.root_derivatives[degree], negative_weights[degree]);
    }
    inverse[0] = jet.inverse_root;
    for (int degree = 1; degree < 4; ++degree)
    {
        Matrix sum(size);
        for (int i = 1; i <= degree; ++i)
        {
            const Matrix term = product(n, minus[i], inverse[degree - i]);
            add(sum, term, 1.0);
        }
        const Matrix left = product(n, jet.inverse_root, sum);
        inverse[degree] = scale(left, -1.0);
    }
    std::array<Matrix, 4> middle;
    middle[0] = identity;
    middle[1] = jet.coefficient_generator;
    const Matrix l2 = product(n, middle[1], middle[1]);
    const Matrix l3 = product(n, l2, middle[1]);
    middle[2] = scale(l2, 0.5);
    middle[3] = scale(l3, 0.25);
    add(middle[3], jet.stage_quadratic_coefficient, 1.0);
    std::array<Matrix, 4> raw;
    for (int degree = 0; degree < 4; ++degree)
    {
        raw[degree].resize(size);
        for (int i = 0; i <= degree; ++i)
        {
            for (int j = 0; j <= degree - i; ++j)
            {
                const Matrix left = product(n, plus[i], middle[j]);
                const Matrix term = product(n, left, inverse[degree - i - j]);
                add(raw[degree], term, 1.0);
            }
        }
    }
    const Matrix& f = jet.physical_derivatives[0];
    const Matrix f2 = product(n, f, f);
    const Matrix expected_second = scale(f2, 0.5);
    ActualMapJetDefect result;
    result.zeroth_residual = residual(raw[0], identity);
    result.first_residual = residual(raw[1], f);
    result.second_residual = residual(raw[2], expected_second);
    require(result.zeroth_residual <= tolerance && result.first_residual <= tolerance
            && result.second_residual <= tolerance, "Defect-jet leading-order stage/frame inconsistency");
    const Matrix f3 = product(n, f2, f);
    Matrix exact = scale(f3, 1.0 / 6);
    add(exact, jet.physical_derivatives[2], 1.0 / 24);
    const Matrix forward = product(n, f, jet.physical_derivatives[1]);
    const Matrix backward = product(n, jet.physical_derivatives[1], f);
    add(exact, forward, -1.0 / 12);
    add(exact, backward, 1.0 / 12);
    result.raw_cubic_coefficient = raw[3];
    result.defect = raw[3];
    add(result.defect, exact, -1.0);
    return result;
}
}
