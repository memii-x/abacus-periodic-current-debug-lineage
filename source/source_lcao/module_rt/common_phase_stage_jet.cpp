#include "common_phase_stage_jet.h"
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

void finite(const Matrix& matrix)
{
    for (const auto& value : matrix)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::runtime_error("Nonfinite common-phase stage input or result");
        }
    }
}

double norm(const Matrix& matrix)
{
    double result = 0.0;
    for (const auto& value : matrix)
    {
        result = std::hypot(result, std::abs(value));
    }
    if (!std::isfinite(result))
    {
        throw std::runtime_error("Common-phase stage norm overflow");
    }
    return result;
}

void hermitian(int n, const Matrix& matrix, double tolerance)
{
    Matrix delta(matrix.size());
    for (int column = 0; column < n; ++column)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(column) * n + row;
            const std::size_t transposed = static_cast<std::size_t>(row) * n + column;
            delta[index] = matrix[index] - std::conj(matrix[transposed]);
        }
    }
    finite(delta);
    const double residual = norm(delta) / std::max(1.0, norm(matrix));
    if (residual > tolerance)
    {
        throw std::runtime_error("Non-Hermitian common-phase overlap or shift");
    }
}

Matrix multiply(int n, const Matrix& a, const Matrix& b)
{
    Matrix result(a.size());
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'N', n, n, n, one, a.data(), n, b.data(), n, zero, result.data(), n);
    finite(result);
    return result;
}
}

CommonPhaseStageJet common_phase_stage_jet(int basis_size,
    const CommonPhaseStageInput& input, double tolerance)
{
    if (basis_size <= 0 || !std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0)
    {
        throw std::runtime_error("Invalid common-phase stage size or tolerance");
    }
    const std::size_t size = static_cast<std::size_t>(basis_size) * basis_size;
    for (const Matrix* matrix : {&input.overlap, &input.inverse_overlap, &input.hamiltonian_ha,
        &input.overlap_phase_shift, &input.hamiltonian_phase_shift,
        &input.fixed_phase_hamiltonian_second_derivative})
    {
        if (matrix->size() != size)
        {
            throw std::runtime_error("Common-phase stage matrix shape mismatch");
        }
        finite(*matrix);
    }
    hermitian(basis_size, input.overlap, tolerance);
    hermitian(basis_size, input.inverse_overlap, tolerance);
    hermitian(basis_size, input.overlap_phase_shift, tolerance);
    Matrix factor = input.overlap;
    const char triangle = 'L';
    int info = 0;
    zpotrf_(&triangle, &basis_size, factor.data(), &basis_size, &info);
    if (info != 0)
    {
        throw std::runtime_error("Common-phase overlap is not positive definite");
    }
    CommonPhaseStageJet result;
    Matrix inverse_check = multiply(basis_size, input.overlap, input.inverse_overlap);
    for (int j = 0; j < basis_size; ++j)
    {
        const std::size_t index = static_cast<std::size_t>(j) * basis_size + j;
        inverse_check[index] -= Complex(1.0, 0.0);
    }
    result.inverse_residual = norm(inverse_check) / std::sqrt(static_cast<double>(basis_size));
    if (result.inverse_residual > tolerance)
    {
        throw std::runtime_error("Common-phase overlap inverse mismatch");
    }
    result.coefficient_generator = multiply(basis_size, input.inverse_overlap, input.hamiltonian_ha);
    const Complex minus_i(0.0, -1.0);
    for (auto& value : result.coefficient_generator)
    {
        value *= minus_i;
    }
    Matrix curvature(size);
    for (std::size_t j = 0; j < size; ++j)
    {
        curvature[j] = minus_i * (input.fixed_phase_hamiltonian_second_derivative[j]
            - input.hamiltonian_phase_shift[j]);
    }
    finite(curvature);
    // S_s=S-h^2 shift_S/8: the inverse variation has a PLUS sign.
    const Matrix inverse_variation = multiply(basis_size, input.overlap_phase_shift, result.coefficient_generator);
    for (std::size_t j = 0; j < size; ++j)
    {
        curvature[j] += inverse_variation[j];
        curvature[j] /= 8.0;
    }
    finite(curvature);
    result.stage_quadratic_coefficient = multiply(basis_size, input.inverse_overlap, curvature);
    return result;
}
}
