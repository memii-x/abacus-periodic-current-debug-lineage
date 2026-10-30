#include "physical_generator_jet.h"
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
const int binomial[4][4] = {{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
const int factorial[3] = {1,1,2};

void finite(const Matrix& matrix)
{
    for (const auto& value : matrix)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::runtime_error("Nonfinite physical-generator input or result");
        }
    }
}

double norm(const Matrix& matrix)
{
    double result = 0.0;
    for (const auto& value : matrix)
    {
        const double magnitude = std::abs(value);
        result = std::hypot(result, magnitude);
    }
    if (!std::isfinite(result))
    {
        throw std::runtime_error("Physical-generator norm overflow");
    }
    return result;
}

Matrix multiply(int n, const Matrix& a, const Matrix& b)
{
    Matrix result(a.size());
    const Complex one(1.0,0.0);
    const Complex zero(0.0,0.0);
    BlasConnector::gemm_cm('N','N',n,n,n,one,a.data(),n,b.data(),n,zero,result.data(),n);
    finite(result);
    return result;
}

Matrix adjoint(int n, const Matrix& matrix)
{
    Matrix result(matrix.size());
    for (int column = 0; column < n; ++column)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(column)*n+row;
            const std::size_t other = static_cast<std::size_t>(row)*n+column;
            result[index] = std::conj(matrix[other]);
        }
    }
    return result;
}

void accumulate(Matrix& destination, const Matrix& source, const Complex& weight)
{
    for (std::size_t j = 0; j < source.size(); ++j)
    {
        destination[j] += weight * source[j];
    }
    finite(destination);
}

double symmetry_residual(int n, const Matrix& matrix, double sign)
{
    const Matrix conjugate = adjoint(n, matrix);
    Matrix delta(matrix);
    const Complex weight(sign,0.0);
    accumulate(delta,conjugate,weight);
    const double matrix_norm = norm(matrix);
    const double scale = std::max(1.0,matrix_norm);
    return norm(delta)/scale;
}

double scaled_residual(const Matrix& difference, double scale)
{
    if (!std::isfinite(scale))
    {
        throw std::runtime_error("Physical-generator residual scale overflow");
    }
    const double result = norm(difference)/std::max(1.0,scale);
    if (!std::isfinite(result))
    {
        throw std::runtime_error("Nonfinite physical-generator residual");
    }
    return result;
}

InverseMetricRootJet inverse_derivatives(int basis_size,
    const std::array<const Matrix*, 3>& roots, const Matrix& inverse_root, double tolerance)
{
    const std::size_t size = inverse_root.size();
    InverseMetricRootJet result{};
    result.derivatives[0] = inverse_root;
    const Complex minus_one(-1.0,0.0);
    const Complex one(1.0,0.0);
    for (int order = 1; order < 3; ++order)
    {
        Matrix rhs(size);
        for (int j = 1; j <= order; ++j)
        {
            const Matrix term = multiply(basis_size,*roots[j],result.derivatives[order-j]);
            const Complex weight(binomial[order][j],0.0);
            accumulate(rhs,term,weight);
        }
        const Matrix negative_rhs = multiply(basis_size,inverse_root,rhs);
        result.derivatives[order] = Matrix(size);
        accumulate(result.derivatives[order],negative_rhs,minus_one);
    }
    for (int order = 0; order < 3; ++order)
    {
        Matrix check(size);
        for (int j = 0; j <= order; ++j)
        {
            const Matrix term = multiply(basis_size,*roots[j],result.derivatives[order-j]);
            const Complex weight(binomial[order][j],0.0);
            accumulate(check,term,weight);
        }
        if (order == 0)
        {
            for (int j = 0; j < basis_size; ++j)
            {
                const std::size_t index = static_cast<std::size_t>(j)*basis_size+j;
                check[index] -= one;
            }
        }
        const double basis = basis_size;
        const double scale = std::sqrt(basis);
        result.residuals[order] = scaled_residual(check,scale);
        if (result.residuals[order] > tolerance)
        {
            throw std::runtime_error("Physical-generator inverse time-jet mismatch");
        }
    }
    return result;
}
}

InverseMetricRootJet inverse_metric_root_jet(int basis_size,
    const Matrix& root_value, const Matrix& root_first, const Matrix& root_second,
    const Matrix& inverse_root, double tolerance)
{
    if (basis_size <= 0 || !std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0)
    {
        throw std::runtime_error("Invalid inverse metric-root size or tolerance");
    }
    const std::size_t size = static_cast<std::size_t>(basis_size)*basis_size;
    const std::array<const Matrix*, 4> inputs{{&root_value,&root_first,&root_second,&inverse_root}};
    for (const auto* matrix : inputs)
    {
        if (matrix->size() != size)
        {
            throw std::runtime_error("Inverse metric-root matrix shape mismatch");
        }
        finite(*matrix);
        if (symmetry_residual(basis_size,*matrix,-1.0) > tolerance)
        {
            throw std::runtime_error("Non-Hermitian inverse metric-root input");
        }
    }
    Matrix factor(root_value);
    const char triangle = 'L';
    int info = 0;
    zpotrf_(&triangle,&basis_size,factor.data(),&basis_size,&info);
    if (info != 0)
    {
        throw std::runtime_error("Inverse metric-root value is not positive definite");
    }
    const std::array<const Matrix*, 3> roots{{&root_value,&root_first,&root_second}};
    return inverse_derivatives(basis_size,roots,inverse_root,tolerance);
}

PhysicalGeneratorJet physical_generator_jet(int basis_size,
    const std::array<std::vector<std::complex<double>>, 4>& root_derivatives,
    const std::vector<std::complex<double>>& inverse_root,
    const std::array<std::vector<std::complex<double>>, 3>& hamiltonian_derivatives_ha,
    double tolerance)
{
    if (basis_size <= 0 || !std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0)
    {
        throw std::runtime_error("Invalid physical-generator size or tolerance");
    }
    const std::size_t size = static_cast<std::size_t>(basis_size)*basis_size;
    const auto validate = [&](const Matrix& matrix) {
        if (matrix.size() != size)
        {
            throw std::runtime_error("Physical-generator matrix shape mismatch");
        }
        finite(matrix);
    };
    validate(inverse_root);
    if (symmetry_residual(basis_size,inverse_root,-1.0) > tolerance)
    {
        throw std::runtime_error("Non-Hermitian physical-generator inverse root");
    }
    for (const auto& matrix : root_derivatives)
    {
        validate(matrix);
        if (symmetry_residual(basis_size,matrix,-1.0) > tolerance)
        {
            throw std::runtime_error("Non-Hermitian physical-generator root jet");
        }
    }
    for (const auto& matrix : hamiltonian_derivatives_ha)
    {
        validate(matrix);
    }
    Matrix factor(root_derivatives[0]);
    const char triangle = 'L';
    int info = 0;
    zpotrf_(&triangle,&basis_size,factor.data(),&basis_size,&info);
    if (info != 0)
    {
        throw std::runtime_error("Physical-generator root is not positive definite");
    }
    PhysicalGeneratorJet result{};
    const std::array<const Matrix*, 3> roots{{&root_derivatives[0],&root_derivatives[1],&root_derivatives[2]}};
    const auto inverse = inverse_derivatives(basis_size,roots,inverse_root,tolerance);
    result.inverse_root_derivatives = inverse.derivatives;
    result.inverse_derivative_residuals = inverse.residuals;
    const Complex plus_i(0.0,1.0);
    const Complex minus_i(0.0,-1.0);
    for (int order = 0; order < 3; ++order)
    {
        Matrix overlap_derivative(size);
        for (int j = 0; j <= order+1; ++j)
        {
            const Matrix term = multiply(basis_size,root_derivatives[j],root_derivatives[order+1-j]);
            const Complex weight(binomial[order+1][j],0.0);
            accumulate(overlap_derivative,term,weight);
        }
        Matrix compatibility(overlap_derivative);
        const Matrix conjugate = adjoint(basis_size,hamiltonian_derivatives_ha[order]);
        accumulate(compatibility,conjugate,plus_i);
        accumulate(compatibility,hamiltonian_derivatives_ha[order],minus_i);
        const double compatibility_scale = norm(overlap_derivative)+2.0*norm(hamiltonian_derivatives_ha[order]);
        result.compatibility_residuals[order] = scaled_residual(compatibility,compatibility_scale);
        if (result.compatibility_residuals[order] > tolerance)
        {
            throw std::runtime_error("Incompatible Hamiltonian/overlap time layers");
        }
        Matrix f(size);
        for (int first = 0; first <= order; ++first)
        {
            for (int second = 0; second <= order-first; ++second)
            {
                const int third = order-first-second;
                const int multiplicity = factorial[order]/(factorial[first]*factorial[second]*factorial[third]);
                const Matrix left = multiply(basis_size,result.inverse_root_derivatives[first],hamiltonian_derivatives_ha[second]);
                const Matrix term = multiply(basis_size,left,result.inverse_root_derivatives[third]);
                const Complex weight = minus_i*static_cast<double>(multiplicity);
                accumulate(f,term,weight);
            }
            const int second = order-first;
            const Matrix connection = multiply(basis_size,root_derivatives[first+1],result.inverse_root_derivatives[second]);
            const Complex weight(binomial[order][first],0.0);
            accumulate(f,connection,weight);
        }
        result.antihermitian_residuals[order] = symmetry_residual(basis_size,f,1.0);
        if (result.antihermitian_residuals[order] > tolerance)
        {
            throw std::runtime_error("Physical-generator time jet is not anti-Hermitian");
        }
        result.physical_derivatives[order] = f;
    }
    const Matrix left = multiply(basis_size,inverse_root,hamiltonian_derivatives_ha[0]);
    const Matrix coefficient = multiply(basis_size,inverse_root,left);
    result.coefficient_generator = Matrix(size);
    accumulate(result.coefficient_generator,coefficient,minus_i);
    return result;
}
}
