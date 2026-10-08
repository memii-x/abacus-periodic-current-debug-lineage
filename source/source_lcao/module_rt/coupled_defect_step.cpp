#include "coupled_defect_step.h"
#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

extern "C" void zgesv_(const int* n, const int* nrhs, std::complex<double>* a,
                        const int* lda, int* ipiv, std::complex<double>* b,
                        const int* ldb, int* info);
extern "C" void zgetrf_(const int* m, const int* n, std::complex<double>* a,
                         const int* lda, int* ipiv, int* info);
extern "C" void zgetrs_(const char* trans, const int* n, const int* nrhs,
                         const std::complex<double>* a, const int* lda,
                         const int* ipiv, std::complex<double>* b, const int* ldb, int* info);

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

struct CorrectionFactors
{
    Matrix cs;
    Matrix y;
};

struct PhysicalFactorization
{
    Matrix lu;
    std::vector<int> pivots;
    Matrix raw;
};

void check(const bool condition, const char* reason)
{
    if (!condition)
    {
        throw std::runtime_error(reason);
    }
}

double norm(const Matrix& matrix)
{
    double result = 0.0;
    for (const Complex value : matrix)
    {
        result = std::hypot(result, std::abs(value));
    }
    return result;
}

void validate_matrix(const Matrix& matrix, const std::size_t count)
{
    check(matrix.size() == count, "Coupled defect matrix shape mismatch");
    for (const Complex value : matrix)
    {
        check(std::isfinite(value.real()) && std::isfinite(value.imag()), "Nonfinite coupled defect input");
    }
}

Matrix multiply(const int rows, const int cols, const int inner,
                const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(rows) * cols);
    BlasConnector::gemm_cm('N', 'N', rows, cols, inner, Complex(1.0, 0.0),
                           a.data(), rows, b.data(), inner, Complex(0.0, 0.0), result.data(), rows);
    return result;
}

Matrix adjoint(const int rows, const int cols, const Matrix& matrix)
{
    Matrix result(matrix.size());
    for (int col = 0; col < cols; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            result[col + row * cols] = std::conj(matrix[row + col * rows]);
        }
    }
    return result;
}

double gram_error(const int n, const int m, const Matrix& c)
{
    const Matrix ch = adjoint(n, m, c);
    Matrix gram = multiply(m, m, n, ch, c);
    for (int i = 0; i < m; ++i)
    {
        gram[i + i * m] -= 1.0;
    }
    return norm(gram);
}

void validate_antihermitian(const int n, const Matrix& matrix, const double tolerance)
{
    Matrix residual = adjoint(n, n, matrix);
    for (std::size_t i = 0; i < matrix.size(); ++i)
    {
        residual[i] += matrix[i];
    }
    const double scale = std::max(1.0, norm(matrix));
    check(norm(residual) <= tolerance * scale, "Generator/defect is not anti-Hermitian in the common frame");
}

Matrix cayley(const int n, const int m, const Matrix& exponent, const Matrix& c)
{
    validate_matrix(exponent, exponent.size());
    Matrix lhs(exponent.size());
    Matrix rhs(exponent.size());
    for (std::size_t i = 0; i < exponent.size(); ++i)
    {
        lhs[i] = -0.5 * exponent[i];
        rhs[i] = 0.5 * exponent[i];
    }
    for (int i = 0; i < n; ++i)
    {
        lhs[i + i * n] += 1.0;
        rhs[i + i * n] += 1.0;
    }
    Matrix result = multiply(n, m, n, rhs, c);
    std::vector<int> pivots(n);
    int info = 0;
    zgesv_(&n, &m, lhs.data(), &n, pivots.data(), result.data(), &n, &info);
    check(info == 0, "Coupled defect Cayley solve failed");
    validate_matrix(result, c.size());
    return result;
}

CorrectionFactors correction(const int n, const int m, const Matrix& c, const Matrix& endpoint,
                  const Matrix& defect, const double floor)
{
    Matrix stage(c.size());
    for (std::size_t i = 0; i < c.size(); ++i)
    {
        stage[i] = 0.5 * (c[i] + endpoint[i]);
    }
    const Matrix stage_h = adjoint(n, m, stage);
    const Matrix gram = multiply(m, m, n, stage_h, stage);
    const std::vector<double> equal_weights;
    const Matrix transform = occupied_metric_transform(m, gram, equal_weights, floor, true, nullptr);
    const Matrix cs = multiply(n, m, m, stage, transform);
    const Matrix cs_h = adjoint(n, m, cs);
    Matrix y = multiply(n, m, n, defect, cs);
    const Matrix occupied_action = multiply(m, m, n, cs_h, y);
    const Matrix occupied = multiply(n, m, m, cs, occupied_action);
    for (std::size_t i = 0; i < y.size(); ++i)
    {
        y[i] = occupied[i] - y[i];
    }
    CorrectionFactors result;
    result.cs = cs;
    result.y = y;
    return result;
}

Matrix dense_candidate(const int n, const int m, const Matrix& left, const Matrix& raw_exponent,
                       const CorrectionFactors& factors, const double h_cubed)
{
    const Matrix cs_h = adjoint(n, m, factors.cs);
    const Matrix y_h = adjoint(n, m, factors.y);
    Matrix x = multiply(n, n, m, factors.y, cs_h);
    const Matrix second = multiply(n, n, m, factors.cs, y_h);
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        x[i] -= second[i];
    }
    Matrix exponent(raw_exponent);
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        exponent[i] += h_cubed * x[i];
    }
    return cayley(n, m, exponent, left);
}

Matrix physical_solve(const int n, const int columns, const PhysicalFactorization& physical, Matrix rhs)
{
    const char trans = 'N';
    int info = 0;
    zgetrs_(&trans, &n, &columns, physical.lu.data(), &n, physical.pivots.data(), rhs.data(), &n, &info);
    check(info == 0, "Physical CN triangular solve failed");
    validate_matrix(rhs, rhs.size());
    return rhs;
}

PhysicalFactorization factor_physical(const int n, const int m, const Matrix& exponent, const Matrix& left)
{
    validate_matrix(exponent, exponent.size());
    PhysicalFactorization result;
    result.lu = exponent;
    result.pivots.resize(n);
    Matrix right(exponent);
    for (std::size_t i = 0; i < exponent.size(); ++i)
    {
        result.lu[i] *= -0.5;
        right[i] *= 0.5;
    }
    for (int i = 0; i < n; ++i)
    {
        result.lu[i + i * n] += 1.0;
        right[i + i * n] += 1.0;
    }
    int info = 0;
    zgetrf_(&n, &n, result.lu.data(), &n, result.pivots.data(), &info);
    check(info == 0, "Physical CN factorization failed");
    const Matrix rhs = multiply(n, m, n, right, left);
    result.raw = physical_solve(n, m, result, rhs);
    return result;
}

Matrix low_rank_candidate(const int n, const int m, const Matrix& left,
                          const PhysicalFactorization& physical, const CorrectionFactors& factors,
                          const double h_cubed)
{
    const int rank = 2 * m;
    const double alpha = h_cubed / 2.0;
    Matrix u(static_cast<std::size_t>(n) * rank);
    Matrix vh(static_cast<std::size_t>(rank) * n);
    for (int col = 0; col < m; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const Complex cs = factors.cs[row + col * n];
            const Complex y = factors.y[row + col * n];
            u[row + col * n] = -alpha * y;
            u[row + (col + m) * n] = alpha * cs;
            vh[col + row * rank] = std::conj(cs);
            vh[col + m + row * rank] = std::conj(y);
        }
    }
    const Matrix w = physical_solve(n, rank, physical, u);
    Matrix schur = multiply(rank, rank, n, vh, w);
    for (int i = 0; i < rank; ++i)
    {
        schur[i + i * rank] += 1.0;
    }
    Matrix endpoint_sum(left);
    for (std::size_t i = 0; i < left.size(); ++i)
    {
        endpoint_sum[i] += physical.raw[i];
    }
    Matrix rhs = multiply(rank, m, n, vh, endpoint_sum);
    std::vector<int> pivots(rank);
    int info = 0;
    zgesv_(&rank, &m, schur.data(), &rank, pivots.data(), rhs.data(), &rank, &info);
    check(info == 0, "Coupled defect Woodbury solve failed");
    const Matrix change = multiply(n, m, rank, w, rhs);
    Matrix result(physical.raw);
    for (std::size_t i = 0; i < left.size(); ++i)
    {
        result[i] -= change[i];
    }
    validate_matrix(result, left.size());
    return result;
}
}

CoupledDefectStep coupled_defect_step(const int n, const int m, const Matrix& left,
                                    const Matrix& generator, const Matrix& defect,
                                    const double h, const CoupledDefectSettings& settings)
{
    check(n > 0 && m > 0 && m <= n && m <= std::numeric_limits<int>::max() / 2,
          "Invalid coupled defect dimensions");
    check(std::isfinite(h) && h != 0.0 && std::isfinite(h * h * h), "Invalid coupled defect timestep");
    check(settings.max_iterations > 0 && settings.max_iterations < std::numeric_limits<int>::max()
              && std::isfinite(settings.relative_tolerance)
              && settings.relative_tolerance > 0.0 && std::isfinite(settings.relaxation)
              && settings.relaxation > 0.0 && settings.relaxation <= 1.0
              && std::isfinite(settings.gram_floor) && settings.gram_floor > 0.0
              && std::isfinite(settings.gram_tolerance) && settings.gram_tolerance > 0.0
              && std::isfinite(settings.antihermitian_tolerance) && settings.antihermitian_tolerance > 0.0,
          "Invalid coupled defect controls");
    check(settings.solver == CoupledDefectSolver::DenseReference || settings.solver == CoupledDefectSolver::LowRank,
          "Invalid coupled defect solver");
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t packed = static_cast<std::size_t>(n) * m;
    validate_matrix(left, packed);
    validate_matrix(generator, square);
    validate_matrix(defect, square);
    validate_antihermitian(n, generator, settings.antihermitian_tolerance);
    validate_antihermitian(n, defect, settings.antihermitian_tolerance);
    check(gram_error(n, m, left) <= settings.gram_tolerance, "Left occupied columns are not orthonormal");
    Matrix raw_exponent(generator);
    for (Complex& value : raw_exponent)
    {
        value *= h;
    }
    const bool low_rank = settings.solver == CoupledDefectSolver::LowRank;
    PhysicalFactorization physical;
    Matrix endpoint;
    if (low_rank)
    {
        physical = factor_physical(n, m, raw_exponent, left);
        endpoint = physical.raw;
    }
    else
    {
        endpoint = cayley(n, m, raw_exponent, left);
    }
    int full_factorizations = 1;
    int small_factorizations = 0;
    const double tolerance = settings.relative_tolerance * std::max(1.0, norm(left));
    const double h_cubed = h * h * h;
    for (int iteration = 1; iteration <= settings.max_iterations; ++iteration)
    {
        const CorrectionFactors factors = correction(n, m, left, endpoint, defect, settings.gram_floor);
        Matrix candidate;
        if (low_rank)
        {
            candidate = low_rank_candidate(n, m, left, physical, factors, h_cubed);
            ++small_factorizations;
        }
        else
        {
            candidate = dense_candidate(n, m, left, raw_exponent, factors, h_cubed);
            ++full_factorizations;
        }
        Matrix difference(candidate.size());
        for (std::size_t i = 0; i < packed; ++i)
        {
            difference[i] = candidate[i] - endpoint[i];
        }
        const double residual = norm(difference);
        if (residual <= tolerance)
        {
            // Acceptance is measured at the endpoint that will be returned,
            // not only at the preceding under-relaxed trial.
            const CorrectionFactors accepted = correction(n, m, left, candidate, defect, settings.gram_floor);
            Matrix independent;
            if (low_rank)
            {
                independent = low_rank_candidate(n, m, left, physical, accepted, h_cubed);
                ++small_factorizations;
            }
            else
            {
                independent = dense_candidate(n, m, left, raw_exponent, accepted, h_cubed);
                ++full_factorizations;
            }
            for (std::size_t i = 0; i < packed; ++i)
            {
                difference[i] = independent[i] - candidate[i];
            }
            const double accepted_residual = norm(difference);
            if (accepted_residual > tolerance)
            {
                endpoint = candidate;
                continue;
            }
            CoupledDefectStep result;
            result.endpoint = candidate;
            result.iterations = iteration;
            result.closure_residual = accepted_residual;
            result.endpoint_gram_error = gram_error(n, m, candidate);
            result.full_factorizations = full_factorizations;
            result.small_factorizations = small_factorizations;
            check(result.endpoint_gram_error <= settings.gram_tolerance, "Accepted endpoint Gram failed");
            return result;
        }
        for (std::size_t i = 0; i < packed; ++i)
        {
            endpoint[i] += settings.relaxation * difference[i];
        }
    }
    throw std::runtime_error("Coupled endpoint/X closure failed; no accepted endpoint");
}
}
