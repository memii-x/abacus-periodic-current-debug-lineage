#include "actual_map_defect_step.h"
#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

extern "C" void zgesv_(const int* n, const int* nrhs, std::complex<double>* a,
                        const int* lda, int* ipiv, std::complex<double>* b, const int* ldb, int* info);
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

struct Factors
{
    Matrix cs;
    Matrix y;
};

struct PhysicalCN
{
    Matrix lu;
    std::vector<int> pivots;
    Matrix raw_coefficients;
    double backward_error = 0.0;
};

void require(const bool ok, const char* message)
{
    if (!ok)
    {
        throw std::runtime_error(message);
    }
}

void validate(const Matrix& a, const std::size_t size)
{
    require(a.size() == size, "Actual-map matrix shape mismatch");
    for (const Complex& value : a)
    {
        require(std::isfinite(value.real()) && std::isfinite(value.imag()), "Nonfinite actual-map matrix");
    }
}

double norm(const Matrix& a)
{
    double result = 0.0;
    for (const Complex& value : a)
    {
        result = std::hypot(result, std::abs(value));
    }
    require(std::isfinite(result), "Actual-map norm overflow");
    return result;
}

Matrix multiply(const int rows, const int cols, const int inner, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(rows) * cols);
    BlasConnector::gemm_cm('N', 'N', rows, cols, inner, Complex(1.0, 0.0), a.data(), rows,
                           b.data(), inner, Complex(0.0, 0.0), result.data(), rows);
    validate(result, result.size());
    return result;
}

Matrix adjoint(const int rows, const int cols, const Matrix& a)
{
    Matrix result(a.size());
    for (int col = 0; col < cols; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            const std::size_t target = static_cast<std::size_t>(row) * cols + col;
            const std::size_t source = static_cast<std::size_t>(col) * rows + row;
            result[target] = std::conj(a[source]);
        }
    }
    return result;
}

Matrix difference(const Matrix& a, const Matrix& b)
{
    Matrix result(a.size());
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        result[i] = a[i] - b[i];
    }
    validate(result, result.size());
    return result;
}

void remove_identity(const int n, Matrix& a)
{
    for (int i = 0; i < n; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * n + i;
        a[index] -= 1.0;
    }
}

void validate_pair(const int n, const Matrix& root, const Matrix& inverse, const double tolerance)
{
    const std::size_t count = static_cast<std::size_t>(n) * n;
    validate(root, count);
    validate(inverse, count);
    const Matrix root_adjoint = adjoint(n, n, root);
    const Matrix inverse_adjoint = adjoint(n, n, inverse);
    const Matrix root_difference = difference(root, root_adjoint);
    const Matrix inverse_difference = difference(inverse, inverse_adjoint);
    require(norm(root_difference) <= tolerance * std::max(1.0, norm(root)), "Root is not Hermitian");
    require(norm(inverse_difference) <= tolerance * std::max(1.0, norm(inverse)), "Inverse root is not Hermitian");
    Matrix product = multiply(n, n, n, root, inverse);
    remove_identity(n, product);
    const double identity_norm = std::sqrt(static_cast<double>(n));
    require(norm(product) <= tolerance * identity_norm, "Inconsistent root/inverse pair");
    product = multiply(n, n, n, inverse, root);
    remove_identity(n, product);
    require(norm(product) <= tolerance * identity_norm, "Inconsistent inverse/root pair");
    Matrix chol(root);
    const char triangle = 'U';
    int info = 0;
    zpotrf_(&triangle, &n, chol.data(), &n, &info);
    require(info == 0, "Root is not positive definite");
}

double gram_error(const int n, const int m, const Matrix& q)
{
    const Matrix qh = adjoint(n, m, q);
    Matrix gram = multiply(m, m, n, qh, q);
    remove_identity(m, gram);
    return norm(gram);
}

Matrix normalize(const int n, const int m, const Matrix& q, const double floor)
{
    const Matrix qh = adjoint(n, m, q);
    const Matrix gram = multiply(m, m, n, qh, q);
    const std::vector<double> equal_weights;
    const Matrix transform = occupied_metric_transform(m, gram, equal_weights, floor, true, nullptr);
    return multiply(n, m, m, q, transform);
}

Factors factors(const int n, const int m, const Matrix& left, const Matrix& endpoint,
                const Matrix& k, const double floor)
{
    Matrix midpoint(left.size());
    for (std::size_t i = 0; i < left.size(); ++i)
    {
        midpoint[i] = 0.5 * (left[i] + endpoint[i]);
    }
    Factors result;
    result.cs = normalize(n, m, midpoint, floor);
    const Matrix csh = adjoint(n, m, result.cs);
    const Matrix kc = multiply(n, m, n, k, result.cs);
    const Matrix occupied_action = multiply(m, m, n, csh, kc);
    const Matrix occupied = multiply(n, m, m, result.cs, occupied_action);
    result.y = difference(occupied, kc);
    return result;
}

double verify_cn(const int n, const int columns, const Matrix& initial, const Matrix& solution,
                 const Matrix& exponent, const Matrix& u, const Matrix& vh, const int rank,
                 const Matrix& stage_root, const double tolerance)
{
    Matrix sum(initial);
    for (std::size_t i = 0; i < sum.size(); ++i)
    {
        sum[i] += solution[i];
    }
    const Matrix action = multiply(n, columns, n, exponent, sum);
    Matrix residual = difference(solution, initial);
    for (std::size_t i = 0; i < residual.size(); ++i)
    {
        residual[i] -= 0.5 * action[i];
    }
    if (rank > 0)
    {
        const Matrix small = multiply(rank, columns, n, vh, sum);
        const Matrix update = multiply(n, columns, rank, u, small);
        for (std::size_t i = 0; i < residual.size(); ++i)
        {
            residual[i] += update[i]; // UVh=-h^3 X_coefficient/2
        }
    }
    const Matrix physical_residual = multiply(n, columns, n, stage_root, residual);
    const Matrix physical_initial = multiply(n, columns, n, stage_root, initial);
    const Matrix physical_solution = multiply(n, columns, n, stage_root, solution);
    const double scale = norm(physical_initial) + norm(physical_solution);
    require(std::isfinite(scale), "Actual-map linear residual scale overflow");
    const double error = norm(physical_residual) / std::max(1.0, scale);
    require(error <= tolerance, "Actual-map CN backward residual failed");
    return error;
}

Matrix cn_solve(const int n, const int columns, const Matrix& exponent, const Matrix& initial,
                const Matrix& stage_root, const double tolerance, double& backward_error)
{
    validate(exponent, exponent.size());
    Matrix lhs(exponent);
    Matrix rhs(exponent);
    for (std::size_t i = 0; i < exponent.size(); ++i)
    {
        lhs[i] *= -0.5;
        rhs[i] *= 0.5;
    }
    for (int i = 0; i < n; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * n + i;
        lhs[index] += 1.0;
        rhs[index] += 1.0;
    }
    Matrix result = multiply(n, columns, n, rhs, initial);
    std::vector<int> pivots(n);
    int info = 0;
    zgesv_(&n, &columns, lhs.data(), &n, pivots.data(), result.data(), &n, &info);
    require(info == 0, "Actual-map CN solve failed");
    validate(result, initial.size());
    const Matrix empty;
    backward_error = verify_cn(n, columns, initial, result, exponent, empty, empty, 0, stage_root, tolerance);
    return result;
}

Matrix dense_candidate(const int n, const int m, const Matrix& initial, const Matrix& exponent,
                       const Factors& factor, const ActualMapFrames& frames, const double h3,
                       const double tolerance, double& backward_error)
{
    const Matrix csh = adjoint(n, m, factor.cs);
    const Matrix yh = adjoint(n, m, factor.y);
    const Matrix first = multiply(n, n, m, factor.y, csh);
    const Matrix second = multiply(n, n, m, factor.cs, yh);
    const Matrix x = difference(first, second);
    const Matrix x_left = multiply(n, n, n, frames.stage_inverse_root, x);
    const Matrix x_coefficient = multiply(n, n, n, x_left, frames.stage_root);
    Matrix corrected(exponent);
    for (std::size_t i = 0; i < corrected.size(); ++i)
    {
        corrected[i] += h3 * x_coefficient[i];
    }
    return cn_solve(n, m, corrected, initial, frames.stage_root, tolerance, backward_error);
}

Matrix triangular_solve(const int n, const int columns, const PhysicalCN& physical, Matrix rhs)
{
    const char trans = 'N';
    int info = 0;
    zgetrs_(&trans, &n, &columns, physical.lu.data(), &n, physical.pivots.data(), rhs.data(), &n, &info);
    require(info == 0, "Actual-map physical triangular solve failed");
    validate(rhs, rhs.size());
    return rhs;
}

PhysicalCN factor_cn(const int n, const int m, const Matrix& exponent, const Matrix& initial,
                     const Matrix& stage_root, const double tolerance)
{
    PhysicalCN result;
    result.lu = exponent;
    result.pivots.resize(n);
    Matrix rhs(exponent);
    for (std::size_t i = 0; i < exponent.size(); ++i)
    {
        result.lu[i] *= -0.5;
        rhs[i] *= 0.5;
    }
    for (int i = 0; i < n; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * n + i;
        result.lu[index] += 1.0;
        rhs[index] += 1.0;
    }
    int info = 0;
    zgetrf_(&n, &n, result.lu.data(), &n, result.pivots.data(), &info);
    require(info == 0, "Actual-map physical factorization failed");
    const Matrix initial_rhs = multiply(n, m, n, rhs, initial);
    result.raw_coefficients = triangular_solve(n, m, result, initial_rhs);
    const Matrix empty;
    result.backward_error = verify_cn(n, m, initial, result.raw_coefficients, exponent, empty, empty, 0,
                                      stage_root, tolerance);
    return result;
}

Matrix low_rank_candidate(const int n, const int m, const Matrix& initial, const Matrix& exponent,
                          const PhysicalCN& physical, const Factors& factor, const ActualMapFrames& frames,
                          const double h3, const double tolerance, double& backward_error)
{
    const int rank = 2 * m;
    Matrix uq(static_cast<std::size_t>(n) * rank);
    Matrix vqh(static_cast<std::size_t>(rank) * n);
    const double alpha = h3 / 2.0;
    for (int col = 0; col < m; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t source = static_cast<std::size_t>(col) * n + row;
            const std::size_t other = static_cast<std::size_t>(col + m) * n + row;
            uq[source] = -alpha * factor.y[source];
            uq[other] = alpha * factor.cs[source];
            const std::size_t target = static_cast<std::size_t>(row) * rank + col;
            vqh[target] = std::conj(factor.cs[source]);
            vqh[target + m] = std::conj(factor.y[source]);
        }
    }
    const Matrix u = multiply(n, rank, n, frames.stage_inverse_root, uq);
    const Matrix vh = multiply(rank, n, n, vqh, frames.stage_root);
    const Matrix w = triangular_solve(n, rank, physical, u);
    Matrix schur = multiply(rank, rank, n, vh, w);
    for (int i = 0; i < rank; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * rank + i;
        schur[index] += 1.0;
    }
    Matrix endpoint_sum(initial);
    for (std::size_t i = 0; i < initial.size(); ++i)
    {
        endpoint_sum[i] += physical.raw_coefficients[i];
    }
    Matrix rhs = multiply(rank, m, n, vh, endpoint_sum);
    std::vector<int> pivots(rank);
    int info = 0;
    zgesv_(&rank, &m, schur.data(), &rank, pivots.data(), rhs.data(), &rank, &info);
    require(info == 0, "Actual-map small Woodbury solve failed");
    const Matrix change = multiply(n, m, rank, w, rhs);
    Matrix solution = difference(physical.raw_coefficients, change);
    backward_error = verify_cn(n, m, initial, solution, exponent, u, vh, rank, frames.stage_root, tolerance);
    return solution;
}
}

ActualMapDefectStep actual_map_defect_step(const int n, const int m, const Matrix& left,
    const Matrix& generator, const Matrix& defect, const ActualMapFrames& frames,
    const double h, const ActualMapDefectSettings& settings)
{
    require(n > 0 && m > 0 && m <= n && m <= std::numeric_limits<int>::max() / 3,
            "Invalid actual-map dimensions");
    require(std::isfinite(h) && h != 0.0 && std::isfinite(h * h * h), "Invalid actual-map timestep");
    require(settings.max_iterations > 0 && settings.max_iterations < std::numeric_limits<int>::max()
            && std::isfinite(settings.relative_tolerance) && settings.relative_tolerance > 0.0
            && std::isfinite(settings.relaxation) && settings.relaxation > 0.0 && settings.relaxation <= 1.0
            && std::isfinite(settings.gram_floor) && settings.gram_floor > 0.0
            && std::isfinite(settings.gram_tolerance) && settings.gram_tolerance > 0.0
            && std::isfinite(settings.frame_tolerance) && settings.frame_tolerance > 0.0,
            "Invalid actual-map settings");
    require(std::isfinite(settings.linear_tolerance) && settings.linear_tolerance > 0.0,
            "Invalid actual-map linear tolerance");
    require(settings.solver == ActualMapDefectSolver::DenseReference || settings.solver == ActualMapDefectSolver::LowRank,
            "Invalid actual-map solver");
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t packed = static_cast<std::size_t>(n) * m;
    validate(left, packed);
    validate(generator, square);
    validate(defect, square);
    validate_pair(n, frames.left_root, frames.left_inverse_root, settings.frame_tolerance);
    validate_pair(n, frames.right_root, frames.right_inverse_root, settings.frame_tolerance);
    validate_pair(n, frames.stage_root, frames.stage_inverse_root, settings.frame_tolerance);
    require(gram_error(n, m, left) <= settings.gram_tolerance, "Actual-map left Q is not orthonormal");

    const Matrix initial = multiply(n, m, n, frames.left_inverse_root, left);
    Matrix exponent(generator);
    for (Complex& value : exponent)
    {
        value *= h;
    }
    validate(exponent, square);
    const bool low_rank = settings.solver == ActualMapDefectSolver::LowRank;
    PhysicalCN physical;
    Matrix raw;
    double backward_error = 0.0;
    if (low_rank)
    {
        physical = factor_cn(n, m, exponent, initial, frames.stage_root, settings.linear_tolerance);
        raw = physical.raw_coefficients;
        backward_error = physical.backward_error;
    }
    else
    {
        raw = cn_solve(n, m, exponent, initial, frames.stage_root, settings.linear_tolerance, backward_error);
    }
    const Matrix raw_q = multiply(n, m, n, frames.right_root, raw);
    Matrix endpoint = normalize(n, m, raw_q, settings.gram_floor);
    ActualMapDefectStep result;
    result.full_cn_factorizations = 1;
    result.root_cholesky_checks = 3;
    result.max_cn_backward_error = backward_error;
    bool exact_zero_defect = true;
    for (const Complex& value : defect)
    {
        if (value != Complex(0.0, 0.0))
        {
            exact_zero_defect = false;
            break;
        }
    }
    if (exact_zero_defect)
    {
        // No correction frame is needed for the raw map. In particular,
        // antipodal endpoints can have a singular arithmetic midpoint even
        // when the CN solve and endpoint Lowdin are both well-defined.
        result.endpoint = endpoint;
        result.iterations = 0;
        result.closure_residual = 0.0;
        result.endpoint_gram_error = gram_error(n, m, endpoint);
        require(result.endpoint_gram_error <= settings.gram_tolerance, "Actual-map endpoint Gram failed");
        return result;
    }
    const double tolerance = settings.relative_tolerance * std::max(1.0, norm(left));
    const double h3 = h * h * h;
    const auto candidate_for = [&](const Factors& factor) {
        Matrix coefficients;
        double candidate_backward_error = 0.0;
        if (low_rank)
        {
            coefficients = low_rank_candidate(n, m, initial, exponent, physical, factor, frames, h3,
                                              settings.linear_tolerance, candidate_backward_error);
            ++result.small_factorizations;
        }
        else
        {
            coefficients = dense_candidate(n, m, initial, exponent, factor, frames, h3,
                                           settings.linear_tolerance, candidate_backward_error);
            ++result.full_cn_factorizations;
        }
        result.max_cn_backward_error = std::max(result.max_cn_backward_error, candidate_backward_error);
        const Matrix candidate_q = multiply(n, m, n, frames.right_root, coefficients);
        return normalize(n, m, candidate_q, settings.gram_floor);
    };
    for (int iteration = 1; iteration <= settings.max_iterations; ++iteration)
    {
        const Factors trial = factors(n, m, left, endpoint, defect, settings.gram_floor);
        const Matrix candidate = candidate_for(trial);
        const Matrix delta = difference(candidate, endpoint);
        if (norm(delta) <= tolerance)
        {
            const Factors accepted = factors(n, m, left, candidate, defect, settings.gram_floor);
            const Matrix independent = candidate_for(accepted);
            const Matrix check_delta = difference(independent, candidate);
            const double accepted_residual = norm(check_delta);
            if (accepted_residual <= tolerance)
            {
                result.endpoint = candidate;
                result.iterations = iteration;
                result.closure_residual = accepted_residual;
                result.endpoint_gram_error = gram_error(n, m, candidate);
                require(result.endpoint_gram_error <= settings.gram_tolerance, "Actual-map endpoint Gram failed");
                return result;
            }
            endpoint = candidate;
            continue;
        }
        for (std::size_t i = 0; i < packed; ++i)
        {
            endpoint[i] += settings.relaxation * delta[i];
        }
    }
    throw std::runtime_error("Actual-map corrected-endpoint/X closure failed; no state accepted");
}
}
