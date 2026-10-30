#include "actual_map_defect_step.h"
#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>

extern "C" void zgesv_(const int* n, const int* nrhs, std::complex<double>* a,
                        const int* lda, int* ipiv, std::complex<double>* b, const int* ldb, int* info);
extern "C" void zgetrf_(const int* m, const int* n, std::complex<double>* a,
                         const int* lda, int* ipiv, int* info);
extern "C" void zgetrs_(const char* trans, const int* n, const int* nrhs,
                         const std::complex<double>* a, const int* lda,
                         const int* ipiv, std::complex<double>* b, const int* ldb, int* info);
extern "C" void dgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n,
                         double* a, const int* lda, double* s, double* u, const int* ldu,
                         double* vt, const int* ldvt, double* work, const int* lwork, int* info);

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

void count_work(int& count)
{
    require(count < std::numeric_limits<int>::max(), "Actual-map work counter overflow");
    ++count;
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

Matrix midpoint_chord(const int n, const int m, const Matrix& left, const Matrix& right)
{
    Matrix midpoint(left.size());
    for (std::size_t i = 0; i < midpoint.size(); ++i)
    {
        midpoint[i] = 0.5 * (left[i] + right[i]);
    }
    return midpoint;
}

Matrix phase_aligned_right(const int n, const int m, const Matrix& left,
                           const Matrix& right, const double floor)
{
    const Matrix left_adjoint = adjoint(n, m, left);
    const Matrix overlap = multiply(m, m, n, left_adjoint, right);
    const Matrix overlap_adjoint = adjoint(m, m, overlap);
    const Matrix overlap_gram = multiply(m, m, m, overlap_adjoint, overlap);
    const std::vector<double> equal_weights;
    const Matrix inverse_square_root = occupied_metric_transform(
        m, overlap_gram, equal_weights, floor, true, nullptr);
    const Matrix polar = multiply(m, m, m, overlap, inverse_square_root);
    const Matrix polar_adjoint = adjoint(m, m, polar);
    return multiply(n, m, m, right, polar_adjoint);
}

Factors factors(const int n, const int m, const Matrix& left, const Matrix& endpoint,
                const Matrix& k, const double floor, const ActualMapMidpointPolicy policy,
                const ActualMapCandidateDefectEvaluator* evaluate_defect, int& evaluations)
{
    Matrix midpoint;
    if (policy == ActualMapMidpointPolicy::OrbitalChord)
    {
        midpoint = midpoint_chord(n, m, left, endpoint);
    }
    else
    {
        const Matrix aligned_endpoint = phase_aligned_right(n, m, left, endpoint, floor);
        midpoint = midpoint_chord(n, m, left, aligned_endpoint);
    }
    Factors result;
    result.cs = normalize(n, m, midpoint, floor);
    Matrix candidate_defect;
    const Matrix* applied_defect = &k;
    if (evaluate_defect != nullptr)
    {
        count_work(evaluations);
        candidate_defect = (*evaluate_defect)(result.cs);
        const std::size_t square = static_cast<std::size_t>(n) * n;
        validate(candidate_defect, square);
        applied_defect = &candidate_defect;
    }
    const Matrix csh = adjoint(n, m, result.cs);
    const Matrix kc = multiply(n, m, n, *applied_defect, result.cs);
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
                const Matrix& stage_root, const double tolerance, double& backward_error,
                int& factorization_count)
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
    count_work(factorization_count);
    zgesv_(&n, &columns, lhs.data(), &n, pivots.data(), result.data(), &n, &info);
    require(info == 0, "Actual-map CN solve failed");
    validate(result, initial.size());
    const Matrix empty;
    backward_error = verify_cn(n, columns, initial, result, exponent, empty, empty, 0, stage_root, tolerance);
    return result;
}

Matrix dense_candidate(const int n, const int m, const Matrix& initial, const Matrix& exponent,
                       const Factors& factor, const ActualMapFrames& frames, const double h3,
                       const double tolerance, double& backward_error, int& factorization_count)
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
    return cn_solve(n, m, corrected, initial, frames.stage_root, tolerance, backward_error, factorization_count);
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
                     const Matrix& stage_root, const double tolerance, int& factorization_count)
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
    count_work(factorization_count);
    zgetrf_(&n, &n, result.lu.data(), &n, result.pivots.data(), &info);
    require(info == 0, "Actual-map physical factorization failed");
    const Matrix initial_rhs = multiply(n, m, n, rhs, initial);
    result.raw_coefficients = triangular_solve(n, m, result, initial_rhs);
    const Matrix empty;
    result.backward_error = verify_cn(n, m, initial, result.raw_coefficients, exponent, empty, empty, 0,
                                      stage_root, tolerance);
    return result;
}

void cayley_factor_blocks(const int n, const int m, const Factors& factor, const double alpha,
                           Matrix& uq, Matrix& vqh)
{
    const int rank = 2 * m;
    uq.resize(static_cast<std::size_t>(n) * rank);
    vqh.resize(static_cast<std::size_t>(rank) * n);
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
}

// Shared Woodbury algebra. Keep the original operation order/counter for the
// old coefficient-CN path; the frozen tangent path supplies raw=initial,W=U.
Matrix woodbury_update(const int n, const int columns, const int rank,
                       const Matrix& initial, const Matrix& raw, const Matrix& w,
                       const Matrix& vh, int& factorization_count)
{
    Matrix schur = multiply(rank, rank, n, vh, w);
    for (int i = 0; i < rank; ++i)
    {
        const std::size_t index = static_cast<std::size_t>(i) * rank + i;
        schur[index] += 1.0;
    }
    Matrix endpoint_sum(initial);
    for (std::size_t i = 0; i < initial.size(); ++i)
    {
        endpoint_sum[i] += raw[i];
    }
    Matrix rhs = multiply(rank, columns, n, vh, endpoint_sum);
    std::vector<int> pivots(rank);
    int info = 0;
    count_work(factorization_count);
    zgesv_(&rank, &columns, schur.data(), &rank, pivots.data(), rhs.data(), &rank, &info);
    require(info == 0, "Actual-map small Woodbury solve failed");
    const Matrix change = multiply(n, columns, rank, w, rhs);
    return difference(raw, change);
}

Matrix low_rank_candidate(const int n, const int m, const Matrix& initial, const Matrix& exponent,
                          const PhysicalCN& physical, const Factors& factor, const ActualMapFrames& frames,
                          const double h3, const double tolerance, double& backward_error,
                          int& factorization_count)
{
    const int rank = 2 * m;
    Matrix uq;
    Matrix vqh;
    const double alpha = h3 / 2.0;
    cayley_factor_blocks(n, m, factor, alpha, uq, vqh);
    const Matrix u = multiply(n, rank, n, frames.stage_inverse_root, uq);
    const Matrix vh = multiply(rank, n, n, vqh, frames.stage_root);
    const Matrix w = triangular_solve(n, rank, physical, u);
    Matrix solution = woodbury_update(n, m, rank, initial, physical.raw_coefficients, w, vh, factorization_count);
    backward_error = verify_cn(n, m, initial, solution, exponent, u, vh, rank, frames.stage_root, tolerance);
    return solution;
}

bool valid_tangent_controls(const double h, const GramTangentCayleySettings& settings)
{
    const bool solver = settings.solver == ActualMapDefectSolver::LowRank
        || settings.solver == ActualMapDefectSolver::DenseReference;
    const double tolerances[] = {settings.tangent_tolerance, settings.factor_tolerance,
                                 settings.linear_tolerance, settings.gram_tolerance};
    if (!solver || !std::isfinite(h) || h <= 0.0
        || !std::isfinite(settings.gram_floor) || settings.gram_floor <= 0.0)
    {
        return false;
    }
    for (const double tolerance : tolerances)
    {
        if (!std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0) { return false; }
    }
    return true;
}

void validate_tangent_dimensions(const int n, const int m, const int columns,
                                  const ActualMapDefectSolver solver)
{
    const int maximum = std::numeric_limits<int>::max();
    require(n > 0 && m > 0 && m <= n && columns > 0 && m <= maximum / 2,
            "Invalid frozen Gram-tangent Cayley dimensions");
    const int rank = 2 * m;
    require(n <= maximum / m && n <= maximum / columns && n <= maximum / rank
            && rank <= maximum / rank && rank <= maximum / columns && columns <= maximum / columns,
            "Frozen Gram-tangent Cayley extent exceeds integer-count limits");
    if (solver == ActualMapDefectSolver::DenseReference)
    {
        require(n <= maximum / n, "Frozen dense Cayley square exceeds integer-count limits");
    }
}

Matrix apply_skew_factors(const int n, const int m, const int columns,
                           const Factors& factors, const Matrix& rhs)
{
    const Matrix zh = adjoint(n, m, factors.cs);
    const Matrix yh = adjoint(n, m, factors.y);
    const Matrix zhr = multiply(m, columns, n, zh, rhs);
    const Matrix yhr = multiply(m, columns, n, yh, rhs);
    const Matrix first = multiply(n, columns, m, factors.y, zhr);
    const Matrix second = multiply(n, columns, m, factors.cs, yhr);
    return difference(first, second);
}

bool finite_proposal(const Matrix& values)
{
    for (const Complex& value : values)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { return false; }
    }
    return true;
}

void validate_anderson(const std::size_t packed, const ActualMapDefectAndersonSettings& settings)
{
    const std::size_t maximum = std::numeric_limits<int>::max();
    require(packed <= maximum / 2 && settings.history_depth > 0 && settings.history_depth <= 8,
            "Invalid actual-map Anderson dimensions or history depth");
    require(std::isfinite(settings.svd_relative_cutoff) && settings.svd_relative_cutoff > 0.0
            && settings.svd_relative_cutoff < 1.0
            && std::isfinite(settings.coefficient_l1_limit) && settings.coefficient_l1_limit > 0.0
            && std::isfinite(settings.step_limit) && settings.step_limit >= 1.0
            && std::isfinite(settings.sufficient_decrease) && settings.sufficient_decrease > 0.0
            && settings.sufficient_decrease < 1.0
            && settings.max_backtracks >= 0 && settings.max_backtracks <= 30,
            "Invalid actual-map Anderson safeguards");
}

std::vector<double> real_least_squares(const std::vector<Matrix>& differences,
                                     const Matrix& residual, const double relative_cutoff,
                                     ActualMapDefectStep& report)
{
    const std::size_t packed = residual.size();
    const int rows = static_cast<int>(2 * packed);
    const int columns = differences.size();
    require(rows > 0 && columns > 0 && columns <= rows,
            "Invalid actual-map real least-squares dimensions");
    const std::size_t storage = static_cast<std::size_t>(rows) * columns;
    const std::vector<double> empty;
    const std::size_t maximum = std::numeric_limits<int>::max();
    require(storage <= maximum && storage <= empty.max_size(), "Actual-map Anderson SVD extent overflow");
    double scale = norm(residual);
    for (const auto& column : differences)
    {
        require(column.size() == packed, "Actual-map Anderson history shape mismatch");
        scale = std::max(scale, norm(column));
    }
    require(std::isfinite(scale) && scale > 0.0, "Invalid actual-map Anderson residual scale");
    std::vector<double> a(storage);
    std::vector<double> rhs(rows);
    const auto fill_matrix = [&]() {
        for (int column = 0; column < columns; ++column)
        {
            for (std::size_t row = 0; row < packed; ++row)
            {
                const std::size_t start = static_cast<std::size_t>(column) * rows;
                a[start + row] = differences[column][row].real() / scale;
                a[start + packed + row] = differences[column][row].imag() / scale;
            }
        }
    };
    fill_matrix();
    for (std::size_t row = 0; row < packed; ++row)
    {
        rhs[row] = residual[row].real() / scale;
        rhs[packed + row] = residual[row].imag() / scale;
    }
    std::vector<double> singular_values(columns);
    std::vector<double> u(storage);
    std::vector<double> vt(static_cast<std::size_t>(columns) * columns);
    const char thin = 'S';
    int workspace_size = -1;
    int info = 0;
    double workspace_query = 0.0;
    dgesvd_(&thin, &thin, &rows, &columns, a.data(), &rows, singular_values.data(),
            u.data(), &rows, vt.data(), &columns, &workspace_query, &workspace_size, &info);
    const double maximum_workspace = std::numeric_limits<int>::max();
    require(info == 0 && std::isfinite(workspace_query) && workspace_query >= 1.0
            && workspace_query <= maximum_workspace,
            "Actual-map Anderson SVD workspace query failed");
    workspace_size = static_cast<int>(std::ceil(workspace_query));
    std::vector<double> workspace(workspace_size);
    fill_matrix();
    count_work(report.svd_factorizations);
    dgesvd_(&thin, &thin, &rows, &columns, a.data(), &rows, singular_values.data(),
            u.data(), &rows, vt.data(), &columns, workspace.data(), &workspace_size, &info);
    require(info == 0, "Actual-map Anderson SVD failed");
    for (const double value : singular_values)
    {
        require(std::isfinite(value) && value >= 0.0, "Invalid actual-map Anderson singular value");
    }
    for (const double value : u) { require(std::isfinite(value), "Nonfinite actual-map Anderson left singular vector"); }
    for (const double value : vt) { require(std::isfinite(value), "Nonfinite actual-map Anderson right singular vector"); }
    const double cutoff = relative_cutoff * singular_values.front();
    require(std::isfinite(cutoff), "Actual-map Anderson SVD cutoff overflow");
    std::vector<double> gamma(columns, 0.0);
    report.last_svd_rank = 0;
    for (int mode = 0; mode < columns; ++mode)
    {
        if (singular_values[mode] <= cutoff) { continue; }
        double projection = 0.0;
        for (int row = 0; row < rows; ++row) { projection += u[row + mode * rows] * rhs[row]; }
        const double coefficient = projection / singular_values[mode];
        require(std::isfinite(coefficient), "Actual-map Anderson SVD projection overflow");
        for (int column = 0; column < columns; ++column)
        {
            gamma[column] += vt[mode + column * columns] * coefficient;
        }
        ++report.last_svd_rank;
    }
    return gamma;
}

void reset_history(std::vector<Matrix>& points, std::vector<Matrix>& residuals,
                   ActualMapDefectStep& report)
{
    if (points.size() <= 1) { return; }
    Matrix point = std::move(points.back());
    Matrix residual = std::move(residuals.back());
    points.clear();
    residuals.clear();
    points.push_back(std::move(point));
    residuals.push_back(std::move(residual));
    count_work(report.history_resets);
}

bool anderson_proposal(const Matrix& point, const Matrix& residual, const double beta,
                       const double previous_step_norm, const std::vector<Matrix>& points,
                       const std::vector<Matrix>& residuals,
                       const ActualMapDefectAndersonSettings& settings,
                       ActualMapDefectStep& report, Matrix& proposal)
{
    const int columns = points.size() - 1;
    std::vector<Matrix> point_differences;
    std::vector<Matrix> residual_differences;
    point_differences.reserve(columns);
    residual_differences.reserve(columns);
    for (int column = 0; column < columns; ++column)
    {
        point_differences.push_back(difference(points[column + 1], points[column]));
        residual_differences.push_back(difference(residuals[column + 1], residuals[column]));
    }
    const auto gamma = real_least_squares(residual_differences, residual, settings.svd_relative_cutoff, report);
    if (report.last_svd_rank == 0) { return false; }
    double coefficient_sum = 0.0;
    for (const double value : gamma)
    {
        if (!std::isfinite(value)) { return false; }
        coefficient_sum += std::abs(value);
    }
    if (!std::isfinite(coefficient_sum) || coefficient_sum > settings.coefficient_l1_limit) { return false; }
    proposal = point;
    for (std::size_t row = 0; row < point.size(); ++row)
    {
        proposal[row] += beta * residual[row];
        for (int column = 0; column < columns; ++column)
        {
            proposal[row] -= gamma[column] * (point_differences[column][row] + beta * residual_differences[column][row]);
        }
    }
    if (!finite_proposal(proposal)) { return false; }
    const double residual_norm = norm(residual);
    const double fallback_step_norm = beta * residual_norm;
    const double step_scale = std::max(fallback_step_norm, previous_step_norm);
    const double step_bound = settings.step_limit * step_scale;
    const Matrix change = difference(proposal, point);
    return std::isfinite(step_bound) && norm(change) <= step_bound;
}

template <typename Map>
void anderson_solve(const int n, const int m, Matrix point, const double tolerance,
                    const ActualMapDefectSettings& settings, const Map& evaluate,
                    ActualMapDefectStep& report)
{
    const auto& controls = settings.anderson;
    std::vector<Matrix> points;
    std::vector<Matrix> residuals;
    const std::size_t requested_depth = controls.history_depth;
    const std::size_t real_dimension = 2 * point.size();
    const std::size_t retained = std::min(requested_depth, real_dimension) + 1;
    points.reserve(retained);
    residuals.reserve(retained);
    Matrix mapped = evaluate(point);
    Matrix residual = difference(mapped, point);
    double beta = settings.relaxation;
    double previous_step_norm = 0.0;
    for (int iteration = 1; iteration <= settings.max_iterations; ++iteration)
    {
        const double residual_norm = norm(residual);
        if (residual_norm <= tolerance)
        {
            // Exactly the original acceptance semantics: return Phi(point),
            // and independently evaluate Phi again at that returned candidate.
            Matrix independent = evaluate(mapped);
            const Matrix independent_delta = difference(independent, mapped);
            const double closure = norm(independent_delta);
            if (closure <= tolerance)
            {
                report.endpoint = mapped;
                report.iterations = iteration;
                report.closure_residual = closure;
                report.endpoint_gram_error = gram_error(n, m, mapped);
                require(report.endpoint_gram_error <= settings.gram_tolerance, "Actual-map endpoint Gram failed");
                return;
            }
            count_work(report.fresh_closure_failures);
            // A failed independent check is not an accepted endpoint. Keep
            // the current point/residual and use the safeguarded update below;
            // an undamped Phi(point) jump can create a threshold limit cycle
            // even when the damped fixed-point iteration is contractive.
        }
        if (points.size() == retained)
        {
            points.erase(points.begin());
            residuals.erase(residuals.begin());
        }
        points.push_back(point);
        residuals.push_back(residual);
        Matrix proposal;
        Matrix proposal_map;
        Matrix proposal_residual;
        bool accepted = false;
        if (points.size() > 1)
        {
            count_work(report.anderson_attempts);
            const bool guarded = anderson_proposal(point, residual, beta, previous_step_norm,
                                                   points, residuals, controls, report, proposal);
            if (guarded)
            {
                // No map exception is swallowed. In particular the shared
                // Gram/LAPACK and CN backward gates remain fatal.
                proposal_map = evaluate(proposal);
                proposal_residual = difference(proposal_map, proposal);
                const double limit = (1.0 - controls.sufficient_decrease) * residual_norm;
                accepted = norm(proposal_residual) <= limit;
            }
            if (accepted) { count_work(report.anderson_accepted); }
            else
            {
                count_work(report.anderson_rejected);
                reset_history(points, residuals, report);
            }
        }
        if (!accepted)
        {
            for (int backtrack = 0; backtrack <= controls.max_backtracks; ++backtrack)
            {
                proposal = point;
                for (std::size_t row = 0; row < point.size(); ++row) { proposal[row] += beta * residual[row]; }
                if (finite_proposal(proposal))
                {
                    proposal_map = evaluate(proposal);
                    proposal_residual = difference(proposal_map, proposal);
                    const double limit = (1.0 - controls.sufficient_decrease * beta) * residual_norm;
                    accepted = norm(proposal_residual) <= limit;
                }
                if (accepted)
                {
                    count_work(report.fallback_steps);
                    break;
                }
                require(backtrack < controls.max_backtracks,
                        "Actual-map Anderson same-map backtracking exhausted; no state accepted");
                beta *= 0.5;
                require(std::isfinite(beta) && beta > 0.0, "Actual-map Anderson damping underflow");
                count_work(report.damping_backtracks);
            }
        }
        const Matrix step = difference(proposal, point);
        previous_step_norm = norm(step);
        point = std::move(proposal);
        mapped = std::move(proposal_map);
        residual = std::move(proposal_residual);
    }
    throw std::runtime_error("Actual-map Anderson endpoint/X closure failed; no state accepted");
}
}

std::vector<std::complex<double>> actual_map_projection_midpoint(
    const int basis_size,
    const int occupied_count,
    const Matrix& left,
    const Matrix& right,
    const ActualMapMidpointPolicy policy,
    const double gram_floor)
{
    require(basis_size > 0 && occupied_count > 0 && occupied_count <= basis_size,
            "Invalid projection midpoint dimensions");
    const std::size_t packed = static_cast<std::size_t>(basis_size) * occupied_count;
    validate(left, packed);
    validate(right, packed);
    require(std::isfinite(gram_floor) && gram_floor > 0.0,
            "Invalid projection midpoint Gram floor");
    require(policy == ActualMapMidpointPolicy::OrbitalChord
                || policy == ActualMapMidpointPolicy::OccupiedPhaseAligned,
            "Invalid projection midpoint policy");
    Matrix midpoint;
    if (policy == ActualMapMidpointPolicy::OrbitalChord)
    {
        midpoint = midpoint_chord(basis_size, occupied_count, left, right);
    }
    else
    {
        const Matrix aligned_right = phase_aligned_right(
            basis_size, occupied_count, left, right, gram_floor);
        midpoint = midpoint_chord(basis_size, occupied_count, left, aligned_right);
    }
    return normalize(basis_size, occupied_count, midpoint, gram_floor);
}

ActualMapDefectStep actual_map_defect_step_once(const int n, const int m, const Matrix& left,
    const Matrix& generator, const Matrix& defect, const ActualMapFrames& frames,
    const double h, const ActualMapDefectSettings& settings,
    const ActualMapCandidateDefectEvaluator* evaluate_defect)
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
    require(settings.inner_solver == ActualMapDefectInnerSolver::RelaxedPicard
            || settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson,
            "Invalid actual-map inner solver");
    require(settings.midpoint_policy == ActualMapMidpointPolicy::OrbitalChord
            || settings.midpoint_policy == ActualMapMidpointPolicy::OccupiedPhaseAligned,
            "Invalid actual-map midpoint policy");
    require(std::isfinite(settings.correction_scale) && settings.correction_scale > 0.0
            && settings.correction_scale <= 1.0,
            "Invalid actual-map correction scale");
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t packed = static_cast<std::size_t>(n) * m;
    if (settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
    {
        validate_anderson(packed, settings.anderson);
    }
    validate(left, packed);
    validate(generator, square);
    if (evaluate_defect == nullptr) { validate(defect, square); }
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
    ActualMapDefectStep result;
    result.root_cholesky_checks = 3;
    PhysicalCN physical;
    Matrix raw;
    double backward_error = 0.0;
    if (low_rank)
    {
        physical = factor_cn(n, m, exponent, initial, frames.stage_root, settings.linear_tolerance,
                             result.full_cn_factorizations);
        raw = physical.raw_coefficients;
        backward_error = physical.backward_error;
    }
    else
    {
        raw = cn_solve(n, m, exponent, initial, frames.stage_root, settings.linear_tolerance, backward_error,
                       result.full_cn_factorizations);
    }
    const Matrix raw_q = multiply(n, m, n, frames.right_root, raw);
    Matrix endpoint = normalize(n, m, raw_q, settings.gram_floor);
    result.max_cn_backward_error = backward_error;
    bool exact_zero_defect = evaluate_defect == nullptr;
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
    const double h3 = settings.correction_scale * h * h * h;
    const auto candidate_for = [&](const Factors& factor) {
        Matrix coefficients;
        double candidate_backward_error = 0.0;
        if (low_rank)
        {
            coefficients = low_rank_candidate(n, m, initial, exponent, physical, factor, frames, h3,
                                              settings.linear_tolerance, candidate_backward_error,
                                              result.small_factorizations);
        }
        else
        {
            coefficients = dense_candidate(n, m, initial, exponent, factor, frames, h3,
                                           settings.linear_tolerance, candidate_backward_error,
                                           result.full_cn_factorizations);
        }
        result.max_cn_backward_error = std::max(result.max_cn_backward_error, candidate_backward_error);
        const Matrix candidate_q = multiply(n, m, n, frames.right_root, coefficients);
        return normalize(n, m, candidate_q, settings.gram_floor);
    };
    if (settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
    {
        const auto evaluate = [&](const Matrix& point) {
            count_work(result.map_evaluations);
            const Factors factor = factors(n, m, left, point, defect, settings.gram_floor,
                                          settings.midpoint_policy, evaluate_defect,
                                          result.candidate_defect_evaluations);
            return candidate_for(factor);
        };
        anderson_solve(n, m, endpoint, tolerance, settings, evaluate, result);
        return result;
    }
    for (int iteration = 1; iteration <= settings.max_iterations; ++iteration)
    {
        count_work(result.map_evaluations);
        const Factors trial = factors(n, m, left, endpoint, defect, settings.gram_floor,
                                     settings.midpoint_policy, evaluate_defect,
                                     result.candidate_defect_evaluations);
        const Matrix candidate = candidate_for(trial);
        const Matrix delta = difference(candidate, endpoint);
        if (norm(delta) <= tolerance)
        {
            count_work(result.map_evaluations);
            const Factors accepted = factors(n, m, left, candidate, defect, settings.gram_floor,
                                            settings.midpoint_policy, evaluate_defect,
                                            result.candidate_defect_evaluations);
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
            count_work(result.fresh_closure_failures);
            // The candidate failed the independent closure gate. Continue
            // from the current endpoint with its configured damping below;
            // taking candidate here would silently make this an undamped step.
        }
        for (std::size_t i = 0; i < packed; ++i)
        {
            endpoint[i] += settings.relaxation * delta[i];
        }
    }
    throw std::runtime_error("Actual-map corrected-endpoint/X closure failed; no state accepted");
}

ActualMapDefectStep actual_map_defect_step(const int n, const int m, const Matrix& left,
    const Matrix& generator, const Matrix& defect, const ActualMapFrames& frames,
    const double h, const ActualMapDefectSettings& settings)
{
    if (!settings.adaptive_correction)
    {
        return actual_map_defect_step_once(n, m, left, generator, defect, frames, h, settings, nullptr);
    }
    if (!std::isfinite(settings.correction_scale) || settings.correction_scale <= 0.0
        || settings.correction_scale > 1.0 || !std::isfinite(settings.minimum_correction_scale)
        || settings.minimum_correction_scale <= 0.0 || settings.minimum_correction_scale > settings.correction_scale
        || settings.maximum_correction_retries < 0 || settings.maximum_correction_retries > 16)
    {
        throw std::runtime_error("Invalid adaptive actual-map correction controls");
    }
    ActualMapDefectSettings attempt = settings;
    double scale = settings.correction_scale;
    std::exception_ptr last_error;
    for (int retry = 0; retry <= settings.maximum_correction_retries; ++retry)
    {
        attempt.correction_scale = scale;
        attempt.adaptive_correction = false;
        try
        {
            ActualMapDefectStep result = actual_map_defect_step_once(
                n, m, left, generator, defect, frames, h, attempt, nullptr);
            result.correction_retries = retry;
            result.correction_scale_used = scale;
            return result;
        }
        catch (...)
        {
            last_error = std::current_exception();
        }
        const double next_scale = 0.5 * scale;
        if (retry == settings.maximum_correction_retries || next_scale < settings.minimum_correction_scale)
        {
            break;
        }
        scale = next_scale;
    }
    if (last_error) { std::rethrow_exception(last_error); }
    throw std::runtime_error("Adaptive actual-map correction produced no attempt");
}

ActualMapDefectStep actual_map_defect_step_with_candidate_defect(const int n, const int m,
    const Matrix& left, const Matrix& generator, const ActualMapCandidateDefectEvaluator& evaluate_defect,
    const ActualMapFrames& frames, const double h, const ActualMapDefectSettings& settings)
{
    require(static_cast<bool>(evaluate_defect), "Empty actual-map candidate defect evaluator");
    require(!settings.adaptive_correction && settings.correction_scale == 1.0,
            "Candidate defect requires fixed full correction; adaptive correction is unsupported");
    const Matrix no_fixed_defect;
    return actual_map_defect_step_once(
        n, m, left, generator, no_fixed_defect, frames, h, settings, &evaluate_defect);
}

GramTangentCayleyResult gram_tangent_cayley_step(
    const int n, const int m, const int columns, const Matrix& left,
    const Matrix& midpoint, const Matrix& tangent, const double h,
    const GramTangentCayleySettings& settings)
{
    require(valid_tangent_controls(h, settings), "Invalid frozen Gram-tangent Cayley controls");
    validate_tangent_dimensions(n, m, columns, settings.solver);
    const std::size_t packed = static_cast<std::size_t>(n) * m;
    const std::size_t rhs_size = static_cast<std::size_t>(n) * columns;
    validate(midpoint, packed);
    validate(tangent, packed);
    validate(left, rhs_size);
    GramTangentCayleyResult result;
    const Matrix qh = adjoint(n, m, midpoint);
    const Matrix qhv = multiply(m, m, n, qh, tangent);
    const Matrix vhq = adjoint(m, m, qhv);
    Matrix tangent_defect(qhv);
    for (std::size_t i = 0; i < tangent_defect.size(); ++i) { tangent_defect[i] += vhq[i]; }
    const double tangent_scale = norm(midpoint) * norm(tangent);
    require(std::isfinite(tangent_scale), "Frozen tangent residual scale overflow");
    result.report.tangent_residual_absolute = norm(tangent_defect);
    result.report.tangent_residual = result.report.tangent_residual_absolute / std::max(1.0, tangent_scale);
    require(result.report.tangent_residual <= settings.tangent_tolerance,
            "Frozen velocity is not Gram tangent; no projection is applied");

    const Matrix gram = multiply(m, m, n, qh, midpoint);
    Matrix gram_deviation(gram);
    remove_identity(m, gram_deviation);
    result.report.midpoint_gram_deviation = norm(gram_deviation);
    const std::vector<double> equal_weights;
    count_work(result.report.gram_factorizations);
    const Matrix inverse_root = occupied_metric_transform(
        m, gram, equal_weights, settings.gram_floor, true, nullptr);
    Factors factors;
    factors.cs = multiply(n, m, m, midpoint, inverse_root);
    const Matrix e = multiply(n, m, m, tangent, inverse_root);
    const Matrix zh = adjoint(n, m, factors.cs);
    Matrix whitened_gram = multiply(m, m, n, zh, factors.cs);
    remove_identity(m, whitened_gram);
    require(norm(whitened_gram) <= settings.factor_tolerance * std::sqrt(static_cast<double>(m)),
            "Frozen midpoint Gram inverse-root factor failed");
    // Keep the full occupied-space B, including its skew motion. Do NOT
    // replace it by a horizontal projection or silently remove Herm(B).
    const Matrix b = multiply(m, m, n, zh, e);
    const Matrix zb = multiply(n, m, m, factors.cs, b);
    factors.y = e;
    for (std::size_t i = 0; i < factors.y.size(); ++i) { factors.y[i] -= 0.5 * zb[i]; }
    validate(factors.y, packed);
    const Matrix action = apply_skew_factors(n, m, m, factors, midpoint);
    const Matrix action_defect = difference(action, tangent);
    result.report.factor_action_residual_absolute = norm(action_defect);
    result.report.factor_action_residual = result.report.factor_action_residual_absolute / std::max(1.0, norm(tangent));
    require(result.report.factor_action_residual <= settings.factor_tolerance, "Frozen factors do not satisfy XQ=V");

    const Matrix left_h = adjoint(n, columns, left);
    const Matrix left_gram = multiply(columns, columns, n, left_h, left);
    // The zero-velocity shortcut comes only after every shape, control, full-
    // rank midpoint and finite RHS Gram check above. No endpoint normalization.
    if (norm(tangent) == 0.0)
    {
        result.endpoint = left;
        return result;
    }
    Matrix u;
    Matrix vh;
    const double alpha = h / 2.0;
    cayley_factor_blocks(n, m, factors, alpha, u, vh);
    validate(u, u.size());
    validate(vh, vh.size());
    const int rank = 2 * m;
    if (settings.solver == ActualMapDefectSolver::LowRank)
    {
        result.endpoint = woodbury_update(n, columns, rank, left, left, u, vh, result.report.small_factorizations);
    }
    else
    {
        const Matrix yh = adjoint(n, m, factors.y);
        const Matrix first = multiply(n, n, m, factors.y, zh);
        const Matrix second = multiply(n, n, m, factors.cs, yh);
        Matrix exponent = difference(first, second);
        for (Complex& value : exponent) { value *= h; }
        validate(exponent, exponent.size());
        Matrix identity(static_cast<std::size_t>(n) * n);
        for (int i = 0; i < n; ++i) { identity[i + static_cast<std::size_t>(n) * i] = 1.0; }
        double dense_error = 0.0;
        result.endpoint = cn_solve(n, columns, exponent, left, identity, settings.linear_tolerance,
                                   dense_error, result.report.dense_factorizations);
    }
    // Fresh factored equation residual: UVh=-hX/2, so no square X is needed.
    Matrix endpoint_sum(left);
    for (std::size_t i = 0; i < endpoint_sum.size(); ++i) { endpoint_sum[i] += result.endpoint[i]; }
    const Matrix projected_sum = multiply(rank, columns, n, vh, endpoint_sum);
    const Matrix update = multiply(n, columns, rank, u, projected_sum);
    Matrix residual = difference(result.endpoint, left);
    for (std::size_t i = 0; i < residual.size(); ++i) { residual[i] += update[i]; }
    const double linear_scale = norm(left) + norm(result.endpoint);
    require(std::isfinite(linear_scale), "Frozen linear residual scale overflow");
    result.report.linear_residual_absolute = norm(residual);
    result.report.linear_backward_error = result.report.linear_residual_absolute / std::max(1.0, linear_scale);
    require(result.report.linear_backward_error <= settings.linear_tolerance, "Frozen Cayley linear residual failed");
    const Matrix endpoint_h = adjoint(n, columns, result.endpoint);
    const Matrix endpoint_gram = multiply(columns, columns, n, endpoint_h, result.endpoint);
    const Matrix gram_change = difference(endpoint_gram, left_gram);
    result.report.gram_change_absolute = norm(gram_change);
    result.report.gram_change = result.report.gram_change_absolute / std::max(1.0, norm(left_gram));
    require(result.report.gram_change <= settings.gram_tolerance, "Frozen Cayley Gram preservation failed");
    return result;
}
}
