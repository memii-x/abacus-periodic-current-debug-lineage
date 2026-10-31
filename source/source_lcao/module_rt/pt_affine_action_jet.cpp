#include "pt_affine_action_jet.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

extern "C" void zpotrf_(const char*, const int*, std::complex<double>*, const int*, int*);
extern "C" void zpotrs_(const char*, const int*, const int*, const std::complex<double>*,
                        const int*, std::complex<double>*, const int*, int*);
extern "C" void zpocon_(const char*, const int*, const std::complex<double>*, const int*,
                        const double*, double*, std::complex<double>*, double*, int*);

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void require(const bool valid, const char* message)
{
    if (!valid) { throw std::invalid_argument(message); }
}

void finite(const Matrix& values)
{
    for (const Complex value : values)
    {
        const bool valid = std::isfinite(value.real()) && std::isfinite(value.imag());
        require(valid, "Nonfinite PT affine matrix");
    }
}

double norm(const Matrix& values)
{
    double result = 0.0;
    for (const Complex value : values) { result = std::hypot(result, std::abs(value)); }
    const bool valid = std::isfinite(result);
    require(valid, "PT affine norm overflow");
    return result;
}

double checked_scale(const double scale)
{
    const bool valid = std::isfinite(scale) && scale >= 0.0;
    require(valid, "PT affine residual scale overflow");
    return std::max(1.0, scale);
}

Matrix product(const char op, const int rows, const int columns, const int inner,
               const Matrix& left, const Matrix& right)
{
    Matrix result(static_cast<std::size_t>(rows) * columns);
    const int leading_left = op == 'N' ? rows : inner;
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    BlasConnector::gemm_cm(op, 'N', rows, columns, inner, one, left.data(), leading_left,
                           right.data(), inner, zero, result.data(), rows);
    finite(result);
    return result;
}

void add(Matrix& destination, const Matrix& source, const double weight)
{
    for (std::size_t i = 0; i < destination.size(); ++i) { destination[i] += weight * source[i]; }
    finite(destination);
}

double one_norm(const int m, const Matrix& gram)
{
    double maximum = 0.0;
    for (int col = 0; col < m; ++col)
    {
        double sum = 0.0;
        for (int row = 0; row < m; ++row) { sum += std::abs(gram[row + static_cast<std::size_t>(m) * col]); }
        const bool valid = std::isfinite(sum);
        require(valid, "PT affine Gram 1-norm overflow");
        maximum = std::max(maximum, sum);
    }
    return maximum;
}

PtAffineActionJet evaluate(const int n, const int m, const int order,
    const Matrix& q, const Matrix& v, const std::array<const Matrix*, 3>& actions,
    const PtAffineActionSettings& settings)
{
    const int maximum = std::numeric_limits<int>::max();
    const bool dimensions = n > 0 && m > 0 && m <= n && n <= maximum / m
        && m <= maximum / m && m <= maximum / 2;
    require(dimensions, "Invalid PT affine dimensions or integer extent");
    const bool valid_policy = settings.action_policy == PtAffineActionPolicy::StrictRawCompatible
        || settings.action_policy == PtAffineActionPolicy::GeneralAmbient;
    require(valid_policy, "Invalid PT affine action policy");
    const double controls[] = {settings.minimum_rcond, settings.action_tolerance,
                               settings.solve_tolerance, settings.horizontal_tolerance};
    for (const double value : controls)
    {
        const bool valid = std::isfinite(value) && value > 0.0 && value < 1.0;
        require(valid, "Invalid PT affine controls");
    }
    const std::size_t count = static_cast<std::size_t>(n) * m;
    require(q.size() == count, "Invalid PT affine Q shape");
    finite(q);
    if (order > 0)
    {
        require(v.size() == count, "Invalid PT affine direction shape");
        finite(v);
    }
    for (int j = 0; j <= order; ++j)
    {
        require(actions[j]->size() == count, "Invalid PT affine action shape");
        finite(*actions[j]);
    }
    PtAffineActionJet result;
    result.report.action_policy = settings.action_policy;
    result.report.order = order;
    const double qnorm = norm(q);
    const double vnorm = order > 0 ? norm(v) : 0.0;
    std::array<Matrix, 3> g;
    std::array<Matrix, 3> moments;
    g[0] = product('C', m, m, n, q, q);
    if (order > 0)
    {
        g[1] = product('C', m, m, n, v, q);
        const Matrix qhv = product('C', m, m, n, q, v);
        add(g[1], qhv, 1.0);
    }
    if (order > 1)
    {
        g[2] = product('C', m, m, n, v, v);
        for (Complex& value : g[2]) { value *= 2.0; }
        finite(g[2]);
    }
    for (int j = 0; j <= order; ++j)
    {
        moments[j] = product('C', m, m, n, q, *actions[j]);
        double scale = qnorm * norm(*actions[j]);
        if (j > 0)
        {
            const Matrix cross = product('C', m, m, n, v, *actions[j - 1]);
            add(moments[j], cross, static_cast<double>(j));
            scale += j * vnorm * norm(*actions[j - 1]);
        }
        Matrix defect(moments[j]);
        for (int col = 0; col < m; ++col)
        {
            for (int row = 0; row < m; ++row)
            {
                defect[row + static_cast<std::size_t>(m) * col]
                    += std::conj(moments[j][col + static_cast<std::size_t>(m) * row]);
            }
        }
        const double denominator = checked_scale(2.0 * scale);
        result.report.action_absolute[j] = norm(defect);
        result.report.action_scaled[j] = result.report.action_absolute[j] / denominator;
        const bool compatible = result.report.action_scaled[j] <= settings.action_tolerance;
        if (!compatible && settings.action_policy == PtAffineActionPolicy::StrictRawCompatible)
        {
            std::ostringstream message;
            message << std::setprecision(17)
                    << "PT affine raw action derivatives are not anti-Hermitian compatible"
                    << "; order=" << j
                    << " absolute=" << result.report.action_absolute[j]
                    << " scaled=" << result.report.action_scaled[j]
                    << " denominator=" << denominator
                    << " tolerance=" << settings.action_tolerance;
            const std::string detail = message.str();
            throw std::invalid_argument(detail);
        }
    }
    Matrix factor(g[0]);
    const char triangle = 'L';
    int info = 0;
    zpotrf_(&triangle, &m, factor.data(), &m, &info);
    ++result.report.gram_factorizations;
    finite(factor);
    require(info == 0, "PT affine Gram is not positive definite");
    const double anorm = one_norm(m, g[0]);
    std::vector<Complex> work(static_cast<std::size_t>(2) * m);
    std::vector<double> real_work(m);
    zpocon_(&triangle, &m, factor.data(), &m, &anorm, &result.report.gram_rcond,
             work.data(), real_work.data(), &info);
    finite(work);
    for (const double value : real_work)
    {
        const bool valid = std::isfinite(value);
        require(valid, "PT affine reciprocal-condition workspace is nonfinite");
    }
    const bool condition = info == 0 && std::isfinite(result.report.gram_rcond)
        && result.report.gram_rcond >= settings.minimum_rcond;
    require(condition, "PT affine Gram reciprocal condition is outside supported domain");
    std::array<Matrix, 3> k;
    std::array<Matrix, 3> f;
    for (int j = 0; j <= order; ++j)
    {
        Matrix rhs(moments[j]);
        if (j > 0)
        {
            const Matrix cross = product('N', m, m, m, g[1], k[j - 1]);
            add(rhs, cross, -static_cast<double>(j));
        }
        if (j > 1)
        {
            const Matrix cross = product('N', m, m, m, g[2], k[0]);
            add(rhs, cross, -1.0);
        }
        k[j] = rhs;
        zpotrs_(&triangle, &m, &m, factor.data(), &m, k[j].data(), &m, &info);
        ++result.report.small_solves;
        finite(k[j]);
        require(info == 0, "PT affine small Gram solve failed");
        Matrix solve_defect = product('N', m, m, m, g[0], k[j]);
        add(solve_defect, rhs, -1.0);
        const double solve_scale = norm(g[0]) * norm(k[j]) + norm(rhs);
        const double solve_denominator = checked_scale(solve_scale);
        result.report.solve_absolute[j] = norm(solve_defect);
        result.report.solve_scaled[j] = result.report.solve_absolute[j] / solve_denominator;
        require(result.report.solve_scaled[j] <= settings.solve_tolerance, "PT affine fresh Gram solve residual failed");
        f[j] = *actions[j];
        const Matrix qk = product('N', n, m, m, q, k[j]);
        add(f[j], qk, -1.0);
        if (j > 0)
        {
            const Matrix vk = product('N', n, m, m, v, k[j - 1]);
            add(f[j], vk, -static_cast<double>(j));
        }
        Matrix horizontal = product('C', m, m, n, q, f[j]);
        double horizontal_scale = qnorm * norm(f[j]);
        if (j > 0)
        {
            const Matrix cross = product('C', m, m, n, v, f[j - 1]);
            add(horizontal, cross, static_cast<double>(j));
            horizontal_scale += j * vnorm * norm(f[j - 1]);
        }
        const double horizontal_denominator = checked_scale(horizontal_scale);
        result.report.horizontal_absolute[j] = norm(horizontal);
        result.report.horizontal_scaled[j] = result.report.horizontal_absolute[j] / horizontal_denominator;
        require(result.report.horizontal_scaled[j] <= settings.horizontal_tolerance,
                "PT affine complex horizontal derivative identity failed");
    }
    result.value.swap(f[0]);
    if (order > 0) { result.first.swap(f[1]); }
    if (order > 1) { result.second.swap(f[2]); }
    return result;
}
}

PtAffineActionJet pt_affine_rhs(const int n, const int m, const Matrix& q,
    const Matrix& a0, const PtAffineActionSettings& settings)
{
    const Matrix unused;
    const std::array<const Matrix*, 3> actions{{&a0, &unused, &unused}};
    return evaluate(n, m, 0, q, unused, actions, settings);
}

PtAffineActionJet pt_affine_first(const int n, const int m, const Matrix& q, const Matrix& v,
    const Matrix& a0, const Matrix& a1, const PtAffineActionSettings& settings)
{
    const Matrix unused;
    const std::array<const Matrix*, 3> actions{{&a0, &a1, &unused}};
    return evaluate(n, m, 1, q, v, actions, settings);
}

PtAffineActionJet pt_affine_second(const int n, const int m, const Matrix& q, const Matrix& v,
    const Matrix& a0, const Matrix& a1, const Matrix& a2, const PtAffineActionSettings& settings)
{
    const std::array<const Matrix*, 3> actions{{&a0, &a1, &a2}};
    return evaluate(n, m, 2, q, v, actions, settings);
}
}
