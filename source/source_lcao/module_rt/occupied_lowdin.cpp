#include "occupied_lowdin.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

extern "C" void zgesvd_(const char* jobu,
                         const char* jobvt,
                         const int* m,
                         const int* n,
                         std::complex<double>* a,
                         const int* lda,
                         double* s,
                         std::complex<double>* u,
                         const int* ldu,
                         std::complex<double>* vt,
                         const int* ldvt,
                         std::complex<double>* work,
                         const int* lwork,
                         double* rwork,
                         int* info);

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;

std::vector<Complex> multiply(const int count, const std::vector<Complex>& left, const std::vector<Complex>& right)
{
    std::vector<Complex> product(static_cast<std::size_t>(count) * count, Complex(0.0, 0.0));
    BlasConnector::gemm_cm('N', 'N', count, count, count, Complex(1.0, 0.0),
                           left.data(), count, right.data(), count, Complex(0.0, 0.0),
                           product.data(), count);
    return product;
}
}

std::vector<Complex> occupied_metric_transform(const int count,
                                                const std::vector<Complex>& raw_metric,
                                                const std::vector<double>& weights,
                                                const double eigenvalue_floor,
                                                const bool apply,
                                                OccupiedGramDiagnostics* diagnostics)
{
    if (count < 0 || raw_metric.size() != static_cast<std::size_t>(count) * count
        || (!weights.empty() && weights.size() != static_cast<std::size_t>(count))
        || !std::isfinite(eigenvalue_floor) || eigenvalue_floor <= 0.0)
    {
        throw std::invalid_argument("Invalid occupied Lowdin dimensions or safety floor");
    }
    if (count == 0)
    {
        return {};
    }
    const std::vector<double> occupations = weights.empty() ? std::vector<double>(count, 1.0) : weights;
    double largest_weight = 0.0;
    double smallest_weight = std::numeric_limits<double>::max();
    for (const double weight : occupations)
    {
        if (!std::isfinite(weight) || weight <= 0.0)
        {
            throw std::invalid_argument("Occupied Lowdin weights must be finite and positive");
        }
        largest_weight = std::max(largest_weight, weight);
        smallest_weight = std::min(smallest_weight, weight);
    }
    std::vector<Complex> metric(raw_metric);
    OccupiedGramDiagnostics measured;
    measured.available = true;
    double error_square = 0.0;
    double weighted_square = 0.0;
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row < count; ++row)
        {
            const Complex element = metric[col * count + row];
            if (!std::isfinite(element.real()) || !std::isfinite(element.imag()))
            {
                throw std::runtime_error("Nonfinite occupied Lowdin metric");
            }
            const Complex defect = element - (row == col ? Complex(1.0, 0.0) : Complex(0.0, 0.0));
            if (row == col)
            {
                measured.max_diagonal_error = std::max(measured.max_diagonal_error, std::abs(defect));
                measured.electron_count_error += occupations[col] * defect.real();
            }
            else
            {
                measured.max_offdiagonal_error = std::max(measured.max_offdiagonal_error, std::abs(defect));
            }
            error_square += std::norm(defect);
            weighted_square += occupations[row] / largest_weight * (occupations[col] / largest_weight)
                               * std::norm(defect);
        }
    }
    measured.frobenius_error = std::sqrt(error_square);
    measured.weighted_frobenius_error = std::sqrt(weighted_square);
    if (diagnostics)
    {
        *diagnostics = measured;
    }
    if (!apply)
    {
        return {};
    }
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row <= col; ++row)
        {
            const Complex value = 0.5 * (metric[col * count + row] + std::conj(metric[row * count + col]));
            metric[col * count + row] = value;
            metric[row * count + col] = std::conj(value);
        }
    }
    std::vector<double> eigenvalues(count);
    const int work_size = std::max(1, 2 * count - 1);
    std::vector<Complex> work(work_size);
    std::vector<double> real_work(std::max(1, 3 * count - 2));
    int info = 0;
    const char job = 'V';
    const char triangle = 'U';
    zheev_(&job, &triangle, &count, metric.data(), &count, eigenvalues.data(),
           work.data(), &work_size, real_work.data(), &info);
    if (info != 0 || !std::isfinite(eigenvalues.front()) || eigenvalues.front() <= eigenvalue_floor
        || !std::isfinite(eigenvalues.back()))
    {
        throw std::runtime_error("Occupied Lowdin metric is singular or diagonalization failed");
    }
    std::vector<Complex> scaled_vectors(metric);
    std::vector<Complex> inverse_half(static_cast<std::size_t>(count) * count);
    const bool equal_weights = largest_weight - smallest_weight
                               <= 16.0 * std::numeric_limits<double>::epsilon() * largest_weight;
    for (int eigen = 0; eigen < count; ++eigen)
    {
        const double scale = 1.0 / std::sqrt(eigenvalues[eigen]);
        for (int row = 0; row < count; ++row)
        {
            scaled_vectors[eigen * count + row] *= scale;
        }
    }
    BlasConnector::gemm_cm('N', 'C', count, count, count, Complex(1.0, 0.0),
                           scaled_vectors.data(), count, metric.data(), count,
                           Complex(0.0, 0.0), inverse_half.data(), count);
    if (equal_weights)
    {
        return inverse_half;
    }
    std::vector<Complex> positive_half(static_cast<std::size_t>(count) * count);
    for (int eigen = 0; eigen < count; ++eigen)
    {
        const double scale = eigenvalues[eigen];
        for (int row = 0; row < count; ++row)
        {
            scaled_vectors[eigen * count + row] *= scale;
        }
    }
    BlasConnector::gemm_cm('N', 'C', count, count, count, Complex(1.0, 0.0),
                           scaled_vectors.data(), count, metric.data(), count,
                           Complex(0.0, 0.0), positive_half.data(), count);
    for (int col = 0; col < count; ++col)
    {
        const double scaled_weight = occupations[col] / largest_weight;
        for (int row = 0; row < count; ++row)
        {
            positive_half[col * count + row] *= scaled_weight;
        }
    }
    std::vector<Complex> left_vectors(static_cast<std::size_t>(count) * count);
    std::vector<Complex> right_vectors(static_cast<std::size_t>(count) * count);
    std::vector<double> singular_values(count);
    std::vector<double> svd_real_work(std::max(1, 5 * count));
    const char all_vectors = 'A';
    int svd_work_size = -1;
    Complex work_query(0.0, 0.0);
    zgesvd_(&all_vectors, &all_vectors, &count, &count, positive_half.data(), &count,
            singular_values.data(), left_vectors.data(), &count, right_vectors.data(), &count,
            &work_query, &svd_work_size, svd_real_work.data(), &info);
    if (info != 0 || !std::isfinite(work_query.real()))
    {
        throw std::runtime_error("Occupied weighted orthogonalization SVD workspace query failed");
    }
    svd_work_size = std::max(1, static_cast<int>(work_query.real()));
    std::vector<Complex> svd_work(svd_work_size);
    zgesvd_(&all_vectors, &all_vectors, &count, &count, positive_half.data(), &count,
            singular_values.data(), left_vectors.data(), &count, right_vectors.data(), &count,
            svd_work.data(), &svd_work_size, svd_real_work.data(), &info);
    if (info != 0)
    {
        throw std::runtime_error("Occupied weighted orthogonalization SVD failed");
    }
    const std::vector<Complex> rotation = multiply(count, left_vectors, right_vectors);
    return multiply(count, inverse_half, rotation);
}

void occupied_orthonormalize(const int basis_size,
                             const int band_count,
                             const std::vector<Complex>& overlap,
                             const std::vector<int>& selected_bands,
                             const std::vector<double>& weights,
                             const double eigenvalue_floor,
                             const bool apply,
                             OccupiedGramDiagnostics* diagnostics,
                             std::vector<Complex>& coefficients)
{
    if (basis_size <= 0 || band_count <= 0
        || overlap.size() != static_cast<std::size_t>(basis_size) * basis_size
        || coefficients.size() != static_cast<std::size_t>(basis_size) * band_count)
    {
        throw std::invalid_argument("Invalid occupied Lowdin dimensions");
    }
    std::vector<bool> seen(band_count, false);
    for (const int band : selected_bands)
    {
        if (band < 0 || band >= band_count || seen[band])
        {
            throw std::invalid_argument("Invalid or repeated occupied Lowdin band");
        }
        seen[band] = true;
    }
    const int count = static_cast<int>(selected_bands.size());
    if (count == 0)
    {
        return;
    }
    std::vector<Complex> occupied(static_cast<std::size_t>(basis_size) * count);
    for (int band = 0; band < count; ++band)
    {
        std::copy_n(coefficients.data() + selected_bands[band] * basis_size,
                    basis_size, occupied.data() + band * basis_size);
    }
    std::vector<Complex> sc(static_cast<std::size_t>(basis_size) * count);
    BlasConnector::gemm_cm('N', 'N', basis_size, count, basis_size, Complex(1.0, 0.0),
                           overlap.data(), basis_size, occupied.data(), basis_size,
                           Complex(0.0, 0.0), sc.data(), basis_size);
    std::vector<Complex> metric(static_cast<std::size_t>(count) * count);
    BlasConnector::gemm_cm('C', 'N', count, count, basis_size, Complex(1.0, 0.0),
                           occupied.data(), basis_size, sc.data(), basis_size,
                           Complex(0.0, 0.0), metric.data(), count);
    const std::vector<Complex> transform
        = occupied_metric_transform(count, metric, weights, eigenvalue_floor, apply, diagnostics);
    if (!apply)
    {
        return;
    }
    std::vector<Complex> corrected_occupied(static_cast<std::size_t>(basis_size) * count);
    BlasConnector::gemm_cm('N', 'N', basis_size, count, count, Complex(1.0, 0.0),
                           occupied.data(), basis_size, transform.data(), count,
                           Complex(0.0, 0.0), corrected_occupied.data(), basis_size);
    auto corrected = coefficients;
    for (int col = 0; col < count; ++col)
    {
        std::copy_n(corrected_occupied.data() + col * basis_size,
                    basis_size, corrected.data() + selected_bands[col] * basis_size);
    }
    coefficients.swap(corrected);
}

void occupied_lowdin(const int basis_size,
                     const int band_count,
                     const std::vector<Complex>& overlap,
                     const std::vector<int>& selected_bands,
                     const double eigenvalue_floor,
                     std::vector<Complex>& coefficients)
{
    occupied_orthonormalize(basis_size, band_count, overlap, selected_bands, {},
                             eigenvalue_floor, true, nullptr, coefficients);
}
}
