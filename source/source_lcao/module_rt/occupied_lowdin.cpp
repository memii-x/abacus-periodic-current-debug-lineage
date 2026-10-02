#include "occupied_lowdin.h"

#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
void occupied_lowdin(const int basis_size,
                     const int band_count,
                     const std::vector<std::complex<double>>& overlap,
                     const std::vector<int>& selected_bands,
                     const double eigenvalue_floor,
                     std::vector<std::complex<double>>& coefficients)
{
    using Complex = std::complex<double>;
    if (basis_size <= 0 || band_count <= 0 || !std::isfinite(eigenvalue_floor)
        || eigenvalue_floor <= 0.0
        || overlap.size() != static_cast<std::size_t>(basis_size) * basis_size
        || coefficients.size() != static_cast<std::size_t>(basis_size) * band_count)
    {
        throw std::invalid_argument("Invalid occupied Lowdin dimensions or safety floor");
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
    std::vector<Complex> sc(static_cast<std::size_t>(basis_size) * count, Complex(0.0, 0.0));
    for (int band = 0; band < count; ++band)
    {
        const int source = selected_bands[band];
        for (int row = 0; row < basis_size; ++row)
        {
            for (int col = 0; col < basis_size; ++col)
            {
                sc[band * basis_size + row] += overlap[col * basis_size + row]
                    * coefficients[source * basis_size + col];
            }
        }
    }
    std::vector<Complex> metric(static_cast<std::size_t>(count) * count, Complex(0.0, 0.0));
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row < count; ++row)
        {
            for (int basis = 0; basis < basis_size; ++basis)
            {
                metric[col * count + row] += std::conj(coefficients[selected_bands[row] * basis_size + basis])
                    * sc[col * basis_size + basis];
            }
        }
    }
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row <= col; ++row)
        {
            const Complex value = 0.5 * (metric[col * count + row] + std::conj(metric[row * count + col]));
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                throw std::runtime_error("Nonfinite occupied Lowdin metric");
            }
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
    std::vector<Complex> transform(static_cast<std::size_t>(count) * count, Complex(0.0, 0.0));
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row < count; ++row)
        {
            for (int eigen = 0; eigen < count; ++eigen)
            {
                transform[col * count + row] += metric[eigen * count + row]
                    * std::conj(metric[eigen * count + col]) / std::sqrt(eigenvalues[eigen]);
            }
        }
    }
    auto corrected = coefficients;
    for (int col = 0; col < count; ++col)
    {
        for (int row = 0; row < basis_size; ++row)
        {
            Complex value(0.0, 0.0);
            for (int band = 0; band < count; ++band)
            {
                value += coefficients[selected_bands[band] * basis_size + row] * transform[col * count + band];
            }
            corrected[selected_bands[col] * basis_size + row] = value;
        }
    }
    coefficients.swap(corrected);
}
}
