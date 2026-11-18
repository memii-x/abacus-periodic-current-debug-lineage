#include "interaction_picture_step.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

extern "C" void zgesv_(const int*, const int*, std::complex<double>*, const int*, int*,
                       std::complex<double>*, const int*, int*);

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void check_matrix(const Matrix& a, int rows, int cols)
{
    if (a.size() != static_cast<std::size_t>(rows) * cols)
    {
        throw std::invalid_argument("Interaction picture matrix dimensions differ");
    }
    for (const Complex value : a)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::invalid_argument("Nonfinite interaction picture matrix");
        }
    }
}

Matrix remove_trace(const Matrix& a, int n)
{
    check_matrix(a, n, n);
    double mean = 0.0;
    double scale = 1.0;
    double skew = 0.0;
    for (int j = 0; j < n; ++j)
    {
        mean += a[j + static_cast<std::size_t>(n) * j].real() / n;
        for (int i = 0; i < n; ++i)
        {
            const Complex value = a[i + static_cast<std::size_t>(n) * j];
            scale = std::max(scale, std::abs(value));
            skew = std::max(skew, std::abs(value - std::conj(a[j + static_cast<std::size_t>(n) * i])));
        }
    }
    if (skew > 1e-12 * scale)
    {
        std::ostringstream detail;
        detail << std::setprecision(17) << "Interaction picture requires a Hermitian physical Hamiltonian"
               << " (max_skew=" << skew << ", scale=" << scale
               << ", relative_skew=" << skew / scale << ", limit=1e-12)";
        throw std::invalid_argument(detail.str());
    }
    Matrix result(a);
    for (int j = 0; j < n; ++j)
    {
        const std::size_t diagonal = j + static_cast<std::size_t>(j) * n;
        result[diagonal] = a[diagonal].real() - mean;
        for (int i = 0; i < j; ++i)
        {
            const std::size_t ij = i + static_cast<std::size_t>(j) * n;
            const std::size_t ji = j + static_cast<std::size_t>(i) * n;
            result[ij] = 0.5 * (a[ij] + std::conj(a[ji]));
            result[ji] = std::conj(result[ij]);
        }
    }
    return result;
}

Matrix product(const Matrix& a, char op_a, const Matrix& b, int n, int cols)
{
    Matrix result(static_cast<std::size_t>(n) * cols);
    BlasConnector::gemm_cm(op_a, 'N', n, cols, n, Complex(1), a.data(), n, b.data(), n,
                           Complex(0), result.data(), n);
    return result;
}

std::vector<double> nodes_for(InteractionSourceRule rule)
{
    switch (rule)
    {
        case InteractionSourceRule::LinearEndpoints: return {0, 1};
        case InteractionSourceRule::QuadraticWithMidpoint: return {0, 0.5, 1};
        case InteractionSourceRule::QuadraticHistory: return {-1, 0, 1};
        case InteractionSourceRule::CubicHistory: return {-2, -1, 0, 1};
    }
    throw std::invalid_argument("Unknown interaction picture interpolation");
}

std::array<double, 4> lagrange_polynomial(const std::vector<double>& nodes, std::size_t j)
{
    std::array<double, 4> p{{1, 0, 0, 0}};
    int degree = 0;
    for (std::size_t k = 0; k < nodes.size(); ++k)
    {
        if (k == j)
        {
            continue;
        }
        const double denominator = nodes[j] - nodes[k];
        for (int d = degree + 1; d > 0; --d)
        {
            p[d] = (p[d - 1] - nodes[k] * p[d]) / denominator;
        }
        p[0] *= -nodes[k] / denominator;
        ++degree;
    }
    return p;
}

// Integrals of u^j exp(ixu) from zero to one. The Taylor branch includes x=0.
std::array<Complex, 4> moments(double x, int degree)
{
    std::array<Complex, 4> values{};
    const Complex z(0, x);
    if (std::abs(x) < 1)
    {
        Complex term(1);
        for (int m = 0; m < 24; ++m)
        {
            for (int j = 0; j <= degree; ++j)
            {
                values[j] += term / static_cast<double>(m + j + 1);
            }
            term *= z / static_cast<double>(m + 1);
        }
    }
    else
    {
        const Complex phase = std::exp(z);
        values[0] = (phase - Complex(1)) / z;
        for (int j = 1; j <= degree; ++j)
        {
            values[j] = (phase - static_cast<double>(j) * values[j - 1]) / z;
        }
    }
    return values;
}
}

InteractionPictureBasis::InteractionPictureBasis(int n, double timestep_au, const Matrix& reference,
                                                 InteractionSourceRule rule)
    : size_(n), timestep_(timestep_au)
{
    if (n < 1 || n > std::numeric_limits<int>::max() / 3 || !std::isfinite(timestep_) || timestep_ <= 0)
    {
        throw std::invalid_argument("Invalid interaction picture basis or timestep");
    }
    reference_ = remove_trace(reference, n);
    vectors_ = reference_;
    std::vector<double> energies(n);
    const char job = 'V';
    const char triangle = 'U';
    const int lwork = std::max(1, 2 * n - 1);
    Matrix work(lwork);
    std::vector<double> rwork(std::max(1, 3 * n - 2));
    int info = 0;
    zheev_(&job, &triangle, &n, vectors_.data(), &n, energies.data(), work.data(), &lwork, rwork.data(), &info);
    if (info != 0)
    {
        throw std::runtime_error("Interaction picture reference diagonalization failed");
    }
    const std::vector<double> nodes = nodes_for(rule);
    std::vector<std::array<double, 4>> polynomials;
    for (std::size_t j = 0; j < nodes.size(); ++j)
    {
        polynomials.push_back(lagrange_polynomial(nodes, j));
    }
    weights_.resize(nodes.size(), Matrix(reference_.size()));
    free_phase_.resize(n);
    for (int col = 0; col < n; ++col)
    {
        free_phase_[col] = std::exp(Complex(0, -timestep_ * energies[col]));
        for (int row = 0; row <= col; ++row)
        {
            const double x = timestep_ * (energies[row] - energies[col]);
            if (!std::isfinite(x))
            {
                throw std::overflow_error("Nonfinite interaction picture gap phase");
            }
            const auto integrals = moments(x, static_cast<int>(nodes.size()) - 1);
            for (std::size_t j = 0; j < nodes.size(); ++j)
            {
                Complex weight(0);
                for (std::size_t degree = 0; degree < nodes.size(); ++degree)
                {
                    weight += polynomials[j][degree] * integrals[degree];
                }
                weights_[j][row + static_cast<std::size_t>(col) * n] = weight;
                weights_[j][col + static_cast<std::size_t>(row) * n] = std::conj(weight);
            }
        }
    }
    check_matrix(free_phase_, n, 1);
}

Matrix InteractionPictureBasis::transform_difference(const Matrix& hamiltonian) const
{
    Matrix diff = remove_trace(hamiltonian, size_);
    for (std::size_t i = 0; i < diff.size(); ++i)
    {
        diff[i] -= reference_[i];
    }
    return product(product(vectors_, 'C', diff, size_, size_), 'N', vectors_, size_, size_);
}

InteractionPictureStep::InteractionPictureStep(std::shared_ptr<const InteractionPictureBasis> basis, int bands,
                                               const Matrix& left_orbitals, const std::vector<Matrix>& sources)
    : basis_(std::move(basis)), bands_(bands)
{
    if (!basis_ || bands_ < 1 || bands_ > basis_->size_ || sources.size() + 1 != basis_->weights_.size())
    {
        throw std::invalid_argument("Invalid interaction picture interval");
    }
    const int n = basis_->size_;
    check_matrix(left_orbitals, n, bands_);
    left_ = product(basis_->vectors_, 'C', left_orbitals, n, bands_);
    known_integral_.resize(basis_->reference_.size(), Complex(0));
    for (std::size_t j = 0; j < sources.size(); ++j)
    {
        const Matrix diff = basis_->transform_difference(sources[j]);
        for (std::size_t i = 0; i < diff.size(); ++i)
        {
            known_integral_[i] += basis_->weights_[j][i] * diff[i];
        }
    }
}

Matrix InteractionPictureStep::apply(const Matrix& right_hamiltonian) const
{
    const int n = basis_->size_;
    Matrix matrix = basis_->transform_difference(right_hamiltonian);
    const Matrix& weight = basis_->weights_.back();
    for (std::size_t i = 0; i < matrix.size(); ++i)
    {
        matrix[i] = known_integral_[i] + weight[i] * matrix[i];
    }
    // I - Omega/2 forms the left hand side. Solve for the increment rather than
    // adding a second near-identity matrix to the right hand side.
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            const std::size_t ij = i + static_cast<std::size_t>(j) * n;
            const std::size_t ji = j + static_cast<std::size_t>(i) * n;
            const Complex value = Complex(0, 0.25 * basis_->timestep_)
                                * (matrix[ij] + std::conj(matrix[ji]));
            matrix[ij] = value;
            matrix[ji] = -std::conj(value);
        }
    }
    Matrix increment = product(matrix, 'N', left_, n, bands_);
    for (auto& value : increment)
    {
        value *= -2;
    }
    for (int i = 0; i < n; ++i)
    {
        matrix[i + static_cast<std::size_t>(i) * n] += 1;
    }
    std::vector<int> pivot(n);
    int info = 0;
    zgesv_(&n, &bands_, matrix.data(), &n, pivot.data(), increment.data(), &n, &info);
    if (info != 0)
    {
        throw std::runtime_error("Interaction picture Cayley solve failed");
    }
    for (int j = 0; j < bands_; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const std::size_t ij = i + static_cast<std::size_t>(n) * j;
            increment[ij] = basis_->free_phase_[i] * (left_[ij] + increment[ij]);
        }
    }
    Matrix result = product(basis_->vectors_, 'N', increment, n, bands_);
    check_matrix(result, n, bands_);
    return result;
}
}
