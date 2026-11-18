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
        case InteractionSourceRule::CoupledMidpointEndpoints:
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

void prepare_quadrature(const std::vector<double>& energies, double timestep, const std::vector<double>& nodes,
                        Matrix& phase, std::vector<Matrix>& weights)
{
    const int n = static_cast<int>(energies.size());
    std::vector<std::array<double, 4>> polynomials;
    for (std::size_t j = 0; j < nodes.size(); ++j)
    {
        polynomials.push_back(lagrange_polynomial(nodes, j));
    }
    weights.resize(nodes.size(), Matrix(static_cast<std::size_t>(n) * n));
    phase.resize(n);
    for (int col = 0; col < n; ++col)
    {
        phase[col] = std::exp(Complex(0, -timestep * energies[col]));
        for (int row = 0; row <= col; ++row)
        {
            const double x = timestep * (energies[row] - energies[col]);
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
                weights[j][row + static_cast<std::size_t>(col) * n] = weight;
                weights[j][col + static_cast<std::size_t>(row) * n] = std::conj(weight);
            }
        }
    }
    check_matrix(phase, n, 1);
}

Matrix cayley_update(int n, int bands, double timestep, const Matrix& vectors, const Matrix& phase,
                     const Matrix& left, Matrix matrix)
{
    // I - Omega/2 forms the left hand side. Solve for the increment rather than
    // adding a second near-identity matrix to the right hand side.
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            const std::size_t ij = i + static_cast<std::size_t>(j) * n;
            const std::size_t ji = j + static_cast<std::size_t>(i) * n;
            const Complex value = Complex(0, 0.25 * timestep)
                                * (matrix[ij] + std::conj(matrix[ji]));
            matrix[ij] = value;
            matrix[ji] = -std::conj(value);
        }
    }
    Matrix increment = product(matrix, 'N', left, n, bands);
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
    zgesv_(&n, &bands, matrix.data(), &n, pivot.data(), increment.data(), &n, &info);
    if (info != 0)
    {
        throw std::runtime_error("Interaction picture Cayley solve failed");
    }
    for (int j = 0; j < bands; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const std::size_t ij = i + static_cast<std::size_t>(n) * j;
            increment[ij] = phase[i] * (left[ij] + increment[ij]);
        }
    }
    Matrix result = product(vectors, 'N', increment, n, bands);
    check_matrix(result, n, bands);
    return result;
}

}

double project_orbital_hamiltonian(int n, Matrix& h, double relative_tolerance)
{
    if (n <= 0 || !std::isfinite(relative_tolerance) || relative_tolerance <= 0 || relative_tolerance >= 1)
    {
        throw std::invalid_argument("Invalid orbital source projection dimension or tolerance");
    }
    check_matrix(h, n, n);
    double norm = 0;
    double defect = 0;
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const auto v = h[i + static_cast<std::size_t>(j)*n];
            norm = std::hypot(norm, std::abs(v));
            defect = std::hypot(defect, std::abs(v-std::conj(h[j + static_cast<std::size_t>(i)*n])));
        }
    }
    if (!std::isfinite(norm) || !std::isfinite(defect) || defect > relative_tolerance * std::max(1., norm))
    {
        throw std::invalid_argument("Moving-frame H exceeds its Hermitian compatibility tolerance");
    }
    for (int j = 0; j < n; ++j)
    {
        h[j + static_cast<std::size_t>(j)*n] = h[j + static_cast<std::size_t>(j)*n].real();
        for (int i = 0; i < j; ++i)
        {
            const auto ij = i + static_cast<std::size_t>(j)*n;
            const auto ji = j + static_cast<std::size_t>(i)*n;
            h[ij] = 0.5*h[ij] + 0.5*std::conj(h[ji]);
            h[ji] = std::conj(h[ij]);
        }
    }
    return defect/2;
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
    prepare_quadrature(energies, timestep_, nodes_for(rule), free_phase_, weights_);
    if (rule == InteractionSourceRule::CoupledMidpointEndpoints)
    {
        // With half a step as the time unit the common nodes 0, 1/2, 1
        // have coordinates 0, 1, 2. The last source lies beyond this stage.
        prepare_quadrature(energies, timestep_/2, {0., 1., 2.}, half_phase_, half_weights_);
    }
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
    return cayley_update(n, bands_, basis_->timestep_, basis_->vectors_, basis_->free_phase_,
                         left_, std::move(matrix));
}
InteractionPictureCoupledStep::InteractionPictureCoupledStep(std::shared_ptr<const InteractionPictureBasis> basis,
                                                             int bands, const Matrix& left_orbitals,
                                                             const Matrix& left_hamiltonian)
    : basis_(std::move(basis)), bands_(bands)
{
    if (!basis_ || bands < 1 || bands > basis_->size_ || basis_->half_weights_.size() != 3)
    {
        throw std::invalid_argument("Invalid coupled orbital interval");
    }
    const int n = basis_->size_;
    check_matrix(left_orbitals, n, bands);
    left_ = product(basis_->vectors_, 'C', left_orbitals, n, bands);
    left_difference_ = basis_->transform_difference(left_hamiltonian);
}

InteractionPictureStages InteractionPictureCoupledStep::apply(const Matrix& midpoint_hamiltonian,
                                                              const Matrix& right_hamiltonian) const
{
    const Matrix middle = basis_->transform_difference(midpoint_hamiltonian);
    const Matrix right = basis_->transform_difference(right_hamiltonian);
    const auto stage = [&](double timestep, const Matrix& phase, const std::vector<Matrix>& weight) {
        Matrix integral(middle.size());
        for (std::size_t j = 0; j < integral.size(); ++j)
        {
            integral[j] = weight[0][j] * left_difference_[j] + weight[1][j] * middle[j] + weight[2][j] * right[j];
        }
        return cayley_update(basis_->size_, bands_, timestep, basis_->vectors_, phase, left_, std::move(integral));
    };
    InteractionPictureStages result;
    result.midpoint = stage(basis_->timestep_/2, basis_->half_phase_, basis_->half_weights_);
    result.endpoint = stage(basis_->timestep_, basis_->free_phase_, basis_->weights_);
    return result;
}

InteractionPictureStages InteractionPictureCoupledStep::predict(const std::vector<const Matrix*>& accepted) const
{
    const std::size_t count = accepted.size();
    if (count == 0 || count > 4)
    {
        throw std::invalid_argument("Orbital predictor needs one to four accepted sources");
    }
    for (const auto* h : accepted)
    {
        if (!h) throw std::invalid_argument("Missing orbital predictor source");
        check_matrix(*h, basis_->size_, basis_->size_);
    }
    const auto interpolate = [&](double x) {
        // Newton backward polynomial about the most recent endpoint. Accumulate
        // adjacent differences so a large static Hamiltonian cancels exactly.
        const double quadratic = count >= 3 ? x * (x + 1) / 2 : 0;
        const double cubic = count == 4 ? x * (x + 1) * (x + 2) / 6 : 0;
        const double weights[] = {x + quadratic + cubic, -quadratic - 2*cubic, cubic};
        Matrix h = *accepted.back();
        for (std::size_t lag = 0; lag + 1 < count; ++lag)
        {
            const Matrix& newer = *accepted[count-1-lag];
            const Matrix& older = *accepted[count-2-lag];
            for (std::size_t i = 0; i < h.size(); ++i)
            {
                h[i] += weights[lag] * (newer[i] - older[i]);
            }
        }
        return h;
    };
    return apply(interpolate(0.5), interpolate(1.0));
}

}
