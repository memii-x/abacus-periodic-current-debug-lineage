#include "kspace_covariant_derivative.h"

#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Matrix = ModuleBase::ComplexMatrix;
using Complex = std::complex<double>;
const Complex imaginary(0.0, 1.0);
const double pi = std::acos(-1.0);

Matrix adjoint(const Matrix& matrix)
{
    return ModuleBase::transpose(matrix, true);
}

Matrix identity(const int size)
{
    Matrix result(size, size);
    result.set_as_identity_matrix();
    return result;
}

void diagonalize_hermitian(Matrix& vectors, std::vector<double>& values)
{
    const int size = vectors.nr;
    const int workspace_size = 2 * size;
    std::vector<Complex> work(workspace_size);
    std::vector<double> real_work(3 * size);
    values.resize(size);
    int info = 0;
    LapackConnector::zheev('V', 'U', size, vectors, size, values.data(), work.data(), workspace_size,
                          real_work.data(), &info);
    if (info != 0)
    {
        throw std::runtime_error("sHG occupied eigendecomposition failed");
    }
}

Matrix inverse_at_wilson_cut(Matrix matrix)
{
    const int size = matrix.nr;
    const int workspace_size = 2 * size;
    std::vector<int> pivots(size);
    std::vector<Complex> work(workspace_size);
    int info = 0;
    LapackConnector::zgetrf(size, size, matrix, size, pivots.data(), &info);
    if (info == 0)
    {
        LapackConnector::zgetri(size, matrix, size, pivots.data(), work.data(), workspace_size, &info);
    }
    if (info != 0)
    {
        throw std::domain_error("sHG Wilson loop is on the selected logarithm branch cut");
    }
    return matrix;
}

Matrix fourier_derivative(const int size, const double field_component)
{
    Matrix derivative(size, size);
    const int max_mode = (size - 1) / 2;
    const double frequency = 2.0 * pi / size;
    std::vector<double> coefficients(size, 0.0);
    for (int distance = 1; distance < size; ++distance)
    {
        for (int mode = 1; mode <= max_mode; ++mode)
        {
            coefficients[distance] -= 2.0 * frequency * mode * std::sin(frequency * mode * distance);
        }
        coefficients[distance] *= field_component;
    }
    for (int i = 0; i < size; ++i)
    {
        for (int j = 0; j < i; ++j)
        {
            derivative(i, j) = coefficients[i - j];
            derivative(j, i) = -derivative(i, j);
        }
    }
    return derivative;
}

Matrix polar_decompose(const Matrix& overlap, Matrix& left, Matrix& right, std::vector<double>& singular)
{
    right = adjoint(overlap) * overlap;
    diagonalize_hermitian(right, singular);
    const double gram_floor = 64.0 * std::numeric_limits<double>::epsilon();
    const double scale = std::max(1.0, singular.back());
    if (!(singular.front() > gram_floor * scale))
    {
        throw std::domain_error("sHG occupied cross-k overlap is singular or ill-conditioned");
    }
    left = overlap * right;
    for (int col = 0; col < left.nc; ++col)
    {
        singular[col] = std::sqrt(singular[col]);
        for (int row = 0; row < left.nr; ++row)
        {
            left(row, col) /= singular[col];
        }
    }
    return left * adjoint(right);
}

Matrix polar_adjoint(const Matrix& input, const Matrix& left, const Matrix& right,
                     const std::vector<double>& singular)
{
    const Matrix rotated = adjoint(left) * input * right;
    Matrix skew = rotated - adjoint(rotated);
    for (int row = 0; row < skew.nr; ++row)
    {
        for (int col = 0; col < skew.nc; ++col)
        {
            skew(row, col) /= singular[row] + singular[col];
        }
    }
    return left * skew * adjoint(right);
}

void wilson_eigensystem(const Matrix& wilson, const double center, Matrix& vectors, std::vector<double>& phases)
{
    const Matrix unit = identity(wilson.nr);
    const Matrix rotated = std::polar(1.0, -center) * wilson;
    const Matrix denominator = unit + rotated;
    const Matrix cayley = imaginary * (unit - rotated) * inverse_at_wilson_cut(denominator);
    vectors = 0.5 * (cayley + adjoint(cayley));
    diagonalize_hermitian(vectors, phases);
    for (double& phase : phases)
    {
        phase = 2.0 * std::atan(phase);
        if (pi - std::abs(phase) < 1e-7)
        {
            throw std::domain_error("sHG Wilson loop is too close to the selected logarithm branch cut");
        }
        phase += center;
    }
}

Matrix wilson_power(const Matrix& vectors, const std::vector<double>& phases, const double power)
{
    Matrix diagonal(vectors.nc, vectors.nc);
    for (int col = 0; col < vectors.nc; ++col)
    {
        diagonal(col, col) = std::polar(1.0, power * phases[col]);
    }
    return vectors * diagonal * adjoint(vectors);
}

Matrix wilson_power_adjoint(const Matrix& input, const Matrix& vectors, const std::vector<double>& phases,
                            const double power)
{
    Matrix rotated = adjoint(vectors) * input * vectors;
    for (int row = 0; row < rotated.nr; ++row)
    {
        for (int col = 0; col < rotated.nc; ++col)
        {
            const double mean_phase = 0.5 * (phases[row] + phases[col]);
            const double half_difference = 0.5 * (phases[row] - phases[col]);
            const double ratio = std::abs(half_difference) < 1e-8
                               ? power : std::sin(power * half_difference) / std::sin(half_difference);
            rotated(row, col) *= ratio * std::polar(1.0, (1.0 - power) * mean_phase);
        }
    }
    return vectors * rotated * adjoint(vectors);
}
} // namespace

Matrix unitary_overlap_factor(const Matrix& overlap)
{
    if (overlap.nr == 0 || overlap.nr != overlap.nc)
    {
        throw std::invalid_argument("occupied gauge alignment requires a nonempty square overlap");
    }
    Matrix left;
    Matrix right;
    std::vector<double> singular;
    return polar_decompose(overlap, left, right, singular);
}

std::vector<SpectralKString> spectral_k_strings(const std::array<int, 3>& mesh,
                                                const std::array<std::array<double, 3>, 3>& lattice_bohr,
                                                const std::array<double, 3>& field_ha)
{
    int mesh_size = 1;
    for (const int extent : mesh)
    {
        if (extent <= 0 || extent > std::numeric_limits<int>::max() / mesh_size)
        {
            throw std::invalid_argument("sHG requires a finite nonempty full uniform k mesh");
        }
        mesh_size *= extent;
    }
    const std::array<int, 3> strides = {{1, mesh[0], mesh[0] * mesh[1]}};
    std::vector<SpectralKString> strings;
    for (int axis = 0; axis < 3; ++axis)
    {
        double field_component = 0.0;
        for (int cart = 0; cart < 3; ++cart)
        {
            field_component += field_ha[cart] * lattice_bohr[axis][cart] / (2.0 * pi);
        }
        if (!std::isfinite(field_component))
        {
            throw std::invalid_argument("sHG field and lattice must be finite");
        }
        if (field_component == 0.0)
        {
            continue;
        }
        if (mesh[axis] < 3)
        {
            throw std::invalid_argument("sHG spectral field direction requires at least three k points");
        }
        const Matrix derivative = fourier_derivative(mesh[axis], field_component);
        for (int ik = 0; ik < mesh_size; ++ik)
        {
            const int axis_index = (ik / strides[axis]) % mesh[axis];
            if (axis_index != 0)
            {
                continue;
            }
            SpectralKString string;
            string.derivative = derivative;
            string.axis = axis;
            for (int offset = 0; offset < mesh[axis]; ++offset)
            {
                string.indices.push_back(ik + offset * strides[axis]);
            }
            strings.push_back(std::move(string));
        }
    }
    return strings;
}

PeriodicOccupiedFrame::PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap)
{
    initialize(occupied, cross_overlap);
    wilson_eigensystem(prefix_.back(), branch_center_, wilson_vectors_, wilson_phases_);
    form_transport();
}

PeriodicOccupiedFrame::PeriodicOccupiedFrame(const KSpaceMatrices& occupied,
                                             const KSpaceMatrices& cross_overlap,
                                             const PeriodicOccupiedFrame& previous_geometry)
    : PeriodicOccupiedFrame(occupied, cross_overlap, previous_geometry.wilson_phases_)
{
}

PeriodicOccupiedFrame::PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                                             const std::vector<double>& previous)
{
    initialize(occupied, cross_overlap);
    const int count = prefix_.back().nr;
    if (count < 1 || static_cast<int>(previous.size()) != count
        || !std::is_sorted(previous.begin(), previous.end())
        || !std::all_of(previous.begin(), previous.end(), [](double value) { return std::isfinite(value); })
        || previous.back() - previous.front() >= 2.0 * pi)
    {
        throw std::invalid_argument("sHG ionic Wilson continuation requires matching occupied dimensions");
    }
    const double two_pi = 2.0 * pi;
    Matrix scratch;
    std::vector<double> wrapped;
    bool valid_chart = false;
    for (const double offset : {0.0, 2e-5, -2e-5, 2e-3, -2e-3})
    {
        try
        {
            const double center = 0.5 * (previous.front() + previous.back()) + offset;
            wilson_eigensystem(prefix_.back(), center, scratch, wrapped);
            valid_chart = true;
            break;
        }
        catch (const std::domain_error&)
        {
            // Try another temporary chart before matching the unwrapped phases.
        }
    }
    if (!valid_chart)
    {
        throw std::domain_error("sHG could not sample a Wilson chart at the new ionic geometry");
    }
    const double phase_sum = std::accumulate(wrapped.begin(), wrapped.end(), 0.0);
    const double previous_sum = std::accumulate(previous.begin(), previous.end(), 0.0);
    const int winding = static_cast<int>(std::llround((previous_sum - phase_sum) / two_pi));
    int turns = winding / count;
    int rotation = winding % count;
    if (rotation < 0)
    {
        rotation += count;
        --turns;
    }
    // A common logarithm cut permits cyclic permutations of sorted phases.
    // Restore the previous phase sum modulo small ionic changes, then center
    // the cut inside the empty arc of that continuous lift.
    const double lowest = wrapped[rotation] + turns * two_pi;
    const double highest = rotation == 0 ? wrapped.back() + turns * two_pi
                                         : wrapped[rotation - 1] + (turns + 1) * two_pi;
    branch_center_ = 0.5 * (lowest + highest);
    wilson_eigensystem(prefix_.back(), branch_center_, wilson_vectors_, wilson_phases_);
    for (int band = 0; band < count; ++band)
    {
        if (std::abs(wilson_phases_[band] - previous[band]) >= pi)
        {
            throw std::domain_error("sHG ionic motion leaves the continuous Wilson phase chart");
        }
    }
    form_transport();
}

PeriodicOccupiedFrame::PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                                             const PeriodicOccupiedFrame* branch_reference)
    : PeriodicOccupiedFrame(occupied, cross_overlap, branch_reference, false)
{
}

PeriodicOccupiedFrame::PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                                             const PeriodicOccupiedFrame* branch_reference, const bool wide_initial_branch)
{
    initialize(occupied, cross_overlap);
    if (branch_reference)
    {
        branch_center_ = branch_reference->branch_center_;
        wilson_eigensystem(prefix_.back(), branch_center_, wilson_vectors_, wilson_phases_);
        form_transport();
        return;
    }
    // Find a numerically valid chart, then put its cut in the largest empty
    // spectral gap. A merely nonsingular principal cut can split an almost
    // degenerate group and trap descent against an artificial energy jump.
    const int samples = 2 * prefix_.back().nr + 1;
    for (int candidate = 0; candidate < samples; ++candidate)
    {
        const int signed_index = candidate % 2 == 0 ? -candidate / 2 : (candidate + 1) / 2;
        branch_center_ = 2.0 * pi * signed_index / samples;
        try
        {
            wilson_eigensystem(prefix_.back(), branch_center_, wilson_vectors_, wilson_phases_);
            double largest_gap = -1.0;
            double cut = 0.0;
            double selected_center = 0.0;
            const double gap_tolerance = 1e-10;
            for (std::size_t i = 0; i < wilson_phases_.size(); ++i)
            {
                const double next = i + 1 < wilson_phases_.size() ? wilson_phases_[i + 1]
                                                                 : wilson_phases_.front() + 2.0 * pi;
                const double gap = next - wilson_phases_[i];
                largest_gap = std::max(largest_gap, gap);
            }
            bool selected = false;
            for (std::size_t i = 0; i < wilson_phases_.size(); ++i)
            {
                const double next = i + 1 < wilson_phases_.size() ? wilson_phases_[i + 1]
                                                                 : wilson_phases_.front() + 2.0 * pi;
                const double gap = next - wilson_phases_[i];
                const double midpoint = 0.5 * (next + wilson_phases_[i]);
                const double center = std::remainder(midpoint - pi, 2.0 * pi);
                // Numerical ties prefer the cut closest to the principal cut,
                // then the smaller signed center. Neither rule depends on E.
                const bool tied = std::abs(gap - largest_gap) <= gap_tolerance;
                const bool closer = std::abs(center) < std::abs(selected_center) - gap_tolerance;
                const bool same_distance = std::abs(std::abs(center) - std::abs(selected_center)) <= gap_tolerance;
                if (tied && (!selected || closer || (same_distance && center < selected_center - gap_tolerance)))
                {
                    selected = true;
                    cut = midpoint;
                    selected_center = center;
                }
            }
            const double boundary_gap = wilson_phases_.front() + 2.0 * pi - wilson_phases_.back();
            if (boundary_gap >= 0.1 * largest_gap)
            {
                // Recenter inside the existing empty arc without changing any
                // unwrapped eigenphase. This preserves weak-field references
                // and avoids noise-dependent choices between comparable gaps.
                if (wide_initial_branch)
                {
                    branch_center_ = 0.5 * (wilson_phases_.front() + wilson_phases_.back());
                }
                // Default: retain the original cut exactly when its gap is
                // adequate, preserving weak-field +/-E branch matching.
            }
            else
            {
                branch_center_ = std::remainder(cut - pi, 2.0 * pi);
            }
            wilson_eigensystem(prefix_.back(), branch_center_, wilson_vectors_, wilson_phases_);
            form_transport();
            return;
        }
        catch (const std::domain_error&)
        {
            // Only reference initialization may change the branch.
        }
    }
    throw std::domain_error("sHG could not choose a Wilson branch for the initial occupied manifold");
}

void PeriodicOccupiedFrame::initialize(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap)
{
    if (occupied.empty() || occupied.size() != cross_overlap.size() || occupied.front().nc == 0)
    {
        throw std::invalid_argument("sHG spectral string has inconsistent cross-k data");
    }
    const std::size_t size = occupied.size();
    const int columns = occupied.front().nc;
    const int rows = occupied.front().nr;
    occupied_ = occupied;
    cross_overlap_ = cross_overlap;
    polar_left_.resize(size);
    polar_right_.resize(size);
    singular_values_.resize(size);
    links_.resize(size);
    prefix_.resize(size + 1);
    twist_.resize(size);
    transport_.resize(size);
    prefix_[0] = identity(columns);
    for (std::size_t i = 0; i < size; ++i)
    {
        if (occupied[i].nc != columns || occupied[i].nr != rows
            || cross_overlap[i].nr != rows || cross_overlap[i].nc != rows)
        {
            throw std::invalid_argument("sHG spectral string requires a common AO and occupied layout");
        }
    }
    for (std::size_t i = 0; i < size; ++i)
    {
        const std::size_t next = (i + 1) % size;
        const Matrix overlap = adjoint(occupied[i]) * cross_overlap[i] * occupied[next];
        links_[i] = polar_decompose(overlap, polar_left_[i], polar_right_[i], singular_values_[i]);
        prefix_[i + 1] = prefix_[i] * links_[i];
    }
}

void PeriodicOccupiedFrame::form_transport()
{
    const std::size_t size = transport_.size();
    for (std::size_t i = 0; i < size; ++i)
    {
        const double power = -static_cast<double>(i) / size;
        twist_[i] = wilson_power(wilson_vectors_, wilson_phases_, power);
        transport_[i] = twist_[i] * prefix_[i];
    }
}

const KSpaceMatrices& PeriodicOccupiedFrame::transport() const
{
    return transport_;
}

KSpaceMatrices PeriodicOccupiedFrame::push_forward(const KSpaceMatrices& input) const
{
    if (input.size() != transport_.size())
    {
        throw std::invalid_argument("sHG periodic transport received an incomplete k string");
    }
    KSpaceMatrices output(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (input[i].nc != transport_[i].nr)
        {
            throw std::invalid_argument("sHG periodic transport received the wrong occupied layout");
        }
        output[i] = input[i] * adjoint(transport_[i]);
    }
    return output;
}

KSpaceMatrices PeriodicOccupiedFrame::pull_back(const KSpaceMatrices& input) const
{
    if (input.size() != transport_.size())
    {
        throw std::invalid_argument("sHG periodic transport received an incomplete k string");
    }
    KSpaceMatrices output(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (input[i].nc != transport_[i].nr)
        {
            throw std::invalid_argument("sHG periodic transport received the wrong occupied layout");
        }
        output[i] = input[i] * transport_[i];
    }
    return output;
}

void PeriodicOccupiedFrame::differentiate(const KSpaceMatrices& transport_adjoint,
                                          KSpaceMatrices& occupied_adjoint,
                                          KSpaceMatrices& cross_overlap_adjoint) const
{
    const std::size_t size = transport_.size();
    if (transport_adjoint.size() != size || occupied_adjoint.size() != size
        || (!cross_overlap_adjoint.empty() && cross_overlap_adjoint.size() != size))
    {
        throw std::invalid_argument("sHG periodic transport adjoint received an incomplete k string");
    }
    const Matrix zero = 0.0 * prefix_.front();
    KSpaceMatrices prefix_adjoint(size + 1, zero);
    for (std::size_t i = 0; i < size; ++i)
    {
        const Matrix twist_adjoint = transport_adjoint[i] * adjoint(prefix_[i]);
        const double power = -static_cast<double>(i) / size;
        prefix_adjoint.back() += wilson_power_adjoint(twist_adjoint, wilson_vectors_, wilson_phases_, power);
        prefix_adjoint[i] += adjoint(twist_[i]) * transport_adjoint[i];
    }
    for (std::size_t i = size; i-- > 0;)
    {
        const std::size_t next = (i + 1) % size;
        const Matrix link_adjoint = adjoint(prefix_[i]) * prefix_adjoint[i + 1];
        prefix_adjoint[i] += prefix_adjoint[i + 1] * adjoint(links_[i]);
        const Matrix overlap_adjoint = polar_adjoint(link_adjoint, polar_left_[i], polar_right_[i], singular_values_[i]);
        occupied_adjoint[i] += cross_overlap_[i] * occupied_[next] * adjoint(overlap_adjoint);
        occupied_adjoint[next] += adjoint(cross_overlap_[i]) * occupied_[i] * overlap_adjoint;
        if (!cross_overlap_adjoint.empty())
        {
            cross_overlap_adjoint[i] += occupied_[i] * overlap_adjoint * adjoint(occupied_[next]);
        }
    }
}
} // namespace module_rt
