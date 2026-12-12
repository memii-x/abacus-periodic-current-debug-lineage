#include "imag_time_symmetry.h"
#include "imag_time_hybrid.h"

#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace module_rt
{
void ImagTimeExecution::for_each(const int count, const std::function<void(int)>& operation) const
{
    std::vector<std::exception_ptr> errors(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threads)
#endif
    for (int i = rank; i < count; i += ranks)
    {
        try { operation(i); }
        catch (...) { errors[i] = std::current_exception(); }
    }
    int failure = 0;
    for (const auto& error : errors)
    {
        if (error)
        {
            try { std::rethrow_exception(error); }
            catch (const std::domain_error&) { failure = std::max(failure, 1); }
            catch (...) { failure = 2; }
        }
    }
    if (maximum) { maximum(failure); }
    if (failure)
    {
        // All ranks must choose the same recoverable/fatal path before their
        // next collective, including ranks with no assigned k point or string.
        if (failure == 2)
        {
            throw std::runtime_error("sHG distributed kernel failed with a nonrecoverable exception");
        }
        throw std::domain_error("sHG distributed trial crossed a singular link or metric");
    }
}

void ImagTimeExecution::sum(KSpaceMatrices& matrices) const
{
    if (sum_complex)
    {
        for (auto& matrix : matrices) { sum_complex(matrix.c, matrix.size); }
    }
}

double ImagTimeExecution::sum(double value) const
{
    if (sum_real) { sum_real(&value, 1); }
    return value;
}

namespace
{
using Matrix = ModuleBase::ComplexMatrix;
using Complex = std::complex<double>;
const Complex imaginary(0.0, 1.0);

Matrix adjoint(const Matrix& matrix)
{
    return ModuleBase::transpose(matrix, true);
}

Matrix hermitian_part(const Matrix& matrix)
{
    return 0.5 * (matrix + adjoint(matrix));
}

std::vector<double> hermitian_eigensystem(Matrix& matrix)
{
    const int size = matrix.nr;
    const int workspace_size = 2 * size;
    std::vector<Complex> work(workspace_size);
    std::vector<double> real_work(3 * size);
    std::vector<double> eigenvalues(size);
    int info = 0;
    LapackConnector::zheev('V', 'U', size, matrix, size, eigenvalues.data(), work.data(), workspace_size,
                          real_work.data(), &info);
    if (info != 0)
    {
        throw std::domain_error("sHG local Hermitian eigendecomposition failed");
    }
    return eigenvalues;
}

Matrix metric_inverse_power(Matrix matrix, const double power)
{
    const std::vector<double> eigenvalues = hermitian_eigensystem(matrix);
    if (!(eigenvalues.front() > 1e-12))
    {
        throw std::domain_error("sHG metric or occupied Gram matrix is not positive definite");
    }
    Matrix diagonal(matrix.nr, matrix.nr);
    for (int i = 0; i < matrix.nr; ++i)
    {
        diagonal(i, i) = std::pow(eigenvalues[i], power);
    }
    return matrix * diagonal * adjoint(matrix);
}

KSpaceMatrices select(const KSpaceMatrices& matrices, const SpectralKString& string)
{
    KSpaceMatrices result;
    result.reserve(string.indices.size());
    for (const int ik : string.indices)
    {
        result.push_back(matrices[ik]);
    }
    return result;
}

KSpaceMatrices spectral_apply(const Matrix& derivative, const KSpaceMatrices& input)
{
    const Matrix zero(input.front().nr, input.front().nc);
    KSpaceMatrices output(input.size(), zero);
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        for (std::size_t j = 0; j < input.size(); ++j)
        {
            ModuleBase::scale_accumulate(derivative(i, j), input[j], output[i]);
        }
    }
    return output;
}

double real_inner(const Matrix& left, const Matrix& right)
{
    double result = 0.0;
    for (int i = 0; i < left.size; ++i)
    {
        result += std::real(std::conj(left.c[i]) * right.c[i]);
    }
    return result;
}

void for_each_point(const ImagTimeExecution& execution, const int full_size,
                    const ImagTimePointReduction* reduction,
                    const std::function<void(int)>& operation)
{
    if (!reduction)
    {
        execution.for_each(full_size, operation);
        return;
    }
    const auto& representatives = reduction->representatives();
    execution.for_each(representatives.size(), [&](const int index) {
        operation(representatives[index]);
    });
}

double point_weight(const ImagTimePointReduction* reduction, const int point)
{
    if (!reduction) { return 1.0; }
    return reduction->multiplicities()[point];
}

KSpaceMatrices retract(const KSpaceMatrices& occupied, const KSpaceMatrices& metric,
                       const ImagTimeExecution& execution, const ImagTimePointReduction* reduction)
{
    const Matrix zero(occupied.front().nr, occupied.front().nc);
    KSpaceMatrices result(occupied.size(), zero);
    for_each_point(execution, occupied.size(), reduction, [&](const int ik) {
        Matrix columns = occupied[ik];
        if (reduction) { columns = reduction->project_coefficients(ik, columns); }
        const Matrix gram = adjoint(columns) * metric[ik] * columns;
        const Matrix normalization = metric_inverse_power(gram, -0.5);
        result[ik] = columns * normalization;
    });
    execution.sum(result);
    if (reduction) { result = reduction->restore_coefficients(result, execution); }
    return result;
}

struct SolverState
{
    ImagTimeHybridResult result;
    KSpaceMatrices tangent;
};

SolverState solver_state(const HybridFiniteFieldOperator& field, const MaterialObjective& material,
                         const KSpaceMatrices& inverse_metric, const KSpaceMatrices& occupied,
                         const HybridFieldEvaluation* branch_reference,
                         const ImagTimePointReduction* reduction)
{
    SolverState state;
    state.result.occupied = occupied;
    // Reject invalid geometric trials before rebuilding density and potential.
    if (reduction) { state.result.field = field.evaluate_reduced(occupied, branch_reference); }
    else { state.result.field = field.evaluate(occupied, branch_reference, false); }
    const MaterialEvaluation base = material(occupied);
    state.result.energy = base.energy + state.result.field.energy;
    const Matrix zero_multiplier(occupied.front().nc, occupied.front().nc);
    const Matrix zero_tangent(occupied.front().nr, occupied.front().nc);
    state.result.multipliers.resize(occupied.size(), zero_multiplier);
    state.tangent.resize(occupied.size(), zero_tangent);
    if (base.gradient.size() != occupied.size() || !std::isfinite(state.result.energy))
    {
        throw std::invalid_argument("sHG material objective must supply a finite energy and one gradient per k");
    }
    KSpaceMatrices gradients = base.gradient;
    for (std::size_t ik = 0; ik < occupied.size(); ++ik)
    {
        gradients[ik] += state.result.field.gradient[ik];
    }
    if (reduction)
    {
        const KSpaceMatrices projected = reduction->mean_representative_covectors(gradients, field.execution());
        const KSpaceMatrices restored = reduction->restore_covectors(projected, field.execution());
        double error = 0.0;
        double scale = 0.0;
        std::vector<double> errors(gradients.size(), 0.0);
        std::vector<double> scales(gradients.size(), 0.0);
        field.execution().for_each(gradients.size(), [&](const int ik) {
            const Matrix dual = adjoint(occupied[ik]);
            const Matrix normal = hermitian_part(dual * gradients[ik]);
            const Matrix restored_normal = hermitian_part(dual * restored[ik]);
            const Matrix metric_columns = field.metric()[ik] * occupied[ik];
            const Matrix tangent_covector = gradients[ik] - metric_columns * normal;
            const Matrix restored_tangent = restored[ik] - metric_columns * restored_normal;
            const Matrix difference = tangent_covector - restored_tangent;
            errors[ik] = real_inner(difference, difference);
            scales[ik] = real_inner(tangent_covector, tangent_covector);
        });
        for (const double value : errors) { error += value; }
        for (const double value : scales) { scale += value; }
        error = field.execution().sum(error);
        scale = field.execution().sum(scale);
        if (error > 1e-12 * std::max(1.0, scale))
        {
            const auto material_mean = reduction->mean_representative_covectors(base.gradient, field.execution());
            const auto material_image = reduction->restore_covectors(material_mean, field.execution());
            double material_error = 0.0;
            for (std::size_t ik = 0; ik < gradients.size(); ++ik)
            {
                const Matrix difference = base.gradient[ik] - material_image[ik];
                material_error += real_inner(difference, difference);
            }
            std::ostringstream message;
            message << "sHG full field/material tangent violates magnetic covariance; tangent_norm=" << std::sqrt(scale)
                    << " error_norm=" << std::sqrt(error) << " material_error_norm=" << std::sqrt(material_error);
            throw std::domain_error(message.str());
        }
        gradients = projected;
    }
    std::vector<double> residuals(occupied.size(), 0.0);
    for_each_point(field.execution(), occupied.size(), reduction, [&](const int ik) {
        const Matrix& gradient = gradients[ik];
        Matrix& multiplier = state.result.multipliers[ik];
        multiplier = hermitian_part(adjoint(occupied[ik]) * gradient);
        Matrix& tangent = state.tangent[ik];
        tangent = inverse_metric[ik] * gradient - occupied[ik] * multiplier;
        const Matrix weighted_tangent = field.metric()[ik] * tangent;
        residuals[ik] = point_weight(reduction, ik) * real_inner(tangent, weighted_tangent);
    });
    field.execution().sum(state.tangent);
    field.execution().sum(state.result.multipliers);
    if (reduction)
    {
        state.tangent = reduction->restore_coefficients(state.tangent, field.execution());
        state.result.multipliers = reduction->restore_multipliers(state.result.multipliers, field.execution());
    }
    double squared_residual = 0.0;
    for (const double value : residuals) { squared_residual += value; }
    squared_residual = field.execution().sum(squared_residual);
    state.result.residual = std::sqrt(squared_residual / (occupied.size() * occupied.front().nc));
    return state;
}
} // namespace

HybridFiniteFieldOperator::HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                                                     const std::array<std::array<double, 3>, 3>& lattice_bohr,
                                                     const std::array<double, 3>& field_ha,
                                                     HybridFieldGeometry geometry)
    : HybridFiniteFieldOperator(mesh, lattice_bohr, field_ha, std::move(geometry), ImagTimeExecution())
{
}

HybridFiniteFieldOperator::HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                                                     const std::array<std::array<double, 3>, 3>& lattice_bohr,
                                                     const std::array<double, 3>& field_ha,
                                                     HybridFieldGeometry geometry,
                                                     const ImagTimeExecution& execution)
{
    execution_ = execution;
    strings_ = spectral_k_strings(mesh, lattice_bohr, field_ha);
    const std::size_t mesh_size = static_cast<std::size_t>(mesh[0]) * mesh[1] * mesh[2];
    if (geometry.metric.size() != mesh_size || geometry.source_dipole.size() != mesh_size)
    {
        throw std::invalid_argument("sHG metric and source dipole must span the full k mesh");
    }
    const int rows = geometry.metric.front().nr;
    for (int axis = 0; axis < 3; ++axis)
    {
        const auto& images = geometry.ao_images[axis];
        if (!images.empty() && static_cast<int>(images.size()) != rows)
        {
            throw std::invalid_argument("sHG image indices must match the AO layout");
        }
        for (int cart = 0; cart < 3; ++cart)
        {
            field_projection_[axis] += lattice_bohr[axis][cart] * field_ha[cart];
        }
    }
    for (std::size_t ik = 0; ik < mesh_size; ++ik)
    {
        if (rows <= 0 || geometry.metric[ik].nr != rows || geometry.metric[ik].nc != rows
            || geometry.source_dipole[ik].nr != rows || geometry.source_dipole[ik].nc != rows)
        {
            throw std::invalid_argument("sHG metric and source dipole require a common square AO layout");
        }
    }
    for (const SpectralKString& string : strings_)
    {
        if (geometry.cross_overlap[string.axis].size() != mesh_size)
        {
            throw std::invalid_argument("sHG cross-k overlaps must span every active k string");
        }
    }
    geometry_ = std::move(geometry);
}

HybridFiniteFieldOperator::HybridFiniteFieldOperator(
    const std::array<int, 3>& mesh, const std::array<std::array<double, 3>, 3>& lattice_bohr,
    const std::array<double, 3>& field_ha, HybridFieldGeometry geometry,
    const ImagTimeExecution& execution, const KSpaceMatrices& initial,
    const ImagTimeStringReduction& proposed)
    : HybridFiniteFieldOperator(mesh, lattice_bohr, field_ha, std::move(geometry), execution)
{
    if (proposed.images.size() != strings_.size())
    { throw std::invalid_argument("incomplete proposed magnetic string table"); }
    const auto reference = evaluate_impl(initial, nullptr, false, false, true, nullptr);
    auto validated = std::make_shared<ImagTimeStringReduction>(proposed);
    for (int target = 0; target < static_cast<int>(strings_.size()); ++target)
    {
        auto& image = validated->images[target];
        const int source = image.source;
        if (source < 0 || source >= static_cast<int>(strings_.size()) || proposed.images[source].source != source)
        { throw std::invalid_argument("magnetic string representatives must be independent roots"); }
        if (source == target) { continue; }
        const auto gradient = magnetic_string_gradient_image(image, reference.string_gradients[source]);
        double error = 0.0;
        double scale = 0.0;
        for (std::size_t i = 0; i < gradient.size(); ++i)
        {
            const Matrix difference = gradient[i] - reference.string_gradients[target][i];
            error += real_inner(difference, difference);
            scale += real_inner(reference.string_gradients[target][i], reference.string_gradients[target][i]);
        }
        const double energy_error = std::abs(reference.string_energies[target] - reference.string_energies[source]);
        if (error > 1e-18 * std::max(1.0, scale) || energy_error > 1e-10)
        {
            // Keep this whole string independent if its discrete Wilson chart
            // is not covariant. Never alter the reference polarization sector.
            image.source = target;
            image.permutation.clear();
            image.endpoints.clear();
        }
    }
    string_reduction_ = std::move(validated);
}

int HybridFiniteFieldOperator::independent_strings() const
{
    if (!string_reduction_) { return strings_.size(); }
    int count = 0;
    for (int i = 0; i < static_cast<int>(strings_.size()); ++i)
    { if (string_reduction_->images[i].source == i) { ++count; } }
    return count;
}

HybridFieldEvaluation HybridFiniteFieldOperator::evaluate_reduced(
    const KSpaceMatrices& occupied, const HybridFieldEvaluation* branch_reference) const
{
    return evaluate_impl(occupied, branch_reference, false, true, false, nullptr);
}

const KSpaceMatrices& HybridFiniteFieldOperator::metric() const
{
    return geometry_.metric;
}

const ImagTimeExecution& HybridFiniteFieldOperator::execution() const
{
    return execution_;
}

HybridFieldEvaluation HybridFiniteFieldOperator::evaluate(const KSpaceMatrices& occupied) const
{
    return evaluate(occupied, nullptr);
}

HybridFieldEvaluation HybridFiniteFieldOperator::evaluate(const KSpaceMatrices& occupied,
                                                           const HybridFieldEvaluation* branch_reference) const
{
    return evaluate(occupied, branch_reference, true);
}

HybridFieldEvaluation HybridFiniteFieldOperator::evaluate(const KSpaceMatrices& occupied,
                                                           const HybridFieldEvaluation* branch_reference,
                                                           const bool geometry_derivatives) const
{
    return evaluate_impl(occupied, branch_reference, geometry_derivatives, false, false, nullptr);
}

std::vector<double> HybridFiniteFieldOperator::ionic_phases(const HybridFieldEvaluation& state,
                                                             const int occupied_bands) const
{
    if (occupied_bands < 1 || state.frames.size() != strings_.size())
    {
        throw std::invalid_argument("Invalid occupied dimensions for Wilson phase export");
    }
    std::vector<double> phases(strings_.size() * occupied_bands, 0.0);
    execution_.for_each(strings_.size(), [&](const int i) {
        const auto& frame = state.frames[i];
        if (!frame || static_cast<int>(frame->wilson_phases().size()) != occupied_bands)
        {
            throw std::invalid_argument("Incomplete Wilson frame at an accepted geometry");
        }
        const auto& values = frame->wilson_phases();
        std::copy(values.begin(), values.end(), phases.begin() + i * occupied_bands);
    });
    if (execution_.sum_real && !phases.empty())
    {
        execution_.sum_real(phases.data(), phases.size());
    }
    return phases;
}

HybridFieldEvaluation HybridFiniteFieldOperator::continue_ionic_branch(
    const KSpaceMatrices& occupied, const std::vector<double>& previous_phases) const
{
    if (occupied.empty() || previous_phases.size() != strings_.size() * occupied.front().nc)
    {
        throw std::invalid_argument("Wilson restart must match the active strings and occupied bands");
    }
    return evaluate_impl(occupied, nullptr, false, false, false, &previous_phases);
}

HybridFieldEvaluation HybridFiniteFieldOperator::evaluate_impl(const KSpaceMatrices& occupied,
    const HybridFieldEvaluation* branch_reference, const bool geometry_derivatives,
    const bool reduce_strings, const bool collect_strings, const std::vector<double>* previous_phases) const
{
    if (occupied.size() != geometry_.metric.size() || occupied.front().nc <= 0)
    {
        throw std::invalid_argument("sHG spinors must span the full k mesh with nonempty occupation");
    }
    if (branch_reference && branch_reference->frames.size() != strings_.size())
    {
        throw std::invalid_argument("sHG Wilson branch reference has different k strings");
    }
    const bool reduced = reduce_strings && string_reduction_ && branch_reference && !geometry_derivatives;
    HybridFieldEvaluation result;
    const int rows = geometry_.metric.front().nr;
    const int cols = occupied.front().nc;
    const Matrix zero(rows, rows);
    result.frames.resize(strings_.size());
    if (reduced) { result.frames = branch_reference->frames; }
    if (collect_strings || reduced)
    {
        result.string_gradients.resize(strings_.size());
        for (int index = 0; index < static_cast<int>(strings_.size()); ++index)
        {
            if (reduced && string_reduction_->images[index].source != index) { continue; }
            const Matrix empty(rows, cols);
            result.string_gradients[index].assign(strings_[index].indices.size(), empty);
        }
    }
    if (geometry_derivatives)
    {
        result.geometry_adjoint.metric.resize(occupied.size(), zero);
        result.geometry_adjoint.source_dipole.resize(occupied.size(), zero);
        for (int axis = 0; axis < 3; ++axis)
        {
            const std::size_t link_count = geometry_.cross_overlap[axis].size();
            result.geometry_adjoint.cross_overlap[axis].resize(link_count, zero);
        }
    }
    const Matrix zero_gradient(rows, cols);
    result.gradient.resize(occupied.size(), zero_gradient);
    std::vector<double> energies(occupied.size(), 0.0);
    execution_.for_each(occupied.size(), [&](const int ik) {
        if (occupied[ik].nr != rows || occupied[ik].nc != cols)
        {
            throw std::invalid_argument("sHG spinors must use a common AO and occupied layout");
        }
        result.gradient[ik] = hermitian_part(geometry_.source_dipole[ik]) * occupied[ik];
        energies[ik] = real_inner(occupied[ik], result.gradient[ik]);
        if (geometry_derivatives)
        {
            result.geometry_adjoint.source_dipole[ik] = occupied[ik] * adjoint(occupied[ik]);
        }
    });
    // Strings of one axis are disjoint. Process axes in order to avoid shared
    // gradient/metric writes for fields with several nonzero components.
    std::vector<double> string_energies(strings_.size(), 0.0);
    for (int axis = 0; axis < 3; ++axis)
    {
        execution_.for_each(strings_.size(), [&](const int string_index) {
            const SpectralKString& string = strings_[string_index];
            if (string.axis != axis) { return; }
            if (reduced && string_reduction_->images[string_index].source != string_index) { return; }
            const KSpaceMatrices local_occupied = select(occupied, string);
            const KSpaceMatrices links = select(geometry_.cross_overlap[string.axis], string);
            const PeriodicOccupiedFrame* branch = branch_reference ? branch_reference->frames[string_index].get() : nullptr;
            if (previous_phases)
            {
                const auto begin = previous_phases->begin() + string_index * cols;
                const std::vector<double> phases(begin, begin + cols);
                result.frames[string_index] = std::make_shared<PeriodicOccupiedFrame>(local_occupied, links, phases);
            }
            else
            {
                result.frames[string_index]
                    = std::make_shared<PeriodicOccupiedFrame>(local_occupied, links, branch,
                                                             execution_.wide_initial_wilson_branch);
                if (branch)
                {
                    // A finite trial can jump over the cut without ever sampling
                    // its singular point. Follow the same lift as on an ion move.
                    const auto& old_phases = branch->wilson_phases();
                    const auto& new_phases = result.frames[string_index]->wilson_phases();
                    const double old_sum = std::accumulate(old_phases.begin(), old_phases.end(), 0.0);
                    const double new_sum = std::accumulate(new_phases.begin(), new_phases.end(), 0.0);
                    if (std::abs(new_sum - old_sum) > std::acos(-1.0))
                    {
                        result.frames[string_index] = std::make_shared<PeriodicOccupiedFrame>(local_occupied, links, *branch);
                    }
                }
            }
            const PeriodicOccupiedFrame& frame = *result.frames[string_index];
            const KSpaceMatrices transported = frame.push_forward(local_occupied);
            const KSpaceMatrices differentiated = differentiate_string(string, transported);
            KSpaceMatrices metric_occupied;
            metric_occupied.reserve(string.indices.size());
            for (std::size_t i = 0; i < string.indices.size(); ++i)
            {
                const int ik = string.indices[i];
                metric_occupied.push_back(geometry_.metric[ik] * transported[i]);
            }
            const KSpaceMatrices diff_metric = differentiate_string(string, metric_occupied);
            KSpaceMatrices frame_adjoint;
            frame_adjoint.reserve(string.indices.size());
            const Matrix zero_gradient(rows, cols);
            KSpaceMatrices occupied_adjoint(string.indices.size(), zero_gradient);
            KSpaceMatrices link_adjoint;
            if (geometry_derivatives) { link_adjoint.assign(string.indices.size(), zero); }
            for (std::size_t i = 0; i < string.indices.size(); ++i)
            {
                const int ik = string.indices[i];
                const Matrix& y = transported[i];
                const Matrix& dy = differentiated[i];
                const Matrix metric_dy = geometry_.metric[ik] * dy;
                const Matrix y_adjoint = imaginary * (metric_dy + diff_metric[i]);
                string_energies[string_index] += real_inner(y, imaginary * metric_dy);
                if (geometry_derivatives)
                {
                    result.geometry_adjoint.metric[ik] += hermitian_part(imaginary * dy * adjoint(y));
                }
                occupied_adjoint[i] += y_adjoint * frame.transport()[i];
                frame_adjoint.push_back(adjoint(y_adjoint) * local_occupied[i]);
            }
            frame.differentiate(frame_adjoint, occupied_adjoint, link_adjoint);
            for (std::size_t i = 0; i < string.indices.size(); ++i)
            {
                const int ik = string.indices[i];
                if (!reduced) { result.gradient[ik] += 0.5 * occupied_adjoint[i]; }
                if (collect_strings || reduced)
                { result.string_gradients[string_index][i] = 0.5 * occupied_adjoint[i]; }
                if (geometry_derivatives)
                {
                    result.geometry_adjoint.cross_overlap[string.axis][ik] += link_adjoint[i];
                }
            }
        });
    }
    for (const double energy : energies) { result.energy += energy; }
    if (reduced)
    {
        for (const auto& image : string_reduction_->images) { result.energy += string_energies[image.source]; }
    }
    else { for (const double energy : string_energies) { result.energy += energy; } }
    result.energy = execution_.sum(result.energy) / occupied.size();
    if (!reduced) { execution_.sum(result.gradient); }
    if (collect_strings || reduced)
    {
        for (auto& gradient : result.string_gradients) { execution_.sum(gradient); }
    }
    if (collect_strings)
    {
        result.string_energies = string_energies;
        if (execution_.sum_real && !string_energies.empty())
        { execution_.sum_real(result.string_energies.data(), result.string_energies.size()); }
    }
    if (reduced)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            execution_.for_each(strings_.size(), [&](const int target) {
                if (strings_[target].axis != axis) { return; }
                const auto& image = string_reduction_->images[target];
                KSpaceMatrices gradient = result.string_gradients[image.source];
                if (image.source != target) { gradient = magnetic_string_gradient_image(image, gradient); }
                for (std::size_t i = 0; i < strings_[target].indices.size(); ++i)
                { result.gradient[strings_[target].indices[i]] += gradient[i]; }
            });
        }
        execution_.sum(result.gradient);
        result.string_gradients.clear();
    }
    if (geometry_derivatives)
    {
        execution_.sum(result.geometry_adjoint.metric);
        execution_.sum(result.geometry_adjoint.source_dipole);
        for (auto& links : result.geometry_adjoint.cross_overlap) { execution_.sum(links); }
    }
    return result;
}

KSpaceMatrices HybridFiniteFieldOperator::differentiate_string(const SpectralKString& string,
                                                              const KSpaceMatrices& values) const
{
    const auto& images = geometry_.ao_images[string.axis];
    if (images.empty()) { return spectral_apply(string.derivative, values); }

    // A translated AO centre contributes P=exp(ikL) to its coefficient.
    // Use P D_N P^dagger + i E.L on both Y and S Y. This cancels the
    // corresponding source dipole shift even at the spectral cutoff.
    const double spacing = 2.0 * std::acos(-1.0) / values.size();
    KSpaceMatrices continuous = values;
    for (std::size_t j = 0; j < values.size(); ++j)
    {
        for (int row = 0; row < values[j].nr; ++row)
        {
            if (images[row] == 0) { continue; }
            const auto phase = std::polar(1.0, -spacing * j * images[row]);
            for (int band = 0; band < values[j].nc; ++band)
            {
                continuous[j](row, band) *= phase;
            }
        }
    }
    auto result = spectral_apply(string.derivative, continuous);
    for (std::size_t j = 0; j < values.size(); ++j)
    {
        for (int row = 0; row < values[j].nr; ++row)
        {
            if (images[row] == 0) { continue; }
            const auto phase = std::polar(1.0, spacing * j * images[row]);
            const auto connection = imaginary * (field_projection_[string.axis] * images[row]);
            for (int band = 0; band < values[j].nc; ++band)
            {
                result[j](row, band) = phase * result[j](row, band) + connection * values[j](row, band);
            }
        }
    }
    return result;
}

KSpaceMatrices HybridFiniteFieldOperator::apply_derivative(const HybridFieldEvaluation& state,
                                                          const KSpaceMatrices& input) const
{
    check_apply_layout(state, input);
    const Matrix zero(input.front().nr, input.front().nc);
    KSpaceMatrices output(input.size(), zero);
    for (std::size_t index = 0; index < strings_.size(); ++index)
    {
        const SpectralKString& string = strings_[index];
        if (!state.frames[index]) { continue; }
        const PeriodicOccupiedFrame& frame = *state.frames[index];
        const KSpaceMatrices packed = select(input, string);
        const KSpaceMatrices transported = frame.push_forward(packed);
        const KSpaceMatrices derivative = differentiate_string(string, transported);
        const KSpaceMatrices unpacked = frame.pull_back(derivative);
        for (std::size_t i = 0; i < string.indices.size(); ++i)
        {
            output[string.indices[i]] += unpacked[i];
        }
    }
    execution_.sum(output);
    return output;
}

KSpaceMatrices HybridFiniteFieldOperator::apply_dipole_closure(const HybridFieldEvaluation& state,
                                                               const KSpaceMatrices& input) const
{
    check_apply_layout(state, input);
    KSpaceMatrices metric_input;
    metric_input.reserve(input.size());
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        metric_input.push_back(geometry_.metric[ik] * input[ik]);
    }
    const KSpaceMatrices derivative = apply_derivative(state, input);
    const KSpaceMatrices metric_derivative = apply_derivative(state, metric_input);
    const Complex half_imaginary(0.0, 0.5);
    KSpaceMatrices result;
    result.reserve(input.size());
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        const Matrix commutator = metric_derivative[ik] - geometry_.metric[ik] * derivative[ik];
        result.push_back(hermitian_part(geometry_.source_dipole[ik]) * input[ik] + half_imaginary * commutator);
    }
    return result;
}

KSpaceMatrices HybridFiniteFieldOperator::apply_frozen_field(const HybridFieldEvaluation& state,
                                                            const KSpaceMatrices& input) const
{
    const KSpaceMatrices derivative = apply_derivative(state, input);
    KSpaceMatrices result = apply_dipole_closure(state, input);
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        result[ik] += imaginary * geometry_.metric[ik] * derivative[ik];
    }
    return result;
}

KSpaceMatrices HybridFiniteFieldOperator::apply_variational_field(const KSpaceMatrices& occupied,
                                                                 const HybridFieldEvaluation& state,
                                                                 const KSpaceMatrices& input) const
{
    check_apply_layout(state, input);
    check_apply_layout(state, occupied);
    KSpaceMatrices dual;
    KSpaceMatrices virtual_input;
    KSpaceMatrices occupied_amplitudes;
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        const Matrix orbital_adjoint = adjoint(occupied[ik]);
        const Matrix gram = orbital_adjoint * occupied[ik];
        const Matrix inverse_gram = metric_inverse_power(gram, -1.0);
        dual.push_back(inverse_gram * orbital_adjoint);
        occupied_amplitudes.push_back(dual.back() * input[ik]);
        virtual_input.push_back(input[ik] - occupied[ik] * occupied_amplitudes.back());
    }
    KSpaceMatrices result = apply_frozen_field(state, virtual_input);
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        const Matrix& gradient = state.gradient[ik];
        const Matrix dual_adjoint = adjoint(dual[ik]);
        result[ik] -= occupied[ik] * (dual[ik] * result[ik]);
        result[ik] += gradient * occupied_amplitudes[ik] + dual_adjoint * (adjoint(gradient) * virtual_input[ik]);
    }
    return result;
}

void HybridFiniteFieldOperator::check_apply_layout(const HybridFieldEvaluation& state,
                                                  const KSpaceMatrices& input) const
{
    if (input.size() != geometry_.metric.size() || state.gradient.size() != input.size()
        || state.frames.size() != strings_.size())
    {
        throw std::invalid_argument("sHG operator action requires a prepared state and full k layout");
    }
    for (std::size_t ik = 0; ik < input.size(); ++ik)
    {
        if (input[ik].nr != geometry_.metric[ik].nr || input[ik].nc != state.gradient[ik].nc)
        {
            throw std::invalid_argument("sHG operator action requires matching AO and occupied layouts");
        }
    }
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const double tolerance,
                                           const int max_iterations)
{
    const KSpaceMatrices identity_preconditioner;
    return solve_imag_time_hybrid(field, material, initial, identity_preconditioner, tolerance, max_iterations);
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations)
{
    const ImagTimeConvergenceCheck orbital_only;
    return solve_imag_time_hybrid(field, material, initial, inverse_preconditioner, tolerance, max_iterations,
                                  orbital_only);
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check)
{
    return solve_imag_time_hybrid(field, material, initial, inverse_preconditioner, tolerance,
                                  max_iterations, convergence_check, nullptr);
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction)
{
    return solve_imag_time_hybrid(field, material, initial, inverse_preconditioner, tolerance,
                                  max_iterations, convergence_check, reduction, material);
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction,
                                           const MaterialObjective& full_material)
{
    const ImagTimeContinuation continuation;
    return solve_imag_time_hybrid(field, material, initial, inverse_preconditioner, tolerance,
                                  max_iterations, convergence_check, reduction, full_material, continuation);
}

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction,
                                           const MaterialObjective& full_material,
                                           const ImagTimeContinuation& continuation)
{
    if (initial.empty() || (reduction && reduction->sources().size() != initial.size()))
    {
        throw std::invalid_argument("invalid sHG magnetic representative layout");
    }
    if (initial.size() != field.metric().size() || !std::isfinite(tolerance)
        || tolerance <= 0.0 || max_iterations < 1
        || (!inverse_preconditioner.empty() && inverse_preconditioner.size() != initial.size()))
    {
        throw std::invalid_argument("invalid sHG imaginary-time solver configuration");
    }
    const Matrix zero_metric(initial.front().nr, initial.front().nr);
    KSpaceMatrices inverse_metric(initial.size(), zero_metric);
    for_each_point(field.execution(), initial.size(), reduction, [&](const int ik) {
        inverse_metric[ik] = metric_inverse_power(field.metric()[ik], -1.0);
    });
    field.execution().sum(inverse_metric);
    if (reduction) { inverse_metric = reduction->restore_inverse_metrics(inverse_metric, field.execution()); }
    const KSpaceMatrices start = retract(initial, field.metric(), field.execution(), reduction);
    // Build every string at the new geometry before reusing representative
    // string evaluations. Old frames contribute only their Wilson chart.
    SolverState state = continuation.branch && reduction
        ? solver_state(field, full_material, inverse_metric, start, continuation.branch, nullptr)
        : solver_state(field, material, inverse_metric, start, continuation.branch, reduction);
    if (continuation.branch && reduction)
    {
        state = solver_state(field, material, inverse_metric, start, &state.result.field, reduction);
    }
    double next_step = 1.0;
    int tail_evaluations = 0;
    int last_domain_rejections = 0;
    const auto restore_stalled = [&](const int domain_rejections) {
        if (!continuation.accept_stalled || !continuation.accept_stalled(state.result, domain_rejections))
        {
            return false;
        }
        // A rejected trial may have replaced rho and the onsite occupations.
        // Rebuild and recheck the last accepted orbitals in the full space.
        SolverState restored = solver_state(field, full_material, inverse_metric, state.result.occupied,
                                            &state.result.field, nullptr);
        if (!continuation.accept_stalled(restored.result, domain_rejections)) { return false; }
        restored.result.field = field.evaluate(restored.result.occupied, &restored.result.field);
        restored.result.iterations = state.result.iterations;
        restored.result.tail_iterations = state.result.tail_iterations;
        restored.result.tail_evaluations = tail_evaluations;
        restored.result.approximate = true;
        state = std::move(restored);
        return true;
    };
    for (int iteration = 0; iteration <= max_iterations; ++iteration)
    {
        const bool orbital_converged = state.result.residual < tolerance;
        const bool physical_converged = !convergence_check || convergence_check(state.result);
        if (orbital_converged && reduction)
        {
            SolverState released = solver_state(field, full_material, inverse_metric, state.result.occupied,
                                                 &state.result.field, nullptr);
            if (std::abs(released.result.energy - state.result.energy) > 1e-8)
            { throw std::domain_error("sHG magnetic reduced energy differs from independent full-grid energy"); }
            if (released.result.residual >= tolerance)
            { throw std::domain_error("sHG magnetic constrained solution fails the full-space residual gate"); }
            released.result.iterations = state.result.iterations;
            released.result.tail_iterations = state.result.tail_iterations;
            released.result.tail_evaluations = state.result.tail_evaluations;
            // The required independent full-grid evaluation also rebuilds rho
            // and +U at the accepted orbitals. Use that confirmation instead of
            // forcing an energy-noise-dominated orbital step just for a second
            // physical convergence observation. Full-BZ behavior is unchanged.
            const bool confirmed = physical_converged || (convergence_check && convergence_check(released.result));
            if (confirmed)
            {
                released.result.field = field.evaluate(released.result.occupied, &released.result.field);
                return released.result;
            }
        }
        if (orbital_converged && physical_converged)
        {
            state.result.field = field.evaluate(state.result.occupied, &state.result.field);
            return state.result;
        }
        if (iteration == max_iterations)
        {
            if (restore_stalled(last_domain_rejections)) { return state.result; }
            break;
        }
        KSpaceMatrices direction = state.tangent;
        if (!inverse_preconditioner.empty())
        {
            const Matrix zero(initial.front().nr, initial.front().nc);
            direction.assign(initial.size(), zero);
            for_each_point(field.execution(), direction.size(), reduction, [&](const int ik) {
                const Matrix& metric = field.metric()[ik];
                const Matrix& occupied = state.result.occupied[ik];
                direction[ik] = inverse_preconditioner[ik] * metric * state.tangent[ik];
                const Matrix projection = hermitian_part(adjoint(occupied) * metric * direction[ik]);
                direction[ik] -= occupied * projection;
            });
            field.execution().sum(direction);
            if (reduction) { direction = reduction->restore_coefficients(direction, field.execution()); }
        }
        std::vector<double> slopes(direction.size(), 0.0);
        for_each_point(field.execution(), direction.size(), reduction, [&](const int ik) {
            const Matrix weighted_direction = field.metric()[ik] * direction[ik];
            slopes[ik] = -2.0 * point_weight(reduction, ik) * real_inner(state.tangent[ik], weighted_direction) / direction.size();
        });
        double slope = 0.0;
        for (const double value : slopes) { slope += value; }
        slope = field.execution().sum(slope);
        const double energy_roundoff = 2e-15 * (1.0 + std::abs(state.result.energy));
        // Near stationarity, extensive energies lose gradient-scale information.
        // Residual descent resolves the tail while a bounded energy allowance
        // rejects a genuinely different branch or an unstable material trial.
        const double tail_energy_budget = 64.0 * energy_roundoff;
        const bool small_prediction = -next_step * slope <= tail_energy_budget;
        const double rescue_residual = std::min(1e-6, 10.0 * tolerance);
        const bool continuing_tail = state.result.tail_iterations > 0 && state.result.residual <= rescue_residual;
        bool residual_tail = small_prediction
            && ((tolerance < 1e-7 && state.result.residual <= 1e-7) || continuing_tail);
        bool accepted = false;
        int energy_rejections = 0;
        int residual_rejections = 0;
        int domain_rejections = 0;
        double last_energy_change = 0.0;
        double last_step = next_step;
        std::string last_domain_error;
        for (double step = next_step; step >= 1e-10;)
        {
            last_step = step;
            double reduced_step = 0.5 * step;
            KSpaceMatrices next = state.result.occupied;
            for (std::size_t ik = 0; ik < next.size(); ++ik)
            {
                next[ik] -= step * direction[ik];
            }
            try
            {
                const KSpaceMatrices normalized = retract(next, field.metric(), field.execution(), reduction);
                SolverState trial = solver_state(field, material, inverse_metric, normalized, &state.result.field, reduction);
                last_energy_change = trial.result.energy - state.result.energy;
                const double armijo_energy = state.result.energy + 1e-4 * step * slope;
                const bool within_roundoff = -step * slope <= 2.0 * energy_roundoff;
                const bool residual_reduced = trial.result.residual < state.result.residual;
                // At convergence a new self-consistent trial can remain within the
                // numerical floor without making the residual strictly smaller.
                const bool stable_at_floor = convergence_check && orbital_converged
                                             && trial.result.residual < tolerance;
                if (residual_tail) { ++tail_evaluations; }
                const bool tail_descent = stable_at_floor
                    || trial.result.residual <= (1.0 - 1e-4 * std::min(1.0, step)) * state.result.residual;
                const bool tail_accepted = tail_descent && last_energy_change <= tail_energy_budget;
                const bool armijo_accepted = trial.result.energy <= armijo_energy + energy_roundoff
                    && (orbital_converged ? stable_at_floor : (!within_roundoff || residual_reduced));
                if (residual_tail ? tail_accepted : armijo_accepted)
                {
                    trial.result.iterations = iteration + 1;
                    trial.result.tail_iterations = state.result.tail_iterations + static_cast<int>(residual_tail);
                    trial.result.tail_evaluations = tail_evaluations;
                    std::vector<double> norms(initial.size(), 0.0);
                    std::vector<double> curvatures(initial.size(), 0.0);
                    std::vector<double> change_norms(initial.size(), 0.0);
                    for_each_point(field.execution(), initial.size(), reduction, [&](const int ik) {
                        const Matrix displacement = trial.result.occupied[ik] - state.result.occupied[ik];
                        Matrix trial_direction = trial.tangent[ik];
                        if (!inverse_preconditioner.empty())
                        {
                            const Matrix& metric = field.metric()[ik];
                            const Matrix& occupied = trial.result.occupied[ik];
                            trial_direction = inverse_preconditioner[ik] * metric * trial.tangent[ik];
                            const Matrix projection = hermitian_part(adjoint(occupied) * metric * trial_direction);
                            trial_direction -= occupied * projection;
                        }
                        // Secants use the same preconditioned tangent field as
                        // the actual search direction, rather than raw Ha units.
                        const Matrix change = trial_direction - direction[ik];
                        const Matrix weighted_displacement = field.metric()[ik] * displacement;
                        norms[ik] = point_weight(reduction, ik) * real_inner(displacement, weighted_displacement);
                        curvatures[ik] = point_weight(reduction, ik) * real_inner(change, weighted_displacement);
                        if (residual_tail)
                        {
                            const Matrix weighted_change = field.metric()[ik] * change;
                            change_norms[ik] = point_weight(reduction, ik) * real_inner(change, weighted_change);
                        }
                    });
                    double displacement_norm = 0.0;
                    double secant_curvature = 0.0;
                    for (const double value : norms) { displacement_norm += value; }
                    for (const double value : curvatures) { secant_curvature += value; }
                    displacement_norm = field.execution().sum(displacement_norm);
                    secant_curvature = field.execution().sum(secant_curvature);
                    next_step = std::min(1.0, 2.0 * step);
                    if (residual_tail)
                    {
                        double change_norm = 0.0;
                        for (const double value : change_norms) { change_norm += value; }
                        change_norm = field.execution().sum(change_norm);
                        const double curvature_scale = std::sqrt(displacement_norm * change_norm);
                        // BB2 is conservative for residual descent. A relative
                        // secant test remains meaningful below the energy floor.
                        if (change_norm > 0.0 && secant_curvature > 1e-12 * curvature_scale)
                        {
                            next_step = std::max(1e-6, std::min(10.0, secant_curvature / change_norm));
                        }
                    }
                    else if (secant_curvature > 1e-20 && std::isfinite(secant_curvature))
                    {
                        next_step = std::max(1e-6, std::min(10.0, displacement_norm / secant_curvature));
                    }
                    // Once both residuals pass, confirm density stability at
                    // no more than the accepted step. A long BB extrapolation
                    // can otherwise undo a passing observation every few steps.
                    if (convergence_check && state.result.residual < tolerance && trial.result.residual < tolerance)
                    {
                        next_step = std::min(next_step, step);
                    }
                    last_domain_rejections = domain_rejections;
                    state = std::move(trial);
                    accepted = true;
                    break;
                }
                // Production tolerances retain their usual Armijo route unless
                // repeated small-energy rejections expose an extensive-energy
                // noise floor (e.g. SOC+U). Retry the original safe prediction.
                if (!residual_tail && !orbital_converged && energy_rejections >= 2 && domain_rejections == 0
                    && state.result.residual <= rescue_residual && small_prediction
                    && std::abs(last_energy_change) <= tail_energy_budget)
                {
                    residual_tail = true;
                    step = next_step;
                    continue;
                }
                if (!residual_tail && trial.result.energy > armijo_energy + energy_roundoff)
                {
                    ++energy_rejections;
                    const double curvature = last_energy_change - step * slope;
                    if (curvature > 0.0 && std::isfinite(curvature) && -step * slope > 100.0 * energy_roundoff)
                    {
                        // Safeguarded quadratic interpolation only proposes the
                        // next trial; acceptance still uses its full material energy.
                        const double interpolated = -0.5 * slope * step * step / curvature;
                        reduced_step = std::max(0.1 * step, std::min(0.5 * step, interpolated));
                    }
                }
                else { ++residual_rejections; }
            }
            catch (const std::domain_error& error)
            {
                ++domain_rejections;
                last_domain_error = error.what();
                // A trial crossing a singular link or branch cut is outside the local basin.
            }
            step = reduced_step;
        }
        if (!accepted)
        {
            if (restore_stalled(domain_rejections)) { return state.result; }
            std::ostringstream message;
            message << "sHG imaginary-time line search failed at iteration " << iteration
                    << " with residual " << state.result.residual << " Ha"
                    << "; energy_rejections=" << energy_rejections
                    << " residual_rejections=" << residual_rejections
                    << " domain_rejections=" << domain_rejections
                    << " last_step=" << last_step << " slope=" << slope
                    << " last_delta_energy=" << last_energy_change
                    << " last_domain_error=" << last_domain_error;
            throw std::runtime_error(message.str());
        }
    }
    std::ostringstream message;
    message << "sHG imaginary-time solver reached its iteration limit with residual "
            << state.result.residual << " Ha";
    throw std::runtime_error(message.str());
}

KSpaceMatrices make_imag_time_preconditioner(const KSpaceMatrices& metric,
                                            const KSpaceMatrices& initial_hamiltonian,
                                            const double chemical_potential_ha,
                                            const double minimum_gap_ha)
{
    const ImagTimeExecution execution;
    return make_imag_time_preconditioner(metric, initial_hamiltonian, chemical_potential_ha, minimum_gap_ha, execution);
}

KSpaceMatrices make_imag_time_preconditioner(const KSpaceMatrices& metric,
                                            const KSpaceMatrices& initial_hamiltonian,
                                            const double chemical_potential_ha,
                                            const double minimum_gap_ha,
                                            const ImagTimeExecution& execution)
{
    if (metric.size() != initial_hamiltonian.size() || !std::isfinite(chemical_potential_ha)
        || !std::isfinite(minimum_gap_ha) || !(minimum_gap_ha > 0.0))
    {
        throw std::invalid_argument("sHG preconditioner requires matching local H/S and a positive gap floor");
    }
    const Matrix zero(metric.front().nr, metric.front().nc);
    KSpaceMatrices result(metric.size(), zero);
    execution.for_each(metric.size(), [&](const int ik) {
        const Matrix inverse_half = metric_inverse_power(metric[ik], -0.5);
        Matrix vectors = inverse_half * initial_hamiltonian[ik] * inverse_half;
        const std::vector<double> energies = hermitian_eigensystem(vectors);
        Matrix diagonal(vectors.nr, vectors.nr);
        for (int band = 0; band < vectors.nr; ++band)
        {
            const double separation = std::abs(energies[band] - chemical_potential_ha);
            diagonal(band, band) = 1.0 / std::max(minimum_gap_ha, separation);
        }
        const Matrix transform = inverse_half * vectors;
        result[ik] = transform * diagonal * adjoint(transform);
    });
    execution.sum(result);
    return result;
}

KSpaceMatrices normalize_imag_time_occupied(const KSpaceMatrices& columns,
                                           const KSpaceMatrices& metric,
                                           const ImagTimeExecution& execution)
{
    return retract(columns, metric, execution, nullptr);
}

ImagTimeBands imag_time_bands(const KSpaceMatrices& metric,
                             const KSpaceMatrices& hamiltonian_ha,
                             const int occupied, const int bands, const bool precondition,
                             const ImagTimeExecution& execution)
{
    if (metric.empty() || metric.size() != hamiltonian_ha.size() || occupied < 1
        || bands <= occupied || bands > metric.front().nr)
    {
        throw std::invalid_argument("invalid spinor band layout for sHG imaginary time");
    }
    ImagTimeBands result;
    const Matrix empty(metric.front().nr, bands);
    result.vectors.resize(metric.size(), empty);
    KSpaceMatrices local_orbitals(metric.size());
    std::vector<std::vector<double>> local_eigenvalues(metric.size());
    std::vector<double> energies(metric.size() * bands, 0.0);
    execution.for_each(metric.size(), [&](const int ik) {
        const Matrix inverse_half = metric_inverse_power(metric[ik], -0.5);
        Matrix vectors = inverse_half * hamiltonian_ha[ik] * inverse_half;
        std::vector<double> eigenvalues = hermitian_eigensystem(vectors);
        Matrix orbitals = inverse_half * vectors;
        for (int band = 0; band < bands; ++band)
        {
            energies[ik * bands + band] = eigenvalues[band];
            for (int row = 0; row < empty.nr; ++row)
            {
                result.vectors[ik](row, band) = orbitals(row, band);
            }
        }
        if (precondition)
        {
            local_orbitals[ik] = std::move(orbitals);
            local_eigenvalues[ik] = std::move(eigenvalues);
        }
    });
    execution.sum(result.vectors);
    if (execution.sum_real)
    {
        execution.sum_real(energies.data(), energies.size());
    }
    result.valence_max_ha = -std::numeric_limits<double>::infinity();
    result.conduction_min_ha = std::numeric_limits<double>::infinity();
    for (std::size_t ik = 0; ik < metric.size(); ++ik)
    {
        const auto first = energies.begin() + ik * bands;
        result.energies_ha.emplace_back(first, first + bands);
        result.valence_max_ha = std::max(result.valence_max_ha, first[occupied - 1]);
        result.conduction_min_ha = std::min(result.conduction_min_ha, first[occupied]);
    }
    if (precondition)
    {
        const double gap = result.conduction_min_ha - result.valence_max_ha;
        const double chemical_potential = 0.5 * (result.conduction_min_ha + result.valence_max_ha);
        result.preconditioner_floor_ha = std::max(0.02, 0.5 * gap);
        const Matrix zero(empty.nr, empty.nr);
        result.inverse_preconditioner.resize(metric.size(), zero);
        execution.for_each(metric.size(), [&](const int ik) {
            const Matrix& orbitals = local_orbitals[ik];
            Matrix diagonal(orbitals.nr, orbitals.nr);
            for (int band = 0; band < orbitals.nr; ++band)
            {
                const double separation = std::abs(local_eigenvalues[ik][band] - chemical_potential);
                diagonal(band, band) = 1.0 / std::max(result.preconditioner_floor_ha, separation);
            }
            result.inverse_preconditioner[ik] = orbitals * diagonal * adjoint(orbitals);
        });
        execution.sum(result.inverse_preconditioner);
    }
    return result;
}

KSpaceMatrices complete_s_metric_columns(const KSpaceMatrices& occupied, const KSpaceMatrices& reference,
                                         const KSpaceMatrices& metric)
{
    if (occupied.empty() || occupied.size() != reference.size() || occupied.size() != metric.size())
    {
        throw std::invalid_argument("sHG wavefunction completion requires the full matching k grid");
    }
    KSpaceMatrices result;
    result.reserve(occupied.size());
    for (std::size_t ik = 0; ik < occupied.size(); ++ik)
    {
        const Matrix& c = occupied[ik];
        const Matrix& mother = reference[ik];
        if (c.nr != mother.nr || c.nc < 1 || mother.nc < c.nc || mother.nr < mother.nc
            || metric[ik].nr != c.nr || metric[ik].nc != c.nr)
        {
            throw std::invalid_argument("sHG wavefunction completion requires matching AO and band layouts");
        }
        const int empty_columns = mother.nc - c.nc;
        if (empty_columns == 0)
        {
            result.push_back(c);
            continue;
        }
        Matrix virtual_columns(c.nr, empty_columns);
        for (int row = 0; row < c.nr; ++row)
        {
            for (int band = 0; band < empty_columns; ++band)
            {
                virtual_columns(row, band) = mother(row, c.nc + band);
            }
        }
        const Matrix dual = adjoint(c) * metric[ik];
        virtual_columns -= c * (dual * virtual_columns);
        const Matrix gram = adjoint(virtual_columns) * metric[ik] * virtual_columns;
        const Matrix normalization = metric_inverse_power(gram, -0.5);
        virtual_columns = virtual_columns * normalization;
        Matrix complete(c.nr, mother.nc);
        for (int row = 0; row < c.nr; ++row)
        {
            for (int band = 0; band < c.nc; ++band)
            {
                complete(row, band) = c(row, band);
            }
            for (int band = 0; band < empty_columns; ++band)
            {
                complete(row, c.nc + band) = virtual_columns(row, band);
            }
        }
        result.push_back(std::move(complete));
    }
    return result;
}

ImagTimeDerivativeAudit audit_imag_time_direction(const HybridFiniteFieldOperator& field,
                                                 const MaterialObjective& material,
                                                 const KSpaceMatrices& initial, const double step)
{
    return audit_imag_time_direction(field, material, initial, step, nullptr);
}

ImagTimeDerivativeAudit audit_imag_time_direction(const HybridFiniteFieldOperator& field,
                                                 const MaterialObjective& material,
                                                 const KSpaceMatrices& initial, const double step,
                                                 const HybridFieldEvaluation* branch_reference)
{
    const KSpaceMatrices normalized = retract(initial, field.metric(), field.execution(), nullptr);
    KSpaceMatrices inverse_metric;
    for (const Matrix& s : field.metric())
    {
        inverse_metric.push_back(metric_inverse_power(s, -1.0));
    }
    const SolverState state = solver_state(field, material, inverse_metric, normalized, branch_reference, nullptr);
    const double scale = state.result.residual;
    if (!(step > 0.0))
    {
        throw std::invalid_argument("sHG gradient audit requires a positive step");
    }
    if (scale < 1e-15)
    {
        return ImagTimeDerivativeAudit{};
    }
    // Re-evaluate exactly the same normalized state before perturbing it. A
    // stateful material callback or nonsmooth XC graph must not be mistaken
    // for line-search roundoff. This extra evaluation is debug-audit only.
    const SolverState repeated = solver_state(field, material, inverse_metric, normalized,
                                               &state.result.field, nullptr);
    double local_field_derivative = 0.0;
    for (int ik = field.execution().rank; ik < static_cast<int>(normalized.size()); ik += field.execution().ranks)
    {
        local_field_derivative += real_inner(state.result.field.gradient[ik], state.tangent[ik]);
    }
    const double field_derivative = 2.0 * field.execution().sum(local_field_derivative) / (normalized.size() * scale);
    KSpaceMatrices forward = normalized;
    KSpaceMatrices backward = normalized;
    for (std::size_t ik = 0; ik < normalized.size(); ++ik)
    {
        const Matrix change = (step / scale) * state.tangent[ik];
        forward[ik] += change;
        backward[ik] -= change;
    }
    const KSpaceMatrices cplus = retract(forward, field.metric(), field.execution(), nullptr);
    const KSpaceMatrices cminus = retract(backward, field.metric(), field.execution(), nullptr);
    const double material_plus = material(cplus).energy;
    const double field_plus = field.evaluate(cplus, &state.result.field).energy;
    const double material_minus = material(cminus).energy;
    const double field_minus = field.evaluate(cminus, &state.result.field).energy;
    const double eplus = material_plus + field_plus;
    const double eminus = material_minus + field_minus;
    const double analytic = 2.0 * normalized.front().nc * scale;
    const double numerical = (eplus - eminus) / (2.0 * step);
    const double material_difference = (material_plus - material_minus) / (2.0 * step);
    const double field_difference = (field_plus - field_minus) / (2.0 * step);
    const double repeat_energy = repeated.result.energy - state.result.energy;
    const double repeat_field = repeated.result.field.energy - state.result.field.energy;
    return {analytic, numerical, analytic - field_derivative, material_difference,
            field_derivative, field_difference, repeat_energy, repeat_energy - repeat_field,
            repeat_field, repeated.result.residual};
}
} // namespace module_rt
