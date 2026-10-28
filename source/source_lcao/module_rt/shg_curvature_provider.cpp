#include "shg_curvature_provider.h"

#include "accepted_curvature_gate.h"
#include "accepted_curvature_stencil.h"
#include "accepted_curvature_time_folding.h"
#include "output_density_h_probe.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Container = hamilt::HContainer<Complex>;

void finite_vector(const ModuleBase::Vector3<double>& value)
{
    if (!std::isfinite(value.x) || !std::isfinite(value.y) || !std::isfinite(value.z))
    {
        throw std::invalid_argument("Nonfinite sHG curvature field or phase");
    }
}

template <typename T>
void validate_container(const hamilt::HContainer<T>& source)
{
    if (source.is_gamma_only() || source.get_current_R() != -1
        || source.size_atom_pairs() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("sHG curvature requires unfixed real-space containers");
    }
    const auto* layout = source.get_paraV();
    std::size_t atom_count = 0;
    if (layout != nullptr)
    {
        if (layout->nrow < 0 || layout->ncol < 0 || layout->atom_begin_row.empty()
            || layout->atom_begin_row.size() != layout->atom_begin_col.size()
            || layout->atom_begin_row.back() != layout->nrow
            || layout->atom_begin_col.back() != layout->ncol
            || layout->nloc != static_cast<long long>(layout->nrow) * layout->ncol)
        {
            throw std::invalid_argument("Invalid sHG curvature atomic layout metadata");
        }
        atom_count = layout->atom_begin_row.size() - 1;
    }
    for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
    {
        const auto& pair = source.get_atom_pair(ip);
        const int rows = pair.get_row_size();
        const int columns = pair.get_col_size();
        if (pair.get_atom_i() < 0 || pair.get_atom_j() < 0 || rows < 0 || columns < 0
            || pair.get_begin_row() < 0 || pair.get_begin_col() < 0
            || pair.get_paraV() != source.get_paraV()
            || (rows > 0 && columns > std::numeric_limits<int>::max() / rows)
            || pair.get_R_size() == 0
            || pair.get_R_size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        {
            throw std::invalid_argument("Invalid sHG curvature local block");
        }
        if (layout != nullptr)
        {
            if (static_cast<std::size_t>(pair.get_atom_i()) >= atom_count
                || static_cast<std::size_t>(pair.get_atom_j()) >= atom_count)
            {
                throw std::invalid_argument("sHG curvature atom outside layout trace");
            }
            const int atom_i = pair.get_atom_i();
            const int atom_j = pair.get_atom_j();
            if (pair.get_begin_row() != layout->atom_begin_row[atom_i]
                || pair.get_begin_col() != layout->atom_begin_col[atom_j]
                || rows != layout->get_nrow_atom(atom_i) || columns != layout->get_ncol_atom(atom_j)
                || pair.get_begin_row() > layout->nrow || pair.get_begin_col() > layout->ncol
                || rows > layout->nrow - pair.get_begin_row()
                || columns > layout->ncol - pair.get_begin_col())
            {
                throw std::invalid_argument("sHG curvature block differs from borrowed layout");
            }
        }
        const std::size_t count = static_cast<std::size_t>(rows) * columns;
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto& block = pair.get_HR_values(ir);
            const T* values = block.get_pointer();
            if (block.get_row_size() != rows || block.get_col_size() != columns
                || (count != 0 && values == nullptr))
            {
                throw std::invalid_argument("Unallocated sHG curvature block");
            }
            for (std::size_t j = 0; j < count; ++j)
            {
                if (!std::isfinite(std::real(values[j])) || !std::isfinite(std::imag(values[j])))
                {
                    throw std::invalid_argument("Nonfinite sHG curvature matrix");
                }
            }
        }
    }
}

template <typename T>
const hamilt::AtomPair<T>* find_pair(const hamilt::HContainer<T>& source, const int atom_i, const int atom_j)
{
    // HContainer::find_pair may terminate on an atom beyond its inventory.
    for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
    {
        const auto& pair = source.get_atom_pair(ip);
        if (pair.get_atom_i() == atom_i && pair.get_atom_j() == atom_j) { return &pair; }
    }
    return nullptr;
}

template <typename T>
void same_structure(const Container& expected, const hamilt::HContainer<T>& actual)
{
    validate_container(actual);
    if (expected.get_paraV() != actual.get_paraV()
        || expected.size_atom_pairs() != actual.size_atom_pairs())
    {
        throw std::invalid_argument("sHG curvature layout owner or topology changed");
    }
    for (int ip = 0; ip < expected.size_atom_pairs(); ++ip)
    {
        const auto& old = expected.get_atom_pair(ip);
        const auto* fresh = find_pair(actual, old.get_atom_i(), old.get_atom_j());
        if (fresh == nullptr || fresh->get_row_size() != old.get_row_size()
            || fresh->get_col_size() != old.get_col_size()
            || fresh->get_begin_row() != old.get_begin_row()
            || fresh->get_begin_col() != old.get_begin_col()
            || fresh->get_R_size() != old.get_R_size())
        {
            throw std::invalid_argument("sHG curvature atom-pair shape changed");
        }
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            if (fresh->find_R(old.get_R_index(ir)) < 0)
            {
                throw std::invalid_argument("sHG curvature translations changed");
            }
        }
    }
}

template <typename T>
void assign_values(Container& destination, const hamilt::HContainer<T>& source)
{
    same_structure(destination, source);
    for (int ip = 0; ip < destination.size_atom_pairs(); ++ip)
    {
        auto& target = destination.get_atom_pair(ip);
        const auto* old = find_pair(source, target.get_atom_i(), target.get_atom_j());
        const std::size_t count = static_cast<std::size_t>(target.get_row_size()) * target.get_col_size();
        for (int ir = 0; ir < target.get_R_size(); ++ir)
        {
            const int matching = old->find_R(target.get_R_index(ir));
            const T* values = old->get_HR_values(matching).get_pointer();
            Complex* output = target.get_HR_values(ir).get_pointer();
            for (std::size_t j = 0; j < count; ++j) { output[j] = Complex(values[j]); }
        }
    }
}

std::unique_ptr<Container> copy_container(const Container& source)
{
    validate_container(source);
    std::unique_ptr<Container> result(new Container(source));
    assign_values(*result, source);
    return result;
}

std::unique_ptr<Container> copy_container(const hamilt::HContainer<double>& source)
{
    validate_container(source);
    std::unique_ptr<Container> result;
    if (source.get_paraV() != nullptr)
    {
        // Build only topology first. Reading source wrappers linearly before
        // checking their order/layout would be unsafe for independently owned
        // blocks and reordered atom/R inventories.
        const auto ijr = source.get_ijr_info();
        result.reset(new Container(source.get_paraV(), nullptr, &ijr));
    }
    else
    {
        int max_atom = -1;
        for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
        {
            const auto& pair = source.get_atom_pair(ip);
            max_atom = std::max(max_atom, std::max(pair.get_atom_i(), pair.get_atom_j()));
        }
        if (max_atom == std::numeric_limits<int>::max())
        {
            throw std::invalid_argument("sHG curvature atom inventory overflow");
        }
        const int atoms = max_atom + 1;
        const std::size_t trace_size = static_cast<std::size_t>(atoms) + 1;
        std::vector<int> row_begin(trace_size, 0);
        std::vector<int> col_begin(trace_size, 0);
        std::vector<bool> row_seen(trace_size, false);
        std::vector<bool> col_seen(trace_size, false);
        const auto set_trace = [](std::vector<int>& trace, std::vector<bool>& seen,
                                  const int index, const int value) {
            if (seen[index] && trace[index] != value)
            {
                throw std::invalid_argument("Inconsistent serial sHG curvature atom offsets");
            }
            trace[index] = value;
            seen[index] = true;
        };
        for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
        {
            const auto& pair = source.get_atom_pair(ip);
            if (pair.get_row_size() > std::numeric_limits<int>::max() - pair.get_begin_row()
                || pair.get_col_size() > std::numeric_limits<int>::max() - pair.get_begin_col())
            {
                throw std::invalid_argument("sHG curvature serial block offset overflow");
            }
            const int row_end = pair.get_begin_row() + pair.get_row_size();
            const int col_end = pair.get_begin_col() + pair.get_col_size();
            set_trace(row_begin, row_seen, pair.get_atom_i(), pair.get_begin_row());
            set_trace(row_begin, row_seen, pair.get_atom_i() + 1, row_end);
            set_trace(col_begin, col_seen, pair.get_atom_j(), pair.get_begin_col());
            set_trace(col_begin, col_seen, pair.get_atom_j() + 1, col_end);
        }
        result.reset(new Container(atoms));
        for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
        {
            const auto& source_pair = source.get_atom_pair(ip);
            const auto r = source_pair.get_R_index(0);
            hamilt::AtomPair<Complex> pair(source_pair.get_atom_i(), source_pair.get_atom_j(),
                r.x, r.y, r.z, row_begin.data(), col_begin.data(), atoms);
            for (int ir = 1; ir < source_pair.get_R_size(); ++ir)
            {
                const auto next = source_pair.get_R_index(ir);
                pair.get_HR_values(next.x, next.y, next.z);
            }
            result->insert_pair(pair);
        }
        result->allocate(nullptr, true);
    }
    // Explicit key matching, not insertion-order or wrapper-order arithmetic.
    assign_values(*result, source);
    return result;
}

template <typename T>
void fixed_overlap(const Container& expected, const hamilt::HContainer<T>& actual)
{
    same_structure(expected, actual);
    for (int ip = 0; ip < expected.size_atom_pairs(); ++ip)
    {
        const auto& old = expected.get_atom_pair(ip);
        const auto* fresh = find_pair(actual, old.get_atom_i(), old.get_atom_j());
        const std::size_t count = static_cast<std::size_t>(old.get_row_size()) * old.get_col_size();
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            const int matching = fresh->find_R(old.get_R_index(ir));
            const Complex* old_values = old.get_HR_values(ir).get_pointer();
            const T* values = fresh->get_HR_values(matching).get_pointer();
            for (std::size_t j = 0; j < count; ++j)
            {
                if (old_values[j] != Complex(values[j]))
                {
                    throw std::invalid_argument("sHG curvature fixed overlap changed");
                }
            }
        }
    }
}

template <typename T>
void add_scaled(Container& destination, const hamilt::HContainer<T>& source, const double coefficient)
{
    same_structure(destination, source);
    if (!std::isfinite(coefficient)) { throw std::invalid_argument("Nonfinite sHG curvature weight"); }
    for (int ip = 0; ip < destination.size_atom_pairs(); ++ip)
    {
        auto& target = destination.get_atom_pair(ip);
        const auto* old = find_pair(source, target.get_atom_i(), target.get_atom_j());
        const std::size_t count = static_cast<std::size_t>(target.get_row_size()) * target.get_col_size();
        for (int ir = 0; ir < target.get_R_size(); ++ir)
        {
            const int matching = old->find_R(target.get_R_index(ir));
            const T* values = old->get_HR_values(matching).get_pointer();
            Complex* output = target.get_HR_values(ir).get_pointer();
            for (std::size_t j = 0; j < count; ++j)
            {
                output[j] += coefficient * Complex(values[j]);
                if (!std::isfinite(output[j].real()) || !std::isfinite(output[j].imag()))
                {
                    throw std::overflow_error("sHG curvature matrix arithmetic overflow");
                }
            }
        }
    }
}

std::unique_ptr<Container> zero_like(const Container& source)
{
    std::unique_ptr<Container> result(new Container(source));
    result->set_zero();
    return result;
}

template <typename T>
std::unique_ptr<Container> reduced_hamiltonian(
    const hamilt::HContainer<T>& hamiltonian_ry,
    const std::array<std::unique_ptr<Container>, 3>& connection,
    const ModuleBase::Vector3<double>& endpoint_field,
    const hamilt::HContainer<double>* delta)
{
    finite_vector(endpoint_field);
    same_structure(*connection[0], hamiltonian_ry);
    auto result = zero_like(*connection[0]);
    add_scaled(*result, hamiltonian_ry, 0.5);
    if (delta != nullptr) { add_scaled(*result, *delta, 0.5); }
    for (int direction = 0; direction < 3; ++direction)
    {
        const double weight = -endpoint_field[direction];
        add_scaled(*result, *connection[direction], weight);
    }
    return result;
}

double validate_residual(const OutputDensityHResidual& residual, const CurvatureHistoryStamp& stamp, const int iteration)
{
    if (!residual.available || residual.delta_hr_ry == nullptr || iteration < 0
        || residual.step != stamp.electronic_step || residual.iteration != iteration
        || !std::isfinite(residual.delta_hr_fro_ry) || residual.delta_hr_fro_ry < 0.0
        || !std::isfinite(residual.trial_hr_fro_ry) || residual.trial_hr_fro_ry < 0.0
        || !std::isfinite(residual.normalized_residual) || residual.normalized_residual < 0.0)
    {
        throw std::invalid_argument("Unavailable, stale or invalid sHG output-H residual");
    }
    const double expected = residual.delta_hr_fro_ry / std::max(1.0, residual.trial_hr_fro_ry);
    const double scale = std::max(std::abs(expected), std::abs(residual.normalized_residual));
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    if (!std::isfinite(expected) || std::abs(residual.normalized_residual - expected) > tolerance)
    {
        throw std::invalid_argument("Inconsistent sHG output-H residual diagnostics");
    }
    return expected;
}

void validate_closure(const OutputDensityHResidual& residual, const CurvatureHistoryStamp& stamp,
                      const int iteration, const double closure, const double limit)
{
    const double measured_ratio = validate_residual(residual, stamp, iteration);
    const double scale = std::max(std::abs(closure), std::abs(residual.normalized_residual));
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    if (!std::isfinite(closure) || closure < 0.0 || !std::isfinite(limit) || limit <= 0.0
        || measured_ratio > limit || residual.normalized_residual > limit
        || std::abs(closure - residual.normalized_residual) > tolerance)
    {
        throw std::invalid_argument("sHG accepted closure is not its measured output-H residual");
    }
}
}

template <typename T>
ShgCurvatureHistory::ShgCurvatureHistory(
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const hamilt::HContainer<T>& overlap)
{
    overlap_ = copy_container(overlap);
    for (int direction = 0; direction < 3; ++direction)
    {
        if (connection[direction] == nullptr || connection[direction]->get_paraV() != overlap.get_paraV())
        {
            throw std::invalid_argument("Missing sHG field connection or incompatible layout owner");
        }
        connection_[direction] = copy_container(*connection[direction]);
        if (direction > 0) { same_structure(*connection_[0], *connection_[direction]); }
    }
}

ShgCurvatureHistory::~ShgCurvatureHistory() = default;
ShgCurvatureHistory::ShgCurvatureHistory(ShgCurvatureHistory&&) noexcept = default;
ShgCurvatureHistory& ShgCurvatureHistory::operator=(ShgCurvatureHistory&&) noexcept = default;

void ShgCurvatureHistory::reset() { reduced_history_.reset(); }
std::size_t ShgCurvatureHistory::size() const { return reduced_history_.size(); }
CurvatureHistoryStamp ShgCurvatureHistory::stamp(const std::size_t age) const { return reduced_history_.stamp(age); }
CurvatureEvidenceKind ShgCurvatureHistory::evidence_kind(const std::size_t age) const
{
    return reduced_history_.evidence_kind(age);
}
CurvatureAcceptance ShgCurvatureHistory::acceptance(const std::size_t age) const { return reduced_history_.acceptance(age); }
MeasuredCurvatureAcceptance ShgCurvatureHistory::measured_acceptance(const std::size_t age) const
{
    return reduced_history_.measured_acceptance(age);
}
std::unique_ptr<Container> ShgCurvatureHistory::copy_reduced_hamiltonian(const std::size_t age) const
{
    return reduced_history_.copy_hamiltonian(age, 0);
}

template <typename T>
bool ShgCurvatureHistory::measured_output_closure_ready(
    const hamilt::HContainer<T>& trial_hamiltonian_ry,
    const hamilt::HContainer<T>& current_overlap,
    const OutputDensityHResidual& residual,
    const CurvatureHistoryStamp& stamp,
    const int scf_iteration,
    const double closure_limit) const
{
    if (!overlap_ || !connection_[0]) { throw std::logic_error("Moved-from sHG curvature provider"); }
    if (stamp.electronic_step < 0 || stamp.source_version == 0 || stamp.frame_epoch == 0
        || stamp.identity.empty() || !std::isfinite(stamp.time) || !std::isfinite(stamp.timestep)
        || stamp.timestep <= 0.0 || scf_iteration <= 0
        || !std::isfinite(closure_limit) || closure_limit <= 0.0)
    {
        throw std::invalid_argument("Invalid sHG measured output closure stamp or limit");
    }
    fixed_overlap(*overlap_, current_overlap);
    const double measured_ratio = validate_residual(residual, stamp, scf_iteration);
    same_structure(*connection_[0], trial_hamiltonian_ry);
    same_structure(*connection_[0], *residual.delta_hr_ry);
    return measured_ratio <= closure_limit && residual.normalized_residual <= closure_limit;
}

template <typename T>
void ShgCurvatureHistory::append_output(
    const hamilt::HContainer<T>& trial_hamiltonian_ry,
    const hamilt::HContainer<T>& current_overlap,
    const OutputDensityHResidual& residual,
    const ModuleBase::Vector3<double>& endpoint_field_ha,
    const CurvatureHistoryStamp& stamp,
    const int scf_iteration,
    const CurvatureAcceptance& acceptance)
{
    if (!overlap_ || !connection_[0]) { throw std::logic_error("Moved-from sHG curvature provider"); }
    fixed_overlap(*overlap_, current_overlap);
    validate_closure(residual, stamp, scf_iteration, acceptance.h_closure_residual, acceptance.h_closure_limit);
    const auto* delta = residual.delta_hr_ry.get();
    auto reduced = reduced_hamiltonian(trial_hamiltonian_ry, connection_, endpoint_field_ha, delta);
    const std::vector<const Container*> hamiltonians{reduced.get()};
    reduced_history_.append(hamiltonians, *overlap_, stamp, acceptance);
}

template <typename T>
void ShgCurvatureHistory::append_output_exploratory(
    const hamilt::HContainer<T>& trial_hamiltonian_ry,
    const hamilt::HContainer<T>& current_overlap,
    const OutputDensityHResidual& residual,
    const ModuleBase::Vector3<double>& endpoint_field_ha,
    const CurvatureHistoryStamp& stamp,
    const int scf_iteration,
    const MeasuredCurvatureAcceptance& acceptance)
{
    if (!overlap_ || !connection_[0]) { throw std::logic_error("Moved-from sHG curvature provider"); }
    fixed_overlap(*overlap_, current_overlap);
    validate_closure(residual, stamp, scf_iteration, acceptance.h_closure_residual, acceptance.h_closure_limit);
    if (acceptance.scf_iteration != scf_iteration)
    {
        throw std::invalid_argument("sHG measured acceptance refers to another SCF iteration");
    }
    const auto* delta = residual.delta_hr_ry.get();
    auto reduced = reduced_hamiltonian(trial_hamiltonian_ry, connection_, endpoint_field_ha, delta);
    const std::vector<const Container*> hamiltonians{reduced.get()};
    reduced_history_.append_measured(hamiltonians, *overlap_, stamp, acceptance);
}

template <typename T>
AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_trial(
    const hamilt::HContainer<T>& current_hamiltonian_ry,
    const hamilt::HContainer<T>& current_overlap,
    const ModuleBase::Vector3<double>& endpoint_field_ha,
    const CurvatureHistoryStamp& stamp,
    const CurvatureTrialEvidence& evidence,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ShgCurvatureMidpoint& midpoint,
    const int local_rows, const int local_columns, const int hk_type) const
{
    if (!overlap_ || !connection_[0]) { throw std::logic_error("Moved-from sHG curvature provider"); }
    fixed_overlap(*overlap_, current_overlap);
    const hamilt::HContainer<double>* no_delta = nullptr;
    auto trial = reduced_hamiltonian(current_hamiltonian_ry, connection_, endpoint_field_ha, no_delta);
    const std::size_t spin = 0;
    auto reduced = combine_accepted_curvature_hamiltonian(reduced_history_, *trial, stamp, evidence, spin);
    return fold_combined(reduced, stamp, k_direct, lattice, lattice_scale, midpoint,
                         local_rows, local_columns, hk_type);
}

template <typename T>
AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_exploratory(
    const hamilt::HContainer<T>& current_hamiltonian_ry,
    const hamilt::HContainer<T>& current_overlap,
    const ModuleBase::Vector3<double>& endpoint_field_ha,
    const CurvatureHistoryStamp& stamp,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ShgCurvatureMidpoint& midpoint,
    const int local_rows, const int local_columns, const int hk_type) const
{
    if (!overlap_ || !connection_[0]) { throw std::logic_error("Moved-from sHG curvature provider"); }
    fixed_overlap(*overlap_, current_overlap);
    const hamilt::HContainer<double>* no_delta = nullptr;
    auto trial = reduced_hamiltonian(current_hamiltonian_ry, connection_, endpoint_field_ha, no_delta);
    const std::size_t spin = 0;
    auto reduced = combine_measured_curvature_hamiltonian(reduced_history_, *trial, stamp, spin);
    return fold_combined(reduced, stamp, k_direct, lattice, lattice_scale, midpoint,
                         local_rows, local_columns, hk_type);
}

AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_combined(
    AcceptedCurvatureHamiltonianCombination& reduced,
    const CurvatureHistoryStamp& stamp,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ShgCurvatureMidpoint& midpoint,
    const int local_rows, const int local_columns, const int hk_type) const
{
    finite_vector(midpoint.vector_potential);
    finite_vector(midpoint.electric_field);
    finite_vector(midpoint.field_derivative);
    finite_vector(midpoint.field_second_derivative);
    if (!std::isfinite(midpoint.time_ha))
    {
        throw std::invalid_argument("Nonfinite sHG curvature midpoint time");
    }
    // Stencil construction above has validated chronology and clock resolution.
    const auto latest = reduced_history_.stamp(0);
    const double increment = stamp.time - latest.time;
    const double expected_time = latest.time + 0.5 * increment;
    const double scale = std::max(std::max(std::abs(stamp.time), std::abs(latest.time)), stamp.timestep);
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    if (!std::isfinite(expected_time) || tolerance > 1e-8 * stamp.timestep
        || std::abs(midpoint.time_ha - expected_time) > tolerance)
    {
        throw std::invalid_argument("sHG field/phase sample is not at the physical midpoint");
    }
    const std::array<Container*, 3> h_owners{{reduced.midpoint.get(), reduced.first_derivative.get(), reduced.second_derivative.get()}};
    const std::array<const ModuleBase::Vector3<double>*, 3> fields{{
        &midpoint.electric_field, &midpoint.field_derivative, &midpoint.field_second_derivative}};
    for (int order = 0; order < 3; ++order)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            const double weight = (*fields[order])[direction];
            add_scaled(*h_owners[order], *connection_[direction], weight);
        }
    }
    auto zero = zero_like(*overlap_);
    const std::array<const Container*, 3> h_blocks{{h_owners[0], h_owners[1], h_owners[2]}};
    const std::array<const Container*, 3> s_blocks{{overlap_.get(), zero.get(), zero.get()}};
    const std::array<const Container*, 4> s_third{{overlap_.get(), zero.get(), zero.get(), zero.get()}};
    AcceptedCurvatureFoldedJets result;
    result.hamiltonian = time_dependent_folding_jet(
        h_blocks, k_direct, lattice, lattice_scale, midpoint.vector_potential,
        midpoint.electric_field, midpoint.field_derivative, local_rows, local_columns, hk_type);
    result.overlap = time_dependent_folding_jet(
        s_blocks, k_direct, lattice, lattice_scale, midpoint.vector_potential,
        midpoint.electric_field, midpoint.field_derivative, local_rows, local_columns, hk_type);
    result.overlap_third = time_dependent_folding_third(
        s_third, k_direct, lattice, lattice_scale, midpoint.vector_potential,
        midpoint.electric_field, midpoint.field_derivative, midpoint.field_second_derivative,
        local_rows, local_columns, hk_type);
    // No E''' input: H''' is deliberately unavailable, not silently zero.
    return result;
}

template ShgCurvatureHistory::ShgCurvatureHistory(
    const std::array<const hamilt::HContainer<double>*, 3>&, const hamilt::HContainer<double>&);
template ShgCurvatureHistory::ShgCurvatureHistory(
    const std::array<const hamilt::HContainer<Complex>*, 3>&, const hamilt::HContainer<Complex>&);
template bool ShgCurvatureHistory::measured_output_closure_ready(const hamilt::HContainer<double>&,
    const hamilt::HContainer<double>&, const OutputDensityHResidual&, const CurvatureHistoryStamp&, int, double) const;
template bool ShgCurvatureHistory::measured_output_closure_ready(const hamilt::HContainer<Complex>&,
    const hamilt::HContainer<Complex>&, const OutputDensityHResidual&, const CurvatureHistoryStamp&, int, double) const;
template void ShgCurvatureHistory::append_output(const hamilt::HContainer<double>&,
    const hamilt::HContainer<double>&, const OutputDensityHResidual&, const ModuleBase::Vector3<double>&,
    const CurvatureHistoryStamp&, int, const CurvatureAcceptance&);
template void ShgCurvatureHistory::append_output(const hamilt::HContainer<Complex>&,
    const hamilt::HContainer<Complex>&, const OutputDensityHResidual&, const ModuleBase::Vector3<double>&,
    const CurvatureHistoryStamp&, int, const CurvatureAcceptance&);
template void ShgCurvatureHistory::append_output_exploratory(const hamilt::HContainer<double>&,
    const hamilt::HContainer<double>&, const OutputDensityHResidual&, const ModuleBase::Vector3<double>&,
    const CurvatureHistoryStamp&, int, const MeasuredCurvatureAcceptance&);
template void ShgCurvatureHistory::append_output_exploratory(const hamilt::HContainer<Complex>&,
    const hamilt::HContainer<Complex>&, const OutputDensityHResidual&, const ModuleBase::Vector3<double>&,
    const CurvatureHistoryStamp&, int, const MeasuredCurvatureAcceptance&);
template AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_trial(const hamilt::HContainer<double>&,
    const hamilt::HContainer<double>&, const ModuleBase::Vector3<double>&, const CurvatureHistoryStamp&,
    const CurvatureTrialEvidence&, const ModuleBase::Vector3<double>&, const ModuleBase::Matrix3&, double,
    const ShgCurvatureMidpoint&, int, int, int) const;
template AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_trial(const hamilt::HContainer<Complex>&,
    const hamilt::HContainer<Complex>&, const ModuleBase::Vector3<double>&, const CurvatureHistoryStamp&,
    const CurvatureTrialEvidence&, const ModuleBase::Vector3<double>&, const ModuleBase::Matrix3&, double,
    const ShgCurvatureMidpoint&, int, int, int) const;
template AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_exploratory(const hamilt::HContainer<double>&,
    const hamilt::HContainer<double>&, const ModuleBase::Vector3<double>&, const CurvatureHistoryStamp&,
    const ModuleBase::Vector3<double>&, const ModuleBase::Matrix3&, double,
    const ShgCurvatureMidpoint&, int, int, int) const;
template AcceptedCurvatureFoldedJets ShgCurvatureHistory::fold_exploratory(const hamilt::HContainer<Complex>&,
    const hamilt::HContainer<Complex>&, const ModuleBase::Vector3<double>&, const CurvatureHistoryStamp&,
    const ModuleBase::Vector3<double>&, const ModuleBase::Matrix3&, double,
    const ShgCurvatureMidpoint&, int, int, int) const;
}
