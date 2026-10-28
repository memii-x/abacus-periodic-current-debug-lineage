#include "accepted_curvature_history.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Container = hamilt::HContainer<std::complex<double>>;

void validate_values(const Container& matrix)
{
    if (matrix.get_current_R() >= 0)
    {
        throw std::invalid_argument("Restricted-R curvature history source");
    }
    for (int ip = 0; ip < matrix.size_atom_pairs(); ++ip)
    {
        const auto& pair = matrix.get_atom_pair(ip);
        if (pair.get_row_size() < 0 || pair.get_col_size() < 0 || pair.get_paraV() != matrix.get_paraV())
        {
            throw std::invalid_argument("Invalid curvature history local block");
        }
        const std::size_t count = static_cast<std::size_t>(pair.get_row_size())*pair.get_col_size();
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto* values = pair.get_pointer(ir);
            if (count > 0 && values == nullptr)
            {
                throw std::invalid_argument("Unallocated curvature history block");
            }
            for (std::size_t j = 0; j < count; ++j)
            {
                if (!std::isfinite(values[j].real()) || !std::isfinite(values[j].imag()))
                {
                    throw std::invalid_argument("Nonfinite curvature history block");
                }
            }
        }
    }
}

void same_topology(const Container& previous,const Container& current)
{
    if (previous.get_paraV() != current.get_paraV()
        || previous.size_atom_pairs() != current.size_atom_pairs()
        || previous.is_gamma_only() != current.is_gamma_only())
    {
        throw std::invalid_argument("Curvature history layout or topology changed");
    }
    for (int ip = 0; ip < previous.size_atom_pairs(); ++ip)
    {
        const auto& old = previous.get_atom_pair(ip);
        // HContainer::find_pair exits on an atom index outside its inventory.
        // A changed inventory is a recoverable rejected-history candidate.
        const hamilt::AtomPair<std::complex<double>>* fresh = nullptr;
        for (int jp = 0; jp < current.size_atom_pairs(); ++jp)
        {
            const auto& candidate = current.get_atom_pair(jp);
            if (candidate.get_atom_i() == old.get_atom_i() && candidate.get_atom_j() == old.get_atom_j())
            {
                fresh = &candidate;
                break;
            }
        }
        if (fresh == nullptr || fresh->get_R_size() != old.get_R_size()
            || fresh->get_row_size() != old.get_row_size() || fresh->get_col_size() != old.get_col_size()
            || fresh->get_begin_row() != old.get_begin_row() || fresh->get_begin_col() != old.get_begin_col())
        {
            throw std::invalid_argument("Curvature history atom-pair layout changed");
        }
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            const auto r = old.get_R_index(ir);
            if (fresh->find_R(r) < 0)
            {
                throw std::invalid_argument("Curvature history translations changed");
            }
        }
    }
}

std::unique_ptr<Container> copy_values(const Container& source)
{
    std::unique_ptr<Container> copy(new Container(source));
    copy->add(source);
    return copy;
}
}

void AcceptedCurvatureHistory::append(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
    const hamilt::HContainer<std::complex<double>>& overlap,
    const CurvatureHistoryStamp& stamp, const CurvatureAcceptance& acceptance)
{
    if (!acceptance.physical_scf_converged
        || !std::isfinite(acceptance.h_closure_residual) || acceptance.h_closure_residual < 0.0
        || !std::isfinite(acceptance.h_closure_limit) || acceptance.h_closure_limit <= 0.0
        || acceptance.h_closure_residual > acceptance.h_closure_limit
        || !std::isfinite(acceptance.h_error_bound) || acceptance.h_error_bound < 0.0
        || !std::isfinite(acceptance.h_error_budget) || acceptance.h_error_budget <= 0.0
        || acceptance.h_error_bound > acceptance.h_error_budget)
    {
        throw std::invalid_argument("Unaccepted or invalid curvature history snapshot");
    }
    Snapshot next;
    next.stamp = stamp;
    next.acceptance = acceptance;
    append_snapshot(hamiltonians, overlap, std::move(next));
}

void AcceptedCurvatureHistory::append_measured(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
    const hamilt::HContainer<std::complex<double>>& overlap,
    const CurvatureHistoryStamp& stamp, const MeasuredCurvatureAcceptance& acceptance)
{
    if (!acceptance.physical_scf_converged || !acceptance.independent_output_h_measured
        || acceptance.electronic_step != stamp.electronic_step || acceptance.scf_iteration <= 0
        || acceptance.source_version != stamp.source_version
        || !std::isfinite(acceptance.h_closure_residual) || acceptance.h_closure_residual < 0.0
        || !std::isfinite(acceptance.h_closure_limit) || acceptance.h_closure_limit <= 0.0
        || acceptance.h_closure_residual > acceptance.h_closure_limit)
    {
        throw std::invalid_argument("Unaccepted or unassociated measured curvature snapshot");
    }
    Snapshot next;
    next.stamp = stamp;
    next.evidence_kind = CurvatureEvidenceKind::measured_exploratory;
    next.measured_acceptance = acceptance;
    append_snapshot(hamiltonians, overlap, std::move(next));
}

void AcceptedCurvatureHistory::append_snapshot(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
    const hamilt::HContainer<std::complex<double>>& overlap, Snapshot next)
{
    const auto& stamp = next.stamp;
    if (stamp.electronic_step < 0 || stamp.source_version == 0 || stamp.frame_epoch == 0
        || stamp.identity.empty() || !std::isfinite(stamp.time) || !std::isfinite(stamp.timestep)
        || stamp.timestep <= 0.0 || hamiltonians.empty())
    {
        throw std::invalid_argument("Invalid curvature history snapshot stamp or spin coverage");
    }
    if (!accepted_.empty())
    {
        const auto& previous = accepted_.back();
        if (previous.evidence_kind != next.evidence_kind)
        {
            throw std::invalid_argument("Curvature history evidence kinds cannot be mixed");
        }
        const auto& old = previous.stamp;
        const double increment = stamp.time-old.time;
        const double magnitude = std::max(std::abs(stamp.time),std::abs(old.time));
        const double scale = std::max(magnitude,stamp.timestep);
        const double tolerance = 64.0*std::numeric_limits<double>::epsilon()*scale;
        if (old.electronic_step == std::numeric_limits<int>::max()
            || stamp.electronic_step != old.electronic_step+1 || stamp.source_version <= old.source_version
            || stamp.frame_epoch != old.frame_epoch || stamp.identity != old.identity
            || stamp.timestep != old.timestep || !std::isfinite(increment) || increment <= 0.0
            || tolerance > 1e-8*stamp.timestep
            || std::abs(increment-stamp.timestep) > tolerance
            || previous.hamiltonians.size() != hamiltonians.size())
        {
            throw std::invalid_argument("Nonconsecutive or incompatible curvature history stamp");
        }
        same_topology(*previous.overlap,overlap);
        for (std::size_t spin = 0; spin < hamiltonians.size(); ++spin)
        {
            if (hamiltonians[spin] == nullptr)
            {
                throw std::invalid_argument("Missing curvature history spin");
            }
            same_topology(*previous.hamiltonians[spin],*hamiltonians[spin]);
        }
    }
    validate_values(overlap);
    for (const auto* matrix : hamiltonians)
    {
        if (matrix == nullptr || matrix->get_paraV() != overlap.get_paraV())
        {
            throw std::invalid_argument("Missing spin or incompatible curvature history owner");
        }
        validate_values(*matrix);
        auto copy = copy_values(*matrix);
        next.hamiltonians.emplace_back(std::move(copy));
    }
    auto overlap_copy = copy_values(overlap);
    next.overlap = std::shared_ptr<const Container>(std::move(overlap_copy));
    // All allocations, validation and copies succeed before visible commit.
    auto replacement = accepted_;
    replacement.push_back(std::move(next));
    if (replacement.size() > 3)
    {
        replacement.erase(replacement.begin());
    }
    accepted_.swap(replacement);
}
void AcceptedCurvatureHistory::reset() { accepted_.clear(); }
std::size_t AcceptedCurvatureHistory::size() const { return accepted_.size(); }
std::size_t AcceptedCurvatureHistory::hamiltonian_count() const
{
    return accepted_.empty() ? 0 : accepted_.back().hamiltonians.size();
}
void AcceptedCurvatureHistory::validate_spin(std::size_t spin) const
{
    if (accepted_.empty() || spin >= hamiltonian_count())
    {
        throw std::invalid_argument("Curvature history spin channel is unavailable");
    }
}
CurvatureHistoryStamp AcceptedCurvatureHistory::stamp(std::size_t age) const
{
    if (age >= accepted_.size())
    {
        throw std::out_of_range("Curvature history age unavailable");
    }
    return accepted_[accepted_.size()-1-age].stamp;
}
CurvatureAcceptance AcceptedCurvatureHistory::acceptance(std::size_t age) const
{
    if (evidence_kind(age) != CurvatureEvidenceKind::provided_bound)
    {
        throw std::invalid_argument("Measured curvature residual is not an H error bound");
    }
    return accepted_[accepted_.size()-1-age].acceptance;
}
CurvatureEvidenceKind AcceptedCurvatureHistory::evidence_kind(std::size_t age) const
{
    if (age >= accepted_.size())
    {
        throw std::out_of_range("Curvature history age unavailable");
    }
    return accepted_[accepted_.size()-1-age].evidence_kind;
}
MeasuredCurvatureAcceptance AcceptedCurvatureHistory::measured_acceptance(std::size_t age) const
{
    if (evidence_kind(age) != CurvatureEvidenceKind::measured_exploratory)
    {
        throw std::invalid_argument("Provided H error bound is not measured exploratory evidence");
    }
    return accepted_[accepted_.size()-1-age].measured_acceptance;
}
std::unique_ptr<hamilt::HContainer<std::complex<double>>> AcceptedCurvatureHistory::copy_hamiltonian(
    std::size_t age, std::size_t spin) const
{
    if (age >= accepted_.size())
    {
        throw std::out_of_range("Curvature history age unavailable");
    }
    const auto& node = accepted_[accepted_.size()-1-age];
    if (spin >= node.hamiltonians.size())
    {
        throw std::out_of_range("Curvature history spin unavailable");
    }
    return copy_values(*node.hamiltonians[spin]);
}
std::unique_ptr<hamilt::HContainer<std::complex<double>>> AcceptedCurvatureHistory::copy_overlap(std::size_t age) const
{
    if (age >= accepted_.size())
    {
        throw std::out_of_range("Curvature history age unavailable");
    }
    const auto& node = accepted_[accepted_.size()-1-age];
    return copy_values(*node.overlap);
}
}
