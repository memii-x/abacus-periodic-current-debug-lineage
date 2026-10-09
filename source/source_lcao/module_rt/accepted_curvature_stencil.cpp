#include "accepted_curvature_stencil.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
AcceptedCurvatureHamiltonianCombination::AcceptedCurvatureHamiltonianCombination() = default;
AcceptedCurvatureHamiltonianCombination::~AcceptedCurvatureHamiltonianCombination() = default;
AcceptedCurvatureHamiltonianCombination::AcceptedCurvatureHamiltonianCombination(
    AcceptedCurvatureHamiltonianCombination&&) noexcept = default;
AcceptedCurvatureHamiltonianCombination& AcceptedCurvatureHamiltonianCombination::operator=(
    AcceptedCurvatureHamiltonianCombination&&) noexcept = default;

namespace
{
using Container = hamilt::HContainer<std::complex<double>>;

void validate_values(const Container& matrix)
{
    for (int ip = 0; ip < matrix.size_atom_pairs(); ++ip)
    {
        const auto& pair = matrix.get_atom_pair(ip);
        const std::size_t count = static_cast<std::size_t>(pair.get_row_size())*pair.get_col_size();
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto* values = pair.get_pointer(ir);
            if (count > 0 && values == nullptr)
            {
                throw std::invalid_argument("Unallocated current curvature block");
            }
            for (std::size_t j = 0; j < count; ++j)
            {
                if (!std::isfinite(values[j].real()) || !std::isfinite(values[j].imag()))
                {
                    throw std::invalid_argument("Nonfinite current curvature block");
                }
            }
        }
    }
}

void same_layout(const Container& expected, const Container& actual)
{
    if (expected.get_paraV() != actual.get_paraV()
        || expected.size_atom_pairs() != actual.size_atom_pairs()
        || expected.is_gamma_only() != actual.is_gamma_only())
    {
        throw std::invalid_argument("Curvature arithmetic layout changed");
    }
    for (int ip = 0; ip < expected.size_atom_pairs(); ++ip)
    {
        const auto& old = expected.get_atom_pair(ip);
        const hamilt::AtomPair<std::complex<double>>* fresh = nullptr;
        for (int jp = 0; jp < actual.size_atom_pairs(); ++jp)
        {
            const auto& candidate = actual.get_atom_pair(jp);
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
            throw std::invalid_argument("Curvature arithmetic atom-pair layout changed");
        }
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            if (fresh->find_R(old.get_R_index(ir)) < 0)
            {
                throw std::invalid_argument("Curvature arithmetic translations changed");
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

void add_scaled(Container& result, const Container& source, double coefficient)
{
    if (!std::isfinite(coefficient))
    {
        throw std::invalid_argument("Nonfinite curvature stencil coefficient");
    }
    result.add_value_union(source, std::complex<double>(coefficient,0.0));
}

void validate_acceptance(const CurvatureAcceptance& a)
{
    if (!a.physical_scf_converged || !std::isfinite(a.h_closure_residual)
        || a.h_closure_residual < 0.0 || !std::isfinite(a.h_closure_limit)
        || a.h_closure_limit <= 0.0 || a.h_closure_residual > a.h_closure_limit
        || !std::isfinite(a.h_error_bound) || a.h_error_bound < 0.0
        || !std::isfinite(a.h_error_budget) || a.h_error_budget <= 0.0
        || a.h_error_bound > a.h_error_budget)
    {
        throw std::invalid_argument("Unaccepted current curvature trial");
    }
}

void validate_stamp(const CurvatureHistoryStamp& stamp)
{
    if (stamp.electronic_step < 0 || stamp.source_version == 0 || stamp.frame_epoch == 0
        || stamp.identity.empty() || !std::isfinite(stamp.time)
        || !std::isfinite(stamp.timestep) || stamp.timestep <= 0.0)
    {
        throw std::invalid_argument("Invalid current curvature trial stamp");
    }
}

double clock_tolerance(const CurvatureHistoryStamp& a, const CurvatureHistoryStamp& b)
{
    const double scale = std::max(std::max(std::abs(a.time), std::abs(b.time)), a.timestep);
    const double tolerance = 64.0*std::numeric_limits<double>::epsilon()*scale;
    if (tolerance > 1e-8*a.timestep)
    {
        throw std::invalid_argument("Curvature stencil clock lacks dt resolution");
    }
    return tolerance;
}

void compatible(const CurvatureHistoryStamp& older, const CurvatureHistoryStamp& newer)
{
    const double tolerance = clock_tolerance(older, newer);
    const double increment = newer.time-older.time;
    if (older.electronic_step == std::numeric_limits<int>::max()
        || newer.electronic_step != older.electronic_step+1
        || newer.source_version <= older.source_version || newer.frame_epoch != older.frame_epoch
        || newer.identity != older.identity || newer.timestep != older.timestep
        || !std::isfinite(increment) || increment <= 0.0
        || std::abs(increment-newer.timestep) > tolerance)
    {
        throw std::invalid_argument("Curvature stencil trial is not the next time node");
    }
}
}

AcceptedCurvatureStencil prepare_accepted_curvature_stencil_impl(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const double current_error_bound)
{
    if (history.size() != 3u)
    {
        throw std::invalid_argument("Three accepted snapshots are required for curvature stencil");
    }
    validate_stamp(current_stamp);
    const auto latest = history.stamp(0);
    compatible(latest, current_stamp);
    if (current_stamp.timestep != latest.timestep)
    {
        throw std::invalid_argument("Curvature stencil timestep changed");
    }
    for (std::size_t age = 0; age < 2; ++age)
    {
        const auto newer = history.stamp(age);
        const auto older = history.stamp(age+1);
        compatible(older, newer);
    }

    const double h = current_stamp.timestep;
    const double midpoint = 0.5*(current_stamp.time+latest.time);
    for (std::size_t age = 0; age < 3; ++age)
    {
        const auto node = history.stamp(age);
        const double expected = midpoint-(static_cast<double>(age)+0.5)*h;
        const double tolerance = clock_tolerance(node, current_stamp);
        if (std::abs(node.time-expected) > tolerance)
        {
            throw std::invalid_argument("Curvature history times are not a fixed midpoint grid");
        }
    }

    const std::array<double, 4> errors = {{current_error_bound,
        history.acceptance(0).h_error_bound, history.acceptance(1).h_error_bound,
        history.acceptance(2).h_error_bound}};
    const std::array<double, 4> abs_value = {{5.0/16.0, 15.0/16.0, 5.0/16.0, 1.0/16.0}};
    const std::array<double, 4> abs_first = {{23.0/24.0, 7.0/8.0, 1.0/8.0, 1.0/24.0}};
    const std::array<double, 4> abs_second = {{3.0/2.0, 7.0/2.0, 5.0/2.0, 1.0/2.0}};
    const std::array<double, 4> abs_third = {{1.0, 3.0, 3.0, 1.0}};
    AcceptedCurvatureStencil result;
    result.midpoint_weights = {{5.0/16.0, 15.0/16.0, -5.0/16.0, 1.0/16.0}};
    result.first_derivative_weights = {{23.0/24.0, -7.0/8.0, -1.0/8.0, 1.0/24.0}};
    result.second_derivative_weights = {{3.0/2.0, -7.0/2.0, 5.0/2.0, -1.0/2.0}};
    result.third_derivative_weights = {{1.0, -3.0, 3.0, -1.0}};
    result.timestep = h;
    for (std::size_t i = 0; i < errors.size(); ++i)
    {
        result.midpoint_error_bound += abs_value[i]*errors[i];
        result.first_derivative_error_bound += abs_first[i]*errors[i]/h;
        result.second_derivative_error_bound += abs_second[i]*errors[i]/(h*h);
        result.third_derivative_error_bound += abs_third[i]*errors[i]/(h*h*h);
    }
    return result;
}

AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance)
{
    validate_acceptance(current_acceptance);
    return prepare_accepted_curvature_stencil_impl(history, current_stamp, current_acceptance.h_error_bound);
}

AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence)
{
    if (!current_evidence.h_closure_measured
        || !std::isfinite(current_evidence.h_closure_residual)
        || current_evidence.h_closure_residual < 0.0
        || !std::isfinite(current_evidence.h_closure_limit)
        || current_evidence.h_closure_limit <= 0.0
        || current_evidence.h_closure_residual > current_evidence.h_closure_limit
        || !current_evidence.h_error_bound_measured
        || !std::isfinite(current_evidence.h_error_bound)
        || current_evidence.h_error_bound < 0.0
        || !std::isfinite(current_evidence.h_error_budget)
        || current_evidence.h_error_budget <= 0.0
        || current_evidence.h_error_bound > current_evidence.h_error_budget)
    {
        throw std::invalid_argument("Unaccepted current curvature predictor evidence");
    }
    return prepare_accepted_curvature_stencil_impl(history, current_stamp, current_evidence.h_error_bound);
}

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_hamiltonian(
    const AcceptedCurvatureHistory& history,
    const Container& current_hamiltonian,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    std::size_t spin)
{
    const auto stencil = prepare_accepted_curvature_stencil(history,current_stamp,current_acceptance);
    auto latest = history.copy_hamiltonian(0,spin);
    same_layout(*latest,current_hamiltonian);
    validate_values(current_hamiltonian);
    auto midpoint = zero_like(*latest);
    auto first = zero_like(*latest);
    auto second = zero_like(*latest);
    auto third = zero_like(*latest);
    add_scaled(*midpoint,current_hamiltonian,stencil.midpoint_weights[0]);
    add_scaled(*first,current_hamiltonian,stencil.first_derivative_weights[0]/stencil.timestep);
    add_scaled(*second,current_hamiltonian,stencil.second_derivative_weights[0]/(stencil.timestep*stencil.timestep));
    add_scaled(*third,current_hamiltonian,stencil.third_derivative_weights[0]
        /(stencil.timestep*stencil.timestep*stencil.timestep));
    for (std::size_t age = 0; age < 3; ++age)
    {
        auto node = history.copy_hamiltonian(age,spin);
        same_layout(*latest,*node);
        add_scaled(*midpoint,*node,stencil.midpoint_weights[age+1]);
        add_scaled(*first,*node,stencil.first_derivative_weights[age+1]/stencil.timestep);
        add_scaled(*second,*node,stencil.second_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep));
        add_scaled(*third,*node,stencil.third_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep*stencil.timestep));
    }
    AcceptedCurvatureHamiltonianCombination result;
    result.midpoint = std::move(midpoint);
    result.first_derivative = std::move(first);
    result.second_derivative = std::move(second);
    result.third_derivative = std::move(third);
    return result;
}

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_hamiltonian(
    const AcceptedCurvatureHistory& history,
    const Container& current_hamiltonian,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence,
    const std::size_t spin)
{
    const auto stencil = prepare_accepted_curvature_stencil(history,current_stamp,current_evidence);
    auto latest = history.copy_hamiltonian(0,spin);
    same_layout(*latest,current_hamiltonian);
    validate_values(current_hamiltonian);
    auto midpoint = zero_like(*latest);
    auto first = zero_like(*latest);
    auto second = zero_like(*latest);
    auto third = zero_like(*latest);
    add_scaled(*midpoint,current_hamiltonian,stencil.midpoint_weights[0]);
    add_scaled(*first,current_hamiltonian,stencil.first_derivative_weights[0]/stencil.timestep);
    add_scaled(*second,current_hamiltonian,stencil.second_derivative_weights[0]/(stencil.timestep*stencil.timestep));
    add_scaled(*third,current_hamiltonian,stencil.third_derivative_weights[0]
        /(stencil.timestep*stencil.timestep*stencil.timestep));
    for (std::size_t age = 0; age < 3; ++age)
    {
        auto node = history.copy_hamiltonian(age,spin);
        same_layout(*latest,*node);
        add_scaled(*midpoint,*node,stencil.midpoint_weights[age+1]);
        add_scaled(*first,*node,stencil.first_derivative_weights[age+1]/stencil.timestep);
        add_scaled(*second,*node,stencil.second_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep));
        add_scaled(*third,*node,stencil.third_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep*stencil.timestep));
    }
    AcceptedCurvatureHamiltonianCombination result;
    result.midpoint = std::move(midpoint);
    result.first_derivative = std::move(first);
    result.second_derivative = std::move(second);
    result.third_derivative = std::move(third);
    return result;
}

std::unique_ptr<Container> combine_accepted_curvature_overlap(
    const AcceptedCurvatureHistory& history,
    const Container& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance)
{
    auto result = combine_accepted_curvature_overlap_jets(history,current_overlap,current_stamp,current_acceptance);
    return std::move(result.midpoint);
}

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_overlap_jets(
    const AcceptedCurvatureHistory& history,
    const Container& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance)
{
    const auto stencil = prepare_accepted_curvature_stencil(history,current_stamp,current_acceptance);
    auto latest = history.copy_overlap(0);
    same_layout(*latest,current_overlap);
    validate_values(current_overlap);
    auto midpoint = zero_like(*latest);
    auto first = zero_like(*latest);
    auto second = zero_like(*latest);
    auto third = zero_like(*latest);
    add_scaled(*midpoint,current_overlap,stencil.midpoint_weights[0]);
    add_scaled(*first,current_overlap,stencil.first_derivative_weights[0]/stencil.timestep);
    add_scaled(*second,current_overlap,stencil.second_derivative_weights[0]/(stencil.timestep*stencil.timestep));
    add_scaled(*third,current_overlap,stencil.third_derivative_weights[0]
        /(stencil.timestep*stencil.timestep*stencil.timestep));
    for (std::size_t age = 0; age < 3; ++age)
    {
        auto node = history.copy_overlap(age);
        same_layout(*latest,*node);
        add_scaled(*midpoint,*node,stencil.midpoint_weights[age+1]);
        add_scaled(*first,*node,stencil.first_derivative_weights[age+1]/stencil.timestep);
        add_scaled(*second,*node,stencil.second_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep));
        add_scaled(*third,*node,stencil.third_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep*stencil.timestep));
    }
    AcceptedCurvatureHamiltonianCombination result;
    result.midpoint = std::move(midpoint);
    result.first_derivative = std::move(first);
    result.second_derivative = std::move(second);
    result.third_derivative = std::move(third);
    return result;
}

std::unique_ptr<Container> combine_accepted_curvature_overlap(
    const AcceptedCurvatureHistory& history,
    const Container& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence)
{
    auto result = combine_accepted_curvature_overlap_jets(
        history, current_overlap, current_stamp, current_evidence);
    return std::move(result.midpoint);
}

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_overlap_jets(
    const AcceptedCurvatureHistory& history,
    const Container& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence)
{
    const auto stencil = prepare_accepted_curvature_stencil(history,current_stamp,current_evidence);
    auto latest = history.copy_overlap(0);
    same_layout(*latest,current_overlap);
    validate_values(current_overlap);
    auto midpoint = zero_like(*latest);
    auto first = zero_like(*latest);
    auto second = zero_like(*latest);
    auto third = zero_like(*latest);
    add_scaled(*midpoint,current_overlap,stencil.midpoint_weights[0]);
    add_scaled(*first,current_overlap,stencil.first_derivative_weights[0]/stencil.timestep);
    add_scaled(*second,current_overlap,stencil.second_derivative_weights[0]/(stencil.timestep*stencil.timestep));
    add_scaled(*third,current_overlap,stencil.third_derivative_weights[0]
        /(stencil.timestep*stencil.timestep*stencil.timestep));
    for (std::size_t age = 0; age < 3; ++age)
    {
        auto node = history.copy_overlap(age);
        same_layout(*latest,*node);
        add_scaled(*midpoint,*node,stencil.midpoint_weights[age+1]);
        add_scaled(*first,*node,stencil.first_derivative_weights[age+1]/stencil.timestep);
        add_scaled(*second,*node,stencil.second_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep));
        add_scaled(*third,*node,stencil.third_derivative_weights[age+1]
            /(stencil.timestep*stencil.timestep*stencil.timestep));
    }
    AcceptedCurvatureHamiltonianCombination result;
    result.midpoint = std::move(midpoint);
    result.first_derivative = std::move(first);
    result.second_derivative = std::move(second);
    result.third_derivative = std::move(third);
    return result;
}
}
