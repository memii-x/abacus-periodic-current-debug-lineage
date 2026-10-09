#ifndef MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H
#define MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H

#include "accepted_curvature_history.h"
#include "accepted_curvature_gate.h"

#include <array>
#include <complex>
#include <memory>

namespace module_rt
{
// Four causal nodes are ordered as current trial, accepted age 0, age 1,
// age 2.  The weights act at the fixed midpoint between the trial and age 0.
// This class only produces scalar stencil metadata; it never combines H blocks.
struct AcceptedCurvatureStencil
{
    std::array<double, 4> midpoint_weights;
    std::array<double, 4> first_derivative_weights;
    std::array<double, 4> second_derivative_weights;
    std::array<double, 4> third_derivative_weights;
    double timestep = 0.0;
    double midpoint_error_bound = 0.0;
    double first_derivative_error_bound = 0.0;
    double second_derivative_error_bound = 0.0;
    double third_derivative_error_bound = 0.0;
};

struct AcceptedCurvatureHamiltonianCombination
{
    AcceptedCurvatureHamiltonianCombination();
    ~AcceptedCurvatureHamiltonianCombination();
    AcceptedCurvatureHamiltonianCombination(AcceptedCurvatureHamiltonianCombination&&) noexcept;
    AcceptedCurvatureHamiltonianCombination& operator=(AcceptedCurvatureHamiltonianCombination&&) noexcept;
    AcceptedCurvatureHamiltonianCombination(const AcceptedCurvatureHamiltonianCombination&) = delete;
    AcceptedCurvatureHamiltonianCombination& operator=(const AcceptedCurvatureHamiltonianCombination&) = delete;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> midpoint;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> first_derivative;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> second_derivative;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> third_derivative;
};

// Build a fixed-phase causal stencil from three accepted snapshots and one
// separate current trial.  The trial is checked but is never inserted into
// AcceptedCurvatureHistory.  The caller still owns all H arithmetic and must
// apply these weights to compatible folded blocks.
AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance);

AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence);

// Apply the checked stencil to one spin's folded HR blocks.  The current trial
// is a separate input and is never retained.  All inputs must have the same
// sparse layout as the accepted latest node; mismatches fail before arithmetic.
AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_hamiltonian(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    std::size_t spin = 0);

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_hamiltonian(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence,
    std::size_t spin = 0);

// The same causal combination for the overlap matrix.  It shares the history
// clock/evidence gate and is kept separate so callers cannot accidentally use
// an H spin as the metric.
std::unique_ptr<hamilt::HContainer<std::complex<double>>> combine_accepted_curvature_overlap(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance);

std::unique_ptr<hamilt::HContainer<std::complex<double>>> combine_accepted_curvature_overlap(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence);

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_overlap_jets(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance);

AcceptedCurvatureHamiltonianCombination combine_accepted_curvature_overlap_jets(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_evidence);
}

#endif
