#ifndef MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H
#define MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H

#include "accepted_curvature_history.h"
#include "accepted_curvature_gate.h"

#include <array>
#include <complex>
#include <limits>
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
    bool error_bounds_available = false;
    double midpoint_error_bound = std::numeric_limits<double>::quiet_NaN();
    double first_derivative_error_bound = std::numeric_limits<double>::quiet_NaN();
    double second_derivative_error_bound = std::numeric_limits<double>::quiet_NaN();
    double third_derivative_error_bound = std::numeric_limits<double>::quiet_NaN();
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

// Pure geometry: chronology, frame/identity and fixed-grid weights only. It
// neither approves a current trial nor supplies H or derivative error bounds.
AcceptedCurvatureStencil prepare_curvature_stencil_geometry(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp);

// Explicit exploratory route. Accepted nodes must have independent measured
// output-H closure; current H[rho_in] is part of the SCF map and needs no
// post-propagation closure certificate. Returned bounds remain unavailable.
AcceptedCurvatureStencil prepare_measured_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp);

AcceptedCurvatureHamiltonianCombination combine_measured_curvature_hamiltonian(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const CurvatureHistoryStamp& current_stamp,
    std::size_t spin);

std::unique_ptr<hamilt::HContainer<std::complex<double>>> combine_measured_curvature_overlap(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp);

AcceptedCurvatureHamiltonianCombination combine_measured_curvature_overlap_jets(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp);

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
