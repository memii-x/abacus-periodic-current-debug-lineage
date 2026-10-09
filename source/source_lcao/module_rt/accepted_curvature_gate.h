#ifndef MODULE_RT_ACCEPTED_CURVATURE_GATE_H
#define MODULE_RT_ACCEPTED_CURVATURE_GATE_H

#include "accepted_curvature_history.h"

#include <cstddef>

namespace module_rt
{
enum class AcceptedCurvatureGateReason
{
    eligible,
    warmup,
    invalid_spin_count,
    spin_coverage,
    invalid_current_stamp,
    chronology,
    acceptance_evidence
};

enum class CurvatureOperatorKind
{
    none,
    accepted,
    predictor
};

struct AcceptedCurvatureGateResult
{
    AcceptedCurvatureGateResult(bool ready = false,
        AcceptedCurvatureGateReason why = AcceptedCurvatureGateReason::warmup)
        : eligible(ready), reason(why) {}
    bool eligible = false;
    AcceptedCurvatureGateReason reason = AcceptedCurvatureGateReason::warmup;
    CurvatureOperatorKind operator_kind = CurvatureOperatorKind::none;
};

// Evidence for an SCF iteration-local predictor. It is intentionally not a
// CurvatureAcceptance: a predictor is not a physically accepted endpoint.
struct CurvatureTrialEvidence
{
    bool h_closure_measured = false;
    double h_closure_residual = 0.0;
    double h_closure_limit = 0.0;
    bool h_error_bound_measured = false;
    double h_error_bound = 0.0;
    double h_error_budget = 0.0;
};

// Check the boundary between three accepted snapshots and a prospective
// current trial. This is intentionally a pure, non-collective gate: callers
// must reduce the result over MPI before entering any collective midpoint
// validation. The current trial is never inserted into history by this call.
AcceptedCurvatureGateResult evaluate_accepted_curvature_trial(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    std::size_t expected_spin_count);

// Predictor gate for an unconverged SCF trial. It shares the accepted-history
// chronology/spin checks but never treats the trial as an accepted snapshot.
AcceptedCurvatureGateResult evaluate_accepted_curvature_predictor(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& trial_evidence,
    std::size_t expected_spin_count);

// Select exactly one operator for the current SCF iteration. Accepted
// evidence has priority once physical convergence is established. Predictor
// evidence is considered only when explicitly enabled and the accepted path
// is unavailable; otherwise compensation is disabled for this iteration.
AcceptedCurvatureGateResult select_curvature_operator(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance* accepted_evidence,
    const CurvatureTrialEvidence* predictor_evidence,
    bool predictor_enabled,
    std::size_t expected_spin_count);
}

#endif
