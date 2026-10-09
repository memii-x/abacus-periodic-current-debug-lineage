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

struct AcceptedCurvatureGateResult
{
    AcceptedCurvatureGateResult(bool ready = false,
        AcceptedCurvatureGateReason why = AcceptedCurvatureGateReason::warmup)
        : eligible(ready), reason(why) {}
    bool eligible = false;
    AcceptedCurvatureGateReason reason = AcceptedCurvatureGateReason::warmup;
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
}

#endif
