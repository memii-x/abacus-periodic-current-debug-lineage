#include "accepted_curvature_gate.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace module_rt
{
namespace
{
bool valid_stamp(const CurvatureHistoryStamp& stamp)
{
    return stamp.electronic_step >= 0 && stamp.source_version != 0
        && stamp.frame_epoch != 0 && !stamp.identity.empty()
        && std::isfinite(stamp.time) && std::isfinite(stamp.timestep)
        && stamp.timestep > 0.0;
}

bool valid_acceptance(const CurvatureAcceptance& acceptance)
{
    return acceptance.physical_scf_converged
        && std::isfinite(acceptance.h_closure_residual)
        && acceptance.h_closure_residual >= 0.0
        && std::isfinite(acceptance.h_closure_limit)
        && acceptance.h_closure_limit > 0.0
        && acceptance.h_closure_residual <= acceptance.h_closure_limit
        && std::isfinite(acceptance.h_error_bound)
        && acceptance.h_error_bound >= 0.0
        && std::isfinite(acceptance.h_error_budget)
        && acceptance.h_error_budget > 0.0
        && acceptance.h_error_bound <= acceptance.h_error_budget;
}

AcceptedCurvatureGateResult check_history_boundary(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const std::size_t expected_spin_count)
{
    if (history.size() != 3)
    {
        return {false, AcceptedCurvatureGateReason::warmup};
    }
    if (expected_spin_count == 0)
    {
        return {false, AcceptedCurvatureGateReason::invalid_spin_count};
    }
    if (history.hamiltonian_count() != expected_spin_count)
    {
        return {false, AcceptedCurvatureGateReason::spin_coverage};
    }
    if (!valid_stamp(current_stamp))
    {
        return {false, AcceptedCurvatureGateReason::invalid_current_stamp};
    }
    const auto latest = history.stamp(0);
    if (latest.electronic_step == std::numeric_limits<int>::max()
        || current_stamp.electronic_step != latest.electronic_step + 1
        || current_stamp.source_version <= latest.source_version
        || current_stamp.frame_epoch != latest.frame_epoch
        || current_stamp.identity != latest.identity
        || current_stamp.timestep != latest.timestep)
    {
        return {false, AcceptedCurvatureGateReason::chronology};
    }
    const double scale = std::max(std::max(std::abs(current_stamp.time), std::abs(latest.time)),
                                  current_stamp.timestep);
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    if (!std::isfinite(tolerance)
        || tolerance > 1e-8 * current_stamp.timestep
        || !std::isfinite(current_stamp.time - latest.time)
        || current_stamp.time <= latest.time
        || std::abs((current_stamp.time - latest.time) - current_stamp.timestep) > tolerance)
    {
        return {false, AcceptedCurvatureGateReason::chronology};
    }
    return {true, AcceptedCurvatureGateReason::eligible};
}

bool valid_trial_evidence(const CurvatureTrialEvidence& evidence)
{
    return evidence.h_closure_measured
        && std::isfinite(evidence.h_closure_residual)
        && evidence.h_closure_residual >= 0.0
        && std::isfinite(evidence.h_closure_limit)
        && evidence.h_closure_limit > 0.0
        && evidence.h_closure_residual <= evidence.h_closure_limit
        && evidence.h_error_bound_measured
        && std::isfinite(evidence.h_error_bound)
        && evidence.h_error_bound >= 0.0
        && std::isfinite(evidence.h_error_budget)
        && evidence.h_error_budget > 0.0
        && evidence.h_error_bound <= evidence.h_error_budget;
}
}

AcceptedCurvatureGateResult evaluate_accepted_curvature_trial(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    const std::size_t expected_spin_count)
{
    const auto boundary = check_history_boundary(history, current_stamp, expected_spin_count);
    if (!boundary.eligible) { return boundary; }
    if (!valid_acceptance(current_acceptance))
    {
        return {false, AcceptedCurvatureGateReason::acceptance_evidence};
    }
    AcceptedCurvatureGateResult result{true, AcceptedCurvatureGateReason::eligible};
    result.operator_kind = CurvatureOperatorKind::accepted;
    return result;
}

AcceptedCurvatureGateResult evaluate_accepted_curvature_predictor(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& trial_evidence,
    const std::size_t expected_spin_count)
{
    const auto boundary = check_history_boundary(history, current_stamp, expected_spin_count);
    if (!boundary.eligible) { return boundary; }
    if (!valid_trial_evidence(trial_evidence))
    {
        return {false, AcceptedCurvatureGateReason::acceptance_evidence};
    }
    AcceptedCurvatureGateResult result{true, AcceptedCurvatureGateReason::eligible};
    result.operator_kind = CurvatureOperatorKind::predictor;
    return result;
}

AcceptedCurvatureGateResult select_curvature_operator(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance* accepted_evidence,
    const CurvatureTrialEvidence* predictor_evidence,
    const bool predictor_enabled,
    const std::size_t expected_spin_count)
{
    if (accepted_evidence != nullptr)
    {
        const auto accepted = evaluate_accepted_curvature_trial(
            history, current_stamp, *accepted_evidence, expected_spin_count);
        if (accepted.eligible) { return accepted; }
    }
    if (predictor_enabled && predictor_evidence != nullptr)
    {
        const auto predictor = evaluate_accepted_curvature_predictor(
            history, current_stamp, *predictor_evidence, expected_spin_count);
        if (predictor.eligible) { return predictor; }
        return predictor;
    }
    if (accepted_evidence != nullptr)
    {
        return evaluate_accepted_curvature_trial(
            history, current_stamp, *accepted_evidence, expected_spin_count);
    }
    return {false, AcceptedCurvatureGateReason::acceptance_evidence};
}
}
