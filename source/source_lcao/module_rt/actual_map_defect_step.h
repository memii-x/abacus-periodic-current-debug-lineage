#ifndef MODULE_RT_ACTUAL_MAP_DEFECT_STEP_H
#define MODULE_RT_ACTUAL_MAP_DEFECT_STEP_H

#include <complex>
#include <functional>
#include <vector>

namespace module_rt
{
enum class ActualMapDefectSolver
{
    DenseReference,
    LowRank
};

enum class ActualMapDefectInnerSolver
{
    RelaxedPicard,
    SafeguardedAnderson
};

// The midpoint is formed in a common orthonormal coefficient frame.  The
// default chord preserves the historical path.  OccupiedPhaseAligned first
// removes a full-rank occupied-space unitary mismatch between the two frames;
// it is only valid for equal positive occupations and a nonsingular overlap.
enum class ActualMapMidpointPolicy
{
    OrbitalChord,
    OccupiedPhaseAligned
};

struct ActualMapDefectAndersonSettings
{
    int history_depth = 4;
    double svd_relative_cutoff = 1.0e-12;
    double coefficient_l1_limit = 10.0;
    double step_limit = 4.0;
    double sufficient_decrease = 1.0e-4;
    int max_backtracks = 12;
};

struct ActualMapFrames
{
    std::vector<std::complex<double>> left_root;
    std::vector<std::complex<double>> left_inverse_root;
    std::vector<std::complex<double>> right_root;
    std::vector<std::complex<double>> right_inverse_root;
    std::vector<std::complex<double>> stage_root;
    std::vector<std::complex<double>> stage_inverse_root;
};

struct ActualMapDefectSettings
{
    ActualMapDefectSolver solver = ActualMapDefectSolver::DenseReference;
    ActualMapDefectInnerSolver inner_solver = ActualMapDefectInnerSolver::RelaxedPicard;
    ActualMapMidpointPolicy midpoint_policy = ActualMapMidpointPolicy::OrbitalChord;
    // Default preserves the original single-shot correction. When enabled,
    // a failed nonlinear closure may retry the same map with reduced defect
    // injection; failed trials never update the endpoint.
    bool adaptive_correction = false;
    double correction_scale = 1.0;
    double minimum_correction_scale = 0.125;
    int maximum_correction_retries = 3;
    ActualMapDefectAndersonSettings anderson;
    int max_iterations = 200;
    double relative_tolerance = 2.0e-14;
    double relaxation = 0.5;
    double gram_floor = 1.0e-12;
    double gram_tolerance = 1.0e-10;
    double frame_tolerance = 1.0e-10;
    double linear_tolerance = 2.0e-12;
};

struct ActualMapDefectStep
{
    std::vector<std::complex<double>> endpoint;
    int iterations = 0;
    double closure_residual = 0.0;
    double endpoint_gram_error = 0.0;
    double max_cn_backward_error = 0.0;
    int full_cn_factorizations = 0;
    int small_factorizations = 0;
    int root_cholesky_checks = 0;
    // Actual work, including rejected Anderson/backtracking evaluations and
    // the independent closure check. The initial raw CN is not a map call.
    int map_evaluations = 0;
    // Candidate-defect entry point only; fixed-K/MPI paths leave this zero.
    int candidate_defect_evaluations = 0;
    int svd_factorizations = 0;
    int last_svd_rank = 0;
    int anderson_attempts = 0;
    int anderson_accepted = 0;
    int anderson_rejected = 0;
    int history_resets = 0;
    int damping_backtracks = 0;
    int fallback_steps = 0;
    int fresh_closure_failures = 0;
    double correction_scale_used = 1.0;
    int correction_retries = 0;
};

// Form a normalized projection midpoint from two coefficient matrices in the
// same orthonormal frame.  This helper deliberately has no nonorthogonal
// endpoint metric argument: callers must transport S_L/S_R into this common
// frame first.  OccupiedPhaseAligned is fail-closed for a rank-deficient
// occupied overlap and is intended for equal positive occupations only.
std::vector<std::complex<double>> actual_map_projection_midpoint(
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left,
    const std::vector<std::complex<double>>& right,
    ActualMapMidpointPolicy policy,
    double gram_floor);

// Exploratory CPU/global-dense, column-major, equal packed occupied states.
// Input/output Q are physical orthonormal coordinates. Lc is the existing
// coefficient-space stage generator; K is the raw-map PHYSICAL cubic defect
// and need not be anti-Hermitian. Neither is silently symmetrized.
// Same raw map: normalize(Rright Cayley(h Lc) Rleft^-1 Qleft).
// Inject h^3 Rs^-1 X Rs inside that same coefficient Cayley, recomputing X
// from the corrected candidate midpoint until returned-endpoint closure.
// Root pairs must be finite, Hermitian positive, mutually inverse. Failed
// calls throw without modifying inputs/history; physical SCF is NOT solved.
// Default RelaxedPicard retains its configured damping and thresholds even
// after an independent closure check fails. Optional
// SafeguardedAnderson solves the SAME map with real-coefficient AA-II (the map
// contains conjugation/Gram operations), thin real SVD and same-map damped
// Picard backtracking. Its history belongs only to this invocation. Neither
// variant guarantees global convergence or selection of a unique branch.
// No energy shift, raw fallback, threshold relaxation, MPI/runtime activation
// or publication is implied. Map/Gram/linear/SVD/allocation errors remain fatal;
// only explicit proposal guards and successful-map residual growth reject a
// proposal. Every returned nonzero-defect endpoint passes a fresh original-map
// closure evaluation. Counters are available only with a successful result.
ActualMapDefectStep actual_map_defect_step(
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left_q,
    const std::vector<std::complex<double>>& coefficient_generator,
    const std::vector<std::complex<double>>& physical_defect,
    const ActualMapFrames& frames,
    double timestep,
    const ActualMapDefectSettings& settings);

// Synchronous exploratory CPU callback. Its read-only argument is the exact
// normalized physical/common-frame Cs used for this map's Y/X projection.
// Return a finite, column-major basis_size^2 physical cubic defect K(Cs), in
// the fixed-K API's units, without h^3 or correction scaling. The evaluator
// must be deterministic, must not mutate inputs/history, and may throw.
// The library cannot roll back side effects owned by an external callback.
using ActualMapCandidateDefectEvaluator = std::function<std::vector<std::complex<double>>(
    const std::vector<std::complex<double>>&)>;

// This explicit opt-in rebuilds K and X on the same Cs at every map call,
// including the independent returned-endpoint closure check. The CN stage
// generator stays fixed. Both dense and low-rank solvers use the same factors;
// no dynamic MPI/provider/runtime activation or varying-metric validation is
// implied. Empty callbacks, adaptive correction, and correction_scale != 1
// fail closed. A zero callback still runs midpoint/closure checks, because a
// zero value on one candidate cannot justify the fixed-K raw shortcut.
ActualMapDefectStep actual_map_defect_step_with_candidate_defect(
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left_q,
    const std::vector<std::complex<double>>& coefficient_generator,
    const ActualMapCandidateDefectEvaluator& evaluate_defect,
    const ActualMapFrames& frames,
    double timestep,
    const ActualMapDefectSettings& settings);
}

#endif
