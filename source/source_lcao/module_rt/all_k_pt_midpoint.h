#ifndef ABACUS_ALL_K_PT_MIDPOINT_H
#define ABACUS_ALL_K_PT_MIDPOINT_H

#include "actual_map_defect_step.h"

#include <complex>
#include <functional>
#include <vector>

class Parallel_Orbitals;

namespace module_rt
{
using AllKPtBlocks = std::vector<std::vector<std::complex<double>>>;

struct AllKPtStageResult
{
    bool success = false;
    AllKPtBlocks modified_velocity;
};

// ALL grid ranks call the same provider in the same order, including every
// rejected trial and fresh acceptance check. Inputs are raw physical Euclidean
// Qmid=(Qleft+Y)/2, never normalized. Returned GLOBAL column-major n-by-m_k
// velocities own storage and must agree on every rank. Known failure returns
// success=false AFTER completing the provider's own same-order collectives.
// Arbitrary backend exceptions amid those collectives cannot be recovered by
// this driver. The provider owns its physical frame/field/occupation contracts,
// including the SAME timestep and modified-field policy as this solve's h.
// For one solve, physical sources/frame/policy are fixed and equal midpoints
// must give deterministic numerical velocities; instrumentation may count calls.
using AllKPtStageCallback = std::function<AllKPtStageResult(const AllKPtBlocks&)>;
// Optional fixed linear inverse-Jacobian approximation for the ORIGINAL
// endpoint equation. Its input is left+h*V((left+Y)/2)-Y, not Phi(Y)-Y.
// Invoked only on the BLACS owner, with no provider/MPI calls or mutable
// physical sources inside.
// Every rank supplies the same enabled state. Captured operator provenance is
// the caller's contract. Returned blocks have the input shapes and finite values.
using AllKPtResidualPreconditioner = std::function<AllKPtBlocks(const AllKPtBlocks&)>;

struct AllKPtMidpointSettings
{
    ActualMapDefectInnerSolver inner_solver = ActualMapDefectInnerSolver::SafeguardedAnderson;
    int max_iterations = 200;
    bool verify_provider_repeat = false;
    double relaxation = 0.5;
    double map_tolerance = 2.0e-14; // Diagnostic reference and optional provider-repeat check.
    double equation_tolerance = 2.0e-14;
    double gram_tolerance = 1.0e-10; // Diagnostic reference, not an endpoint acceptance gate.
    ActualMapDefectAndersonSettings anderson;
    GramTangentCayleySettings cayley;
};

struct AllKPtResidual
{
    std::vector<double> absolute;
    std::vector<double> scaled;
    double joint_absolute = 0.0;
    double joint_scaled = 0.0;
    double max_scaled = 0.0;
};

struct AllKPtMidpointReport
{
    int iterations = 0;
    int stage_evaluations = 0;
    int fresh_evaluations = 0;
    int fresh_failures = 0;
    int svd_factorizations = 0;
    int last_svd_rank = 0;
    int anderson_attempts = 0;
    int anderson_accepted = 0;
    int anderson_rejected = 0;
    int history_resets = 0;
    int picard_steps = 0;
    int backtracks = 0;
    int input_gram_factorizations = 0;
    int cayley_gram_factorizations = 0;
    int cayley_small_factorizations = 0;
    int cayley_dense_factorizations = 0;
    int replicated_blocks = 0;
    bool fresh_verified = false;
    bool provider_repeat_measured = false;
    bool preconditioner_enabled = false;
    int preconditioner_evaluations = 0;
    AllKPtResidual provider_repeat_map;
    AllKPtResidual provider_repeat_equation;
    AllKPtResidual map;
    AllKPtResidual equation;
    AllKPtResidual gram;
};

struct AllKPtMidpointResult
{
    AllKPtBlocks endpoint;
    AllKPtMidpointReport report;
};

#ifdef __MPI
// Pure local real least-squares coefficients used by the midpoint AA backend
// and frozen-model calibration. Complex entries are packed into real/imaginary
// rows; no complex coefficients, normal equations or new LAPACK ABI are used.
// Inputs must be finite and equally sized. No MPI or acceptance occurs here.
std::vector<double> all_k_pt_real_least_squares(
    const AllKPtBlocks& columns, const std::vector<std::complex<double>>& residual,
    const ActualMapDefectAndersonSettings& settings, AllKPtMidpointReport& report);

// New opt-in numerical leaf; no old caller/default is changed. Every rank
// supplies the SAME already replicated accepted left state and metadata on an
// established valid BLACS grid. Positive ragged 1<=m_k<=n are supported. Hidden
// provider k/frame identity is a caller contract, not inferred from a tag.
//
// The left is fixed throughout. Start Y=left; never use a known-root seed.
// One joint real AA-II history covers all k and columns WITHOUT occupation or
// k weights, and resets on rejection. Every map performs an all-rank provider
// call, then owner-only pure hX Cayley work, then endpoint replication. The
// provider is NEVER called within a root-only callback.
//
// Success returns E=Phi(Y) only after FRESH provider evaluation at (left+E)/2.
// The sole convergence criterion is ORIGINAL E-left-h*Vfresh, globally and
// for every k. Phi(E)-E and Gram(E)-Gram(left) are measured diagnostics.
// The original equation uses returned Vfresh directly, not X*mid. No endpoint
// Lowdin, velocity projection, history/Psi/Charge publish.
// Failure throws without returning an endpoint or changing caller-owned input.
//
// Map scales max(1,||left||F+||E||F), equation adds h||Vfresh||F, Gram uses
// max(1,||left^dag left||F); joint scales use concatenated Frobenius norms.
// Absolute residuals are also returned. These are endpoint, not velocity errors.
AllKPtMidpointResult solve_all_k_pt_midpoint(
    const Parallel_Orbitals& grid, int basis_size,
    const std::vector<int>& occupied_counts, const AllKPtBlocks& global_left,
    double timestep_ha, const AllKPtStageCallback& provider,
    const AllKPtMidpointSettings& settings);

// Preconditioned proposals use original endpoint-equation residuals for
// Anderson least squares and merit/acceptance. The same original equation,
// acceptance criterion applies after a fresh provider evaluation. The Cayley
// map residual differs from the equation residual by (I-h*X/2)^-1 and is diagnostic.
// Fresh evaluation and return use the same converged joint iterate Y, checking
// Phi(Y)-Y and Y-left-h*Vfresh directly. This avoids a final undamped map update.
AllKPtMidpointResult solve_all_k_pt_midpoint(
    const Parallel_Orbitals& grid, int basis_size,
    const std::vector<int>& occupied_counts, const AllKPtBlocks& global_left,
    double timestep_ha, const AllKPtStageCallback& provider,
    const AllKPtResidualPreconditioner& preconditioner,
    const AllKPtMidpointSettings& settings);

// An optional explicit, non-authoritative initial right-endpoint guess.
// Shape, finite values and exact all-rank agreement are checked before any
// provider call. The accepted left, weights and sources are not changed.
// Even an already converged guess needs a fresh original-equation check.
// Map/Gram diagnostics are retained. A changed provider is never accepted by reuse.
// Existing overloads continue to start from the accepted left.
AllKPtMidpointResult solve_all_k_pt_midpoint(
    const Parallel_Orbitals& grid, int basis_size,
    const std::vector<int>& occupied_counts, const AllKPtBlocks& global_left,
    double timestep_ha, const AllKPtBlocks& initial_guess,
    const AllKPtStageCallback& provider,
    const AllKPtResidualPreconditioner& preconditioner,
    const AllKPtMidpointSettings& settings);
#endif
}
#endif
