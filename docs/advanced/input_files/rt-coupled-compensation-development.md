# Coupled compensation development boundary

Exploratory branch: `codex/develop-compensation-coupled-20261009`.
Baseline: `06e679f01ca1727939663c2da08d580c960c60b4`.
Owner: the compensation chat. The complete-field-subgroup chat owns its separate worktree.

This branch adds a CPU/global-dense orthonormal-frame kernel and focused tests.
It does not currently change the runtime propagation or any INPUT default.
The dirty September compensation prototype remains intact; it is not merged wholesale.
There is no material accuracy, production performance, or MPI compensation acceptance.

`coupled_defect_step` takes packed equal-occupation columns, anti-Hermitian L/K,
the timestep, and explicit solve controls. It uses the existing BLAS/LAPACK and
occupied-metric transform interfaces. The accepted endpoint is independently
rechecked against its own reconstructed correction. DenseReference factors a
full Cayley matrix on every inner iteration; LowRank reuses a physical CN
factorization as described below. Neither is wired to a propagation caller.

## First kernel contract

The mathematical provider must explicitly identify the coordinates in which the
left endpoint, candidate right endpoint, stage metric, physical generator, and
defect action are expressed. A raw endpoint and a corrected candidate are
different inputs, not interchangeable cached values.

For a fixed metric, construct the normalized midpoint from the corrected candidate,
rebuild the occupied-empty defect direction, and close the candidate/X fixed point.
Keep the physical Hamiltonian separate from the numerical correction generator.
Recompute each trial from the same accepted left endpoint; do not accumulate trial
corrections. A failed solve must not mutate that endpoint or accepted history.

For a moving metric, stage-metric anti-Hermiticity alone does not prove endpoint
Gram preservation. The first candidate test interface must explicitly supply
endpoint coordinate maps and the transformed generator, including the connection.
These maps are an oracle contract, not an approved production square-root algorithm.

If $Q=R(t)C$ and $R^\dagger R=S$, then

$$L_Q=R L_C R^{-1}+\dot R R^{-1}.$$

An experimental endpoint update may use

$$C_{n+1}=R_{n+1}^{-1}U_QR_n C_n.$$

Neither $R L_C R^{-1}$ alone nor end-of-step normalization is equivalent to this
update. A constant-metric test does not validate moving-metric implementation.
The actual sHG frame/connection and discrete-stage map must be audited before any
runtime caller is added. Do not replace the physical endpoint-average stage with
a true midpoint unnoticed: this changes the defect coefficients.

## Verification gates before runtime wiring

1. Independent complex matrix oracles: occupied gauge covariance, nonconsecutive
   occupied indices, positive/nonpositive Gram behavior, and fail-closed solves.
2. Fixed H and prescribed time-dependent endpoint-average H: density/projector
   convergence, including curvature and noncommutator omission controls.
3. Moving metric with exact continuous solution: endpoint Gram, transformed
   density, connection compatibility, and comparison to direct CN plus Lowdin.
4. Self-consistent physical-H closure separate from correction closure; noise and
   startup/history stencils audited at the actual discrete time layers.
5. Local dense kernel first; any distributed implementation needs independent
   MPI layouts and explicit data contracts. Dense single-rank tests cannot release MPI.
6. Only then request matched material runs and separately evaluate wall cost.

INPUT metadata is unchanged because no new INPUT or runtime behavior is added.
No complete ABACUS build or new binary is claimed by this document.

## First focused C++ gate (2026-10-09)

Fresh CMake/CTest compiled the actual kernel, unchanged occupied Lowdin source,
and existing BLAS connector under `-std=c++11`. Six GTests passed: independent
two-level perturbation gain, multi-occupied density fourth order, occupied
rotation covariance, forward/reverse closure, rejected-step input preservation,
and invalid input/Gram/anti-Hermitian contracts. The focused test binary SHA256
is `1dd0c71c1d3f4eaf9c5b825f13813458eaaca8ff775a7f5c3d3048b69fc8e8af`.
This does not verify the full-program build or the production CMake test target.

The diff governance checker reports two header-include warnings only. Both
are required: the result owns `std::vector<std::complex<double>>` by value and
the function declarations expose the same standard types. Do not forward-declare
standard-library templates. Diff whitespace checks pass. No new global dependency,
INPUT behavior, or runtime caller is introduced.

The economical solver preserves this full-system reference. Since
$X=YC_s^\dagger-C_sY^\dagger$, the correction has rank at most $2N_{occ}$.
Factor $M=I-hL/2$ once. Let $a=h^3/2$, $U=[-aY,aC_s]$,
$V^\dagger=[C_s^\dagger;Y^\dagger]$, and $W=M^{-1}U$. The corrected equation
has left matrix $M+UV^\dagger$ and can be solved as

$$C_+=C_{raw}-W(I+V^\dagger W)^{-1}V^\dagger(C_{raw}+C_n).$$

This follows from Woodbury with the correction also included in the right side;
omitting that right-side change solves a different method.

The LowRank option is now implemented as an explicit local kernel setting, not
an INPUT switch. DenseReference remains the default and independent numerical
reference. LowRank factors M once with LAPACK, reuses triangular solves for the
2*Nocc correction columns, and solves the small Schur system on each candidate.
Returned diagnostics count full and small factorizations. It preserves the
same inner closure and independent accepted-endpoint check. Rank can approach
the full basis dimension, so fewer full factorizations alone is not a speed gate.
No wall-time benchmark or material speed result is claimed.

## Low-rank focused gate (2026-10-09)

Ten GTests pass under the same focused C++11 build: the preceding six reference
tests plus complex dense/low-rank agreement and rejected solve preservation,
endpoint-average time-dependent curvature fourth order, moving-frame endpoint
Gram/physical-density fourth order, and a 16-basis/one-occupied thin-space
dense agreement with forward/reverse closure. Both the small-dimensional and
thin-space cases assert one full factorization for LowRank. The moving-frame
case supplies analytic diagonal R(t); it does not certify general sHG transport.
The noncommuting timed case and physical SCF remain independent next gates.
Focused binary SHA256:
`ef13d62e41672298ee846709f302058357e966fcdfe4cfa35a4ddb251785a9a3`.

The next focused run adds an independent two-level rotating-H exact exponential
oracle and omission control: complete curvature plus commutator K gives fourth
order, while omission of the commutator stays second order. Eleven tests pass;
binary SHA256 `6c8c371c584cfae04c743b7c3ae976b488c24832904e355611ca1c4aa158c3f6`.
Actual sHG mapping limitations and the necessary root derivative/connection
bridge are recorded in `rt-coupled-compensation-shg-stage-audit.md`. No test
here proves the original common-phase CN map equals the orthonormal oracle.
