# Transactional accepted curvature history

2026-10-09. Exploratory complex-HR owner with an opt-in SCF H-closure
diagnostic caller. Existing single RealSpaceHSHistory, propagation, restart
outputs and stable main are unchanged.

The new owner stores at most three accepted snapshots, independently owning
each spin HR and S through deep copied HContainer values. A current SCF trial
is not stored by this class. Append requires caller-supplied physical acceptance,
finite measured H closure within its positive limit and an H error bound within
its positive budget. Source version, frame epoch, electronic step/time/dt and
a nonempty caller identity (including units/geometry/basis/layout/spin) are
explicit. These values are obligations on the caller, not measurements by the
owner; false physical evidence cannot be detected by this metadata API.
Acceptance residuals, limits, per-snapshot error bounds and budgets are retained
with each snapshot and returned by value for later stencil error accounting.

Consecutive appends require electronic step+1, strictly increasing source
version, equal frame epoch/identity/dt and time increment equal to dt within
64 machine-epsilon relative clock tolerance.
The absolute-clock tolerance must additionally be at most 1e-8 of dt;
unresolvable large-offset clocks reject rather than permitting a whole-step
slip. The caller can use a consistently rebased clock after explicit reset.
Duplicate same-step SCF commits, skips, timestep/frame/layout/topology changes
are rejected. No automatic reset,
averaging or correction accumulation is performed. Reset explicitly discards
history and permits a new first snapshot at an arbitrary nonnegative step,
supporting later restart bootstrap; it does NOT restore derivative readiness.
There is no MD-block stamp: consecutive electronic steps may cross an MD block
only when fixed-ion geometry/frame identities actually remain unchanged.

Snapshots check unrestricted-R inputs, finite allocated block values, spin/layout
owner identity, and unchanged atom-pair offsets/shapes/translation topology per
spin/S. HR spin topologies may differ from each other. All validation and deep
copies, then replacement-vector allocation, complete before swap. Failure leaves
old snapshots unchanged. Returned HR/S are owning copies; no mutable history
buffer is exposed. Retained shared internal snapshots avoid recopying old values
on transaction preparation; evicted values release when temporary replacement
goes out of scope. Returned copies can outlive reset intentionally. Raw layout
owner pointers remain externally owned and must stay alive; the identity key
must change if a mutable descriptor is rebuilt in place. MPI coordination and
collective accept/reject are not implemented.

Seventeen C++11 GTests cover bounded three-snapshot retention and deep-copy isolation,
rejected SCF/closure/noise evidence, duplicate/skipped steps, timestep/frame/key/
version/topology changes, multiple spins, nonfinite late-spin atomic failure,
clock mismatch, missing pointers, age/spin bounds and explicit reset/restart.
Initial append scaffold failed the expected assertions before implementation.
Fresh standalone receipt: analysis/quasistatic-defect-theory/cpp-accepted-history-20261009/final/verification.json.
Native test/build registration exists; full-project build/MPI acceptance is not
verified. This version supports complex HContainer only; real-TR PBE production
support still needs an explicit adapter/instantiation and tests, not a silent
conversion or unsafe reinterpretation.

The real-HContainer capture adapter now performs an explicit, topology-preserving
copy into the complex owner used by the exploratory bridge. It accepts either a
real or already-complex production snapshot and rejects layout, translation, or
allocation mismatches; it does not claim that the production SCF has supplied a
closed endpoint.

`accepted_curvature_error` adds explicit squared numerator/denominator terms and
a normalized local L2 H(R) closure residual for matching real or complex
HContainer pairs, with finite-value, allocation, and topology checks. The caller
must reduce the two squared terms separately over its MPI layout before applying
a global CurvatureAcceptance budget; reducing per-rank ratios would be wrong.
The same terms API accepts vectors of spin-channel HContainer owners, rejects
null or mismatched spin counts, and accumulates channels before MPI reduction.

`AcceptedCurvatureTrial<T>` is a separate one-snapshot owner for SCF diagnostics:
it deep-copies the latest trial vector, replaces it transactionally, and only
compares a later trial or accepted vector at the same electronic step with a strictly later
iteration version. It is deliberately not connected to `RealSpaceHSHistory` or
the propagator; a future runtime caller must supply the iteration version and
perform the global MPI reduction explicitly.

The opt-in input `td_h_closure_diagnostics` now supplies that runtime caller in
`ESolver_KS_LCAO_TDDFT::iter_finish`. It samples the current multi-spin HR
vector after the base SCF iteration and before the existing accepted-H/psi save
path. This samples the currently assembled HR, not a separately rebuilt
Hamiltonian evaluated on the new output density. Every later same-step iteration emits the
globally reduced squared difference, squared reference norm, and normalized
residual and the actual convergence flag to `td_h_closure_diagnostics.tsv`;
a new electronic step starts a new
trial chronology. The default is false, and the diagnostic cannot alter SCF
acceptance, H/S history, propagation, force, current, or Berry output. MPI
failure/chronology disagreement is fail-closed when the switch is enabled.
The standalone test uses a 10% perturbation and a mismatched translation block;
this utility measures supplied trial/accepted H data and does not infer an SCF
closure bound from `drho` or any other existing convergence scalar.

### Accepted-output local-PBE probe

The same default-off switch additionally creates `td_output_h_closure.tsv`.
`OutputDensityPotentialTrial` copies the actual `get_eff_v()` buffer at entry to
`hamilt2rho_single`, before propagation. It permits a complete same-key retry,
rejects backward chronology, and never accumulates old differences. After the
base `iter_finish`, only true SCF acceptance can consume this snapshot.
For fixed-ion, fixed-cell PBE/NCPP with `nspin=1`, `td_stype=2`, CPU/fp64 Gint,
and `kpar=bndpar=1`, all density dependence is in the local potential, so

$$
\Delta H_{\mu\nu}(R)=\int\phi_{\mu0}(r)
  [V_{\mathrm{out}}(r)-V_{\mathrm{trial}}(r)]\phi_{\nu R}(r)\,dr.
$$

The probe integrates this difference into an independently allocated zero HR
using the production `cal_gint_vl` kernel. Fixed kinetic, ionic nonlocal and
explicit sHG field terms cancel at the same trial time/geometry. It does not
refresh/update the production Hamiltonian or change `vnew`, force_scc, mixing,
field state, or accepted history. In particular it does not trust `vnew`:
the energy convergence branch can evaluate the output potential twice and
replace that buffer with a zero second difference.

The reported Frobenius norms use native Ry and the NAO/R representation. They
are not the orthonormal-basis operator norm or an SCF fixed-point error bound,
and are **not** supplied as `h_error_bound` to a compensation acceptance gate.
Unsupported configurations produce an explicit header and no values. Supported
MPI ranks collectively validate preparation before the grid transfer; empty
local potential grids are represented without dereferencing a null buffer.
The old successive-H file and its meaning are unchanged. Default-off runs do
not allocate this probe. Physical non-interference and real-grid tests remain
separate acceptance gates; compiling these adapters does not establish them.

The CPU selected-occupied-RHS adapter now preserves a supplied midpoint view
when packing noncontiguous columns. Only the RHS descriptor changes; H/S retain
their full-basis descriptor. Independent two-level Ry-CN tests distinguish
stage, history and endpoint metrics. This does not enable a production X
correction caller or the tensor/GPU packed-midpoint path.

### What a certified self-consistent H bound would require

Fix the electronic step, accepted history and metric. Write the *unmixed*
endpoint map as $H^{j+1}=\Phi_h(H^j)$, including propagation and the subsequent
H evaluation from its output density. A proved contraction constant
$0\le q<1$ in one specified norm yields the a posteriori estimate
$$
\|H^{j+1}-H_*\|\le\frac{q}{1-q}\|H^{j+1}-H^j\|.
$$
For the current trial instead of its freshly evaluated successor, the bound is
$\|H^j-H_*\|\le\|\Phi_h(H^j)-H^j\|/(1-q)$. These are different bounds and
their iteration layer must not be interchanged. Ratios of observed successive
differences are not a proved global or local-ball contraction bound; a
mixed/Pulay update difference is not automatically the unmixed map residual.

A restricted fixed-metric route explains why small $h$ may help without
certifying the production method. For Hermitian $B$, the Cayley propagator
$U_h(B)=(I+ihB/2)^{-1}(I-ihB/2)$ obeys
$\|U_h(B_1)-U_h(B_2)\|_2\le h\|B_1-B_2\|_2$ by the resolvent identity.
Consequently, for a fixed initial density $D_n$,
$\|U_1D_nU_1^\dagger-U_2D_nU_2^\dagger\|_2
\le2h\|D_n\|_2\|B_1-B_2\|_2$.
If the density-to-H map has a proved Lipschitz bound $L_H$ and the stage
construction has bound $L_B$, their composition gives
$q\le2h\|D_n\|_2L_HL_B$ in the same representation and norm. This is only a
conditional route: Hartree/XC/EXX response, corrected-X construction, changing
metric, occupied projection and actual mixing all need their own bounds.
In particular, the causal midpoint's current-node coefficient $5/16$ alone is
not the Lipschitz constant of the full corrected endpoint map. Until these
bounds and a freshly evaluated map residual are available, the new per-iteration
diagnostic is evidence for investigation, not `h_error_bound` certification.

### Production chronology and the next residual boundary

The source audit establishes the following order, rather than assuming that
`iter_finish` produces a fresh output-density H:

1. `ESolver_KS_LCAO::iter_init` prepares EXX (when enabled) and marks HR for
   refresh. `HamiltLCAO::updateHk` initializes the operators while assembling
   the H used for this trial.
2. `ESolver_KS_LCAO_TDDFT::hamilt2rho_single` propagates from `psi_laststep`,
   then builds the trial density. `ESolver_KS::hamilt2rho` computes `drho`
   before charge mixing. Its norm depends on `scf_thr_type`; it is not a
   universally interchangeable H or density operator norm.
3. `ESolver_KS::iter_finish` calls `chgmixing_ks` (except the explicit predictor
   density stage), then `update_pot`. On an unconverged ordinary iteration,
   the new potential therefore generally belongs to the mixed density.
   On convergence, `update_pot` calls `cal_converged`, which calls
   `Potential::get_vnew` and then `update_from_charge`. This does rebuild
   the output-density potential and retains the new-minus-old potential
   difference for `force_scc`. It does not itself invalidate the assembled
   LCAO HR cache. This corrects the earlier audit's missed indirect call.
   The energy-threshold branch also calls `update_pot` with its current
   convergence flag and must be accounted for in a future probe.
4. The TD diagnostic samples existing HR. Later `store_h_s_psi` calls
   `updateHk`, but for the ordinary nspin=1 path the operator's `hr_done`
   flag still prevents a fresh Veff contribution. Updating the potential is
   therefore not an independent output-density HR assembly or residual
   measurement. Its `force_save` also includes exhausted iterations;
   a compensation acceptance path must not treat that case as convergence.

Consequently, adding an `updateHk` call after the base `iter_finish`, or
dividing successive-H differences by an observed convergence ratio, does not
close the missing residual boundary. The regression
`MixedUpdateIsNotUnmixedClosureEvidence` makes this explicit using
$\Phi(x)=x/2+1$: the fixed point is 2 and the current error is 2 at $x=0$,
whereas a mixed update with $\beta=10^{-6}$ is only $10^{-6}$. Applying
the unmixed $1/(1-q)$ bound to that mixed difference underestimates the error
by $10^6$. Known scalar mixing permits recovery by dividing by $\beta$;
no such scalar conversion is established for the production Pulay map.

The next runtime probe must retain the trial-input H and evaluate a separate
H from the *unmixed* arriving density before any mixing. At an accepted
iteration, the already updated output potential may be reusable, provided
an independent operator owner and a non-interference test establish its
identity and cache lifetime. This is not yet an implemented probe. The first supported
scope should be fixed-ion PBE without EXX/DFT+U/DeePKS, not an accidental
partial HSE evaluation. A shadow evaluation must have explicit ownership of
potential/operator caches; it must not overwrite production HR, input density,
`psi_laststep`, accepted histories, or mixer state. Both spins must be rebuilt
before the global residual reduction. A later physical contraction/error-bound
provider must remain separate from this measured residual: a measured residual
alone is not a proved distance to the self-consistent solution. Reusing a
production H object by temporarily swapping density/potential and restoring
only HR is insufficient because refresh flags and spin/operator caches also
change. Runtime probe implementation and its non-interference test remain
open; no such probe or compensation caller is enabled by this audit.

On 2026-10-23 the exploratory Hartree evaluator's serial FFT test passed
with the complete `MODULE_ESTATE_potentials_new` target (17 GTests).
It checks analytic cosine potentials/energies for nspin=1/2/4, legacy
equivalence, unchanged input density and no publication to static
`hartree_energy` from the probe. The serial fixture must not invoke the
MPI-linked pool reduction, so that call is guarded by `__MPI`; MPI builds
retain the original reduction. This is not a full shadow-H, MPI, or material
validation and does not close the runtime residual boundary above.

The every-iteration diagnostic change has a full exploratory CPU/MPI executable
link receipt (GNU 11.4, OpenMPI, OMP=1, LibRI/LibXC disabled), plus 40/40
parser/help tests and CLI help showing its unchanged default `False` and new
iteration/convergence semantics. YAML and INPUT Markdown were regenerated
from that executable. No INPUT case or material trajectory was executed, so
the emitted TSV rows and observable non-interference still lack runtime
acceptance. WSL cannot resolve this Windows worktree's Git administrative
path during CMake configuration; executable version output alone therefore
does not establish source-commit identity.

### Synthetic nonlinear midpoint fixed-point receipt

`PredictorMidpointClosesKnownNonlinearEndpointMap` exercises the production
predictor midpoint adapter inside a fixed-metric two-state response loop.
It uses $H(x)=\begin{pmatrix}x&g\\g&-x\end{pmatrix}$, $S=I$,
$D_n=|0\rangle\langle0|$, and $\Phi_h(x)=d+\lambda D_{11}$, with
$d=0.2$, $\lambda=0.8$, $g=0.7$ and three fixed history nodes $x=d$.
The midpoint diagonal is $m=(5x+11d)/16$. An independent closed-form oracle is
$$
\Phi_h(x)=d+\lambda\frac{h^2g^2}
{[1+h^2(m^2+g^2)/4]^2}.
$$
The map preserves $[d,d+\lambda]$. The Cayley/projector estimate above gives
the proved toy bound $q=2h\lambda(5/16)<1$. The test supplies the conservative
Frobenius H bound $\sqrt{2}|\Phi_h(x)-x|/(1-q)$ as trial evidence; it is not
estimated from residual ratios. Each iteration builds midpoint H/S using the
complex-HContainer adapter, evaluates the Cayley inverse in test-local dense arithmetic,
and returns to the same incoming state before evaluating the next density.
It checks norm preservation, the analytic map, independently bracketed fixed
point, both current- and next-iteration error bounds, and frozen history.

At dimensionless $h=0.2,0.1,0.05$, the bounds are $q=0.1,0.05,0.025$ and the
loop takes 4,4,3 iterations respectively. Native coverage passes 28 assertions
with one MPI-only skip; both ranks pass 28 non-death tests. The initial receipt
used test-local CN arithmetic only. It did not certify corrected-X propagation, moving metric,
Hartree/XC/EXX response, multiple occupied states or a material-time benchmark.
It verifies a nonlinear caller contract and an independently known error-bound
layer; those broader precision/stability/cost gates remain open.

The follow-up fixture now also links and calls production `solve_propagation`
on a one- or two-rank BLACS row grid. Each iteration scatters the midpoint H/S,
resets the incoming coefficients, invokes distributed CN, and reduces the
density population/norm through the project wrappers. The response loop uses
that production output, while retaining the separate dense and analytic
oracles. Production's Ry convention gives the Cayley coefficient
$dt_{\rm au}/4=h/2$, so the call supplies $dt_{\rm fs}=2h\,AU\_to\_FS$;
the toy h labels are still not fs benchmark claims. Fresh native coverage is
28 passed plus one MPI-only skip, and both ranks pass all 28 non-death tests.
This closes the direct CN linear-solve boundary only: it is not a production
SCF/provider caller, corrected X, general MPI layout, or moving-S test.

The next fixture extension propagates both identity RHS columns and uses
$D_n=\operatorname{diag}(1,f)$ with $f=0$ and $f=0.35$. Feedback is
$\Phi_h(x)=d+\lambda(D_{11}-f)$, so the independent oracle above acquires
the factor $(1-f)$ in its response term. The invariant interval becomes
$[d,d+\lambda(1-f)]$; the same conservative contraction bound remains valid
because $\|D_n\|_2=1$. All six occupation/timestep cases match the independent
fixed point and converge in 4,4,3 iterations for each occupation. Production
CN preserves each column norm, the cross-column Gram element and the weighted
electron count $1+f$ to the fixture tolerance $10^{-13}$. Native coverage is
28 passed with one MPI-only skip; both ranks pass 28 non-death tests.
This tests weighted-density feedback with two RHS columns, not occupied-band
selection or fractional-occupation Lowdin behavior: no orthonormalization is
called, S is fixed, and corrected X and physical Hartree/XC/EXX remain absent.

This is ownership scaffolding, NOT a derivative provider, physical SCF closure,
accurate startup, H noise estimator or restart serialization. Next combine
owned snapshots plus separate trial into fixed-phase derivative stencils with
explicit readiness/noise bounds; wire real physical H closure and accurate
bootstrap before production use. No scientific jobs or INPUT changes were made.

The parser/help regression test was rebuilt from the MPI+LCAO tree and passed
all 40 tests (including the ten `ReadInpTDDFT` cases) on 2026-10-09. This only
verifies input registration and validation; it is not a runtime or material
acceptance result.

The low-level CPU and tensor propagation APIs now have an explicit, nullable
`MidpointMatrices` injection point. When supplied, it validates the local
BLACS layout collectively, uses the supplied H/S as an already-evaluated
midpoint, and bypasses the legacy `half_Hmatrix` average; the existing
`EndpointMatrices` path remains post-propagation only. Packed occupied-RHS
tensor propagation rejects a midpoint provider until a matching packed-layout
adapter exists, rather than silently using the raw average. No production
caller passes this pointer yet, so default propagation is unchanged. The
focused MPI evolve target built successfully and both ranks passed all 8 tests;
the executable still reports the repository's existing MPI-finalization
warning after assertions pass, so that warning is not treated as a clean
runtime acceptance receipt. The MPI `esolver` target also rebuilt successfully.
`Evolve_elec::solve_psi` now carries an optional per-k midpoint vector down to
both CPU and tensor backends, with an explicit size check. Existing callers
omit it and therefore retain the historical behavior; this is only the
plumbing boundary for a future accepted-history provider.
The evolve regression additionally executes a valid supplied midpoint on the
CPU CN-linear-solve path and checks finite output, while retaining the packed
RHS rejection case.
`accepted_curvature_midpoint` now provides the first owning adapter from the
three-node accepted-history/four-node causal stencil to local dense midpoint
H/S buffers. It calls the existing time-dependent phase-folding path, requires
exactly three accepted nodes, checks dimensions and finite values, and leaves
BLACS descriptor attachment to the caller. Its 18-test standalone fixture
passes; the MPI `esolver` target also rebuilds. It is an adapter-only result:
no SCF caller, X correction, automatic error estimate, or production input is
connected yet.

Commit `936541949` adds the explicit descriptor attachment helper. It checks
local rows/columns, local storage length, and a non-null descriptor before
returning borrowed `MidpointMatrices`; a two-rank fixture passes 19/19,
including a mismatched-layout rejection. The owner lifetime remains an
explicit caller obligation.

The next adapter boundary is `AcceptedCurvatureMidpointBatch`. It owns one
stable midpoint per propagation k-point, finalizes all borrowed views against
one `Parallel_Orbitals` descriptor, and forbids append/read-before-finalize or
post-finalize mutation. It deliberately does not infer `k`/spin mapping,
update `H(k)`, or survive beyond the `solve_psi` call; the caller must supply
`kv.isk[ik]`, keep all ranks in the same ready state, and retain the batch
through propagation. A CPU packed occupied-RHS midpoint is now rejected
explicitly instead of being silently dropped, matching the tensor fail-closed
behavior. Focused MPI fixtures pass their assertions (20/20 history and 8/8
evolve assertions per rank); the repository's existing missing-MPI-finalize
launcher warning remains and is not treated as a clean runtime receipt.

This remains an adapter-only boundary. The current accepted-history builder
uses complex H/S containers, while ordinary PBE LCAO commonly stores real
`HContainer<double>` blocks; a real-to-complex history/promotion layer is still
required before a production PBE caller can be considered. Commit-local
promotion now exists for both standalone real containers and the midpoint
builder overload, with finite-value checks and a 22/22 non-MPI fixture pass.
The converter preserves AtomPair begin offsets and translations; a temporary
nonzero-R test had exposed this metadata loss before the fix. It is an explicit
copy and does not claim production PBE wiring. SCF chronology,
collective readiness, packed/full-RHS policy, LAPACK root placement, and
midpoint-versus-endpoint overlap semantics remain explicit integration gates.
The history owner now exposes an explicit spin-count/availability check so a
future provider can bind `kv.isk[ik]` before copying a channel; the midpoint
batch now stores `(k_index, spin)` slots and rejects non-explicit k ordering at
finalize. A 22/22 fixture covers the metadata path. The production audit still
finds no caller: `solve_psi` runs before the current SCF iteration is accepted,
while closure budgets are currently diagnostic-only. Therefore no runtime
provider is enabled until trial-versus-accepted chronology and collective
readiness are represented explicitly.

`accepted_curvature_gate` adds a pure eligibility diagnostic for the current
endpoint and three accepted nodes, including spin coverage, stamp validity,
consecutive step/source/frame identity, resolvable physical clock and explicit
closure/error evidence. The native fixture passes 23/23. This is not yet a
trial/accepted state machine or an MPI readiness reduction: its current
acceptance requirement still excludes unconverged SCF trials. Connecting it
before `solve_psi` would not resolve the implicit iteration, and setting
`physical_scf_converged=true` speculatively is explicitly forbidden. A separate
iteration-local derivative policy and final acceptance gate remain necessary.
The gate now also exposes `CurvatureTrialEvidence` for an unconverged
iteration-local predictor. It checks measured closure/error bounds without
claiming physical SCF convergence; its 23/23 fixture covers both accepted and
predictor decisions. This only defines the evidence contract: the existing
midpoint builder still consumes strict `CurvatureAcceptance`, so no predictor
can enter propagation accidentally until a separate trial-operator overload
and SCF fixed-point policy are reviewed.
The stencil layer now also has an explicit predictor overload: it consumes
`CurvatureTrialEvidence` and builds H/S midpoint and derivative combinations
without requiring the trial to claim physical SCF convergence. The same causal
weights and history nodes are used, and the trial remains unpromoted. Focused
and full native fixtures pass 2/2 and 23/23 respectively; this is an operator
adapter only. It still must not be passed to production propagation until a
fixed-point iteration policy, global MPI readiness reduction, and midpoint-S
post-normalization consistency rule are supplied. The gate also has an
explicit operator selector: strict accepted evidence has priority after
physical convergence; an unconverged predictor is selected only when its flag
is explicitly enabled and its independent trial evidence passes; otherwise
the result is `none`. The 23/23 fixture covers all three decisions. A separate
`collective_curvature_readiness` reduction now requires every rank to be
eligible and to select the same accepted/predictor kind before any later
midpoint collective; mixed rank eligibility or operator kinds return a uniform
disabled `rank_disagreement`, while all-rank rejection preserves a deterministic
diagnostic reason. The native fixture passes 25/25 non-MPI assertions (with
the rank-disagreement case skipped), and the two-rank MPI readiness filter
passes 3/3. This remains pure
policy—no history promotion or production `solve_psi` call is attached.
Header includes provide complete owned vectors/shared-pointer/complex types;
HContainer itself is forward declared. Scientific precision/stability/cost gates
remain open.

The two-rank history fixture now guards local element reads when a BLACS rank
owns zero entries (the global 1x1 matrix does not populate every rank). All
25 non-death tests pass on both ranks with a clean launcher exit. The existing
`SmallerAtomInventoryRejectsWithoutProcessExit` fork-based death test is run
separately without the MPI launcher and passes 1/1; putting it inside an
MPI-initialized run hangs. Thus this is split native/MPI coverage, not a claim
that the unfiltered two-rank suite passes. The assertions are unchanged.

The predictor overload now reaches both `fold_accepted_curvature_jets` and
`build_accepted_curvature_midpoint`, including explicit real-to-complex
promotion for PBE. Accepted and trial overloads share implementation helpers
but retain their distinct evidence types and validation. The predictor test
checks matching real/complex midpoint H/S at nonzero lattice translation,
missing-error-evidence rejection, unchanged input H, and unchanged accepted
history after both success and rejection. Fresh native coverage passes 26
assertions with one MPI-only case skipped; two ranks pass all 26 non-death
tests. This closes an adapter gap, not the SCF fixed-point policy: no production
caller, inferred H-error bound, endpoint metric rule or scientific run is added.
Production CMake now also registers the stencil, accepted time-folding and
third-phase-folding sources used by the midpoint adapter. Their previous
test-only registration did not establish the final executable link closure.

Trial capture now rejects zero iteration versions, repeated/backward versions,
backward electronic steps without explicit reset, and unallocated/nonfinite
H blocks before replacing any snapshot. The residual validator is reused for
each source's self-comparison to establish a finite, representable norm.
The new atomicity regression fails on the preceding implementation and passes
after the fix: rejection retains the original two-spin snapshot and its stamp;
forward steps remain legal, and reset permits a new chronology. Native coverage
passes 27 assertions with one MPI-only skip; two ranks pass 27 non-death tests.
This secures the diagnostic input contract; it does not turn a successive-H
difference into a certified distance to the self-consistent fixed point.

The separate `accepted_curvature_stencil` helper now implements the first
metadata gate without touching H blocks: it requires exactly three accepted
nodes and one independently supplied current trial, verifies the causal
midpoint grid and evidence, and returns cubic-interpolation weights for the
midpoint value, first derivative, curvature, and third time derivative. It also returns conservative
weighted bounds from the caller's H-error estimates. The current trial is not
promoted into history. These weights are an interface contract for a later
fixed-phase folded-H arithmetic adapter, not yet a production correction.
The same gate now supplies a separate midpoint-S combination, so later metric
terms can consume H and S from matching accepted/current nodes without treating
an H spin as the overlap matrix.
`accepted_curvature_time_folding` now passes the H/S jets through the existing
time-dependent k-space phase product rule, preserving the distinct H/S endpoint
values and their shared phase derivative terms.
`time_dependent_folding_third` adds the fourth block jet and the exact phase
factor $(-3x\dot{x}+i(x^3-\ddot{x}))e^{iA\cdot R}$, so the third folded
derivative is available without changing the established second-order API.
The folded S[0..3] now feeds `metric_root_jet` through a dense bridge, retaining
the existing positive-root, Hermitian, and reconstruction residual gates.
The same folded result can now be passed to `physical_generator_jet`; its
compatibility and anti-Hermitian residual gates remain authoritative.
`actual_map_defect_from_accepted_curvature` then constructs the existing
corrected-endpoint/X input and preserves its zeroth, first, and second closure
residual checks. The stage quadratic coefficient is explicit caller input and
is not inferred from H/S history.
The common-phase adapter now computes that coefficient from explicit inverse-S,
phase-shift, and frozen-phase-curvature inputs, and the combined test exercises
a nonzero scalar $L_2$.
The stage gate additionally requires an explicitly closed derivative provider,
separate L2 error and noise bounds, and positive budgets; failed evidence is
rejected before corrected-endpoint construction.
The corrected-endpoint entry point uses the same gate directly, so a caller
cannot compute an accepted-looking X stage and bypass the error budget.

The synthetic time-dependent-provider test now exercises the complete accepted
history path for scalar $S(t)>0$ and a compatible $H(t)$ at $h=0.2,0.1,0.05$:
accepted snapshots are folded through the common phase rule, positive metric
root, and physical-generator bridge.  The order-2 compatibility residuals were
0.048, 0.024, and 0.012, respectively, with finite anti-Hermitian and inverse
jet diagnostics; the observed factor of two is the expected first-order
signature of the cubic third-derivative stencil for this quartic synthetic
provider, not a production accuracy claim.  The same test now builds an
analytic true midpoint jet and compares the raw zero-stage and gated
corrected-endpoint defects against it: raw-to-exact errors are about
0.0270, 0.0276, 0.0279, while corrected-to-exact errors are
$1.46\times10^{-5}$, $3.76\times10^{-6}$, and $9.55\times10^{-7}$,
with a factor above 3 on each halving.  Thus this synthetic case demonstrates
that the nonzero common-phase stage can remove the dominant raw defect; it is
not yet an ABACUS SCF/provider or production accuracy claim.  This closes the
interface chain while keeping the provider and runtime integration explicitly
unimplemented.

A dense two-state version with a fixed non-diagonal basis rotation gives the
same result without reducing the bridge to a scalar: compatibility residuals
are 0.0549287, 0.0257905, and 0.0125156, while raw-to-exact errors are
0.0299153, 0.0306080, 0.0309477 and corrected-to-exact errors are
1.48106e-5, 3.8229e-6, 9.72618e-7.  This is a multi-state dense-kernel
consistency check only; it does not represent fractional occupations or an
SCF-generated H/S response.

`accepted_curvature_capture` now closes the real-TR type boundary needed by
ordinary Gamma/real HContainer paths: finite `HContainer<double>` spin and
overlap snapshots are converted to the complex history owner while preserving
atom-pair topology and layout ownership; the complex overload forwards directly
to the owner.  A three-node real snapshot test passes.  This is a type/layout
adapter only; it does not estimate SCF closure/noise and is not yet called by
the production propagator.

Independent read-only review found two important edge cases; both were reproduced
by failing tests and fixed. Topology matching now safely scans atom pairs instead
of calling find_pair with an index outside a smaller inventory (which exits the
process). The absolute-clock precision guard rejects old time1e12/dt.001 with a
.002 whole-step slip. Review-red log preserves both failures. Latest fresh
receipt: cpp-accepted-history-20261009/review-fixed/verification.json. Safe pair
matching is quadratic in pair count in this reference and needs profiling before
production use; no speed claim is made.

## Real-grid output-H probe regression (2026-10-23)

`MODULE_LCAO_gint_vl_real_test` links the production Gint implementation and
`OutputDensityHProbe`, without Gint or UnitCell mocks. The fixture uses two
synthetic s orbitals in one periodic cell and compares against a direct sum
over grid points and periodic images. That reference shares the public radial
tables and their prescribed interpolation, but does not use Gint's atom/grid
operators, matrix assembly, or transfer implementation.

All four tests pass both natively and with two MPI ranks. They cover linear
potential differences, preserved trial HR/potential/context, a zero-local-grid
rank that still owns distributed HR columns, accepted-only output, snapshot
consumption, restart append with one column header, and collective rejection
of rank-local stamps, acceptance flags and nonfinite potentials. A failed
rank-local capture invalidates the snapshot on every rank, so a caught failure
cannot be followed by record using a mixture of old and new same-key trials.
A fresh common capture is required before reuse; failure recovery is tested
explicitly.

The potentials are prescribed analytic functions, not a PBE density-to-potential
calculation. This does not validate material SCF closure, propagation/observable
non-interference, empty orbital shards, non-s orbitals, or memory-leak freedom.
Existing BigGrid static geometry owners can retain their final context; the
fixture does not claim that destruction releases those global caches.
No INPUT behavior changes are introduced by this regression target.

## Owned residual result (2026-10-28)

`OutputDensityHProbe::record_with_result` executes the same single independent
Gint integration and accepted TSV/reset transaction as `record`, then returns
a move-only `OutputDensityHResidual`. The result owns the real local DeltaHR
in Ry, together with step/iteration and global native NAO/R Frobenius norms.
Its Parallel_Orbitals layout owner is borrowed and must remain alive. The
existing void `record` delegates and discards this result; it does not integrate
twice or change production HR, potential, Gint binding or accepted history.

Disabled, unsupported and unaccepted queries return unavailable without
consuming a captured trial. Disabled direct construction follows the existing
unsupported-file convention; the production disabled path still does not
construct a probe. Failed collective preparation/integration/output does not
publish a result. Only successful output/reset publishes its independent owner.
The returned matrix survives subsequent captures, zero-difference integrations
and probe destruction. Explicit moves invalidate the moved-from availability.

The full real-grid suite now has seven passing GTests, natively and per rank
with two MPI ranks. New tests compare the returned matrix elementwise with the
independent periodic-grid reference, retain the imaginary part of a complex
trial in the reference norm, and exercise ownership, unavailable results and
rank-local failure/recovery. The zero-grid rank still participates in transfer.

This measured residual is neither a certified fixed-point error bound nor an
orthonormal-basis operator norm. It must not be assigned to `h_error_bound`
without additional justified evidence. The interface makes the independent
output-density matrix accessible to a future provider; no history gate is
bypassed and no material accuracy or nonlinear-SCF convergence is certified.
