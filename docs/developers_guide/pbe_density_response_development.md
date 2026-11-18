# Isolated PBE density-response development probe

This is an exploratory, fixed-cell/ion, nspin=1, NCPP, CPU double complex-PW,
gga_grad=0 interface. It has no INPUT switch, RT caller, or material acceptance.
The already selected backend must be builtin PBE; the probe never selects or
temporarily changes a functional.

`evaluate_pbe_hxc_response_fd` is a development oracle/temporary fallback,
not the final inexpensive response algorithm. It central-differences the
production `evaluate_pbe_hxc_snapshot` on independent `Charge` scratch objects.
The base, positive and negative snapshots account for three potential
evaluations. Signed directions with nonzero integral are retained unchanged;
the nonlinear core density is fixed, and Hartree keeps production's G=0 gauge.
All potentials are returned in Ry, with owned storage. No energy is published.

Input/scope validity is agreed over the pool before FFTs, epsilon is checked
for pool uniformity, and outputs are collectively checked for finiteness.
The borrowed PW FFT scratch is mutable: this interface is collective and not
reentrant/thread-safe. It does not mutate the candidate's rho/rhog/core,
saved/kinetic buffers, active Hartree energy, or XC runtime configuration.

## First engineering validation

An independent `/tmp/pbe-response-build` was configured from this worktree
with MPI enabled, Libxc disabled, and `BUILD_TESTING=ON`; the other worker's
build directory was not modified. The focused target is
`MODULE_ESTATE_density_potential_response`.

Both native and two-rank CTest entries passed (four focused tests each).
New XC, response and test translation units also passed `mpicxx -std=c++11
-fsyntax-only`; the ordinary focused executable used the project's GNU C++14
build setting. Numerical libraries and OpenMP used one thread in tests.

The real FFT fixture includes a signed nonzero-charge direction, analytic
Fourier Hartree values, fixed NLCC, cache/configuration noninterference,
owned lifetime, repeated calls, and collective invalid-input failures. For
the full `[-0.4,0.4]` density-perturbation interval, exact quadratic bounds on
the gradient norm prove that all builtin local/GGA cutoff branches remain
unchanged (480 active and 32 inactive GGA grid points). Adjacent central-
difference changes were `1.13922e-3`, `2.80916e-4`, `6.99878e-5`, consistent
with second-order epsilon error. An independent noncollinear signed Fourier
direction gave additivity error `1.88207e-11` at epsilon `1e-4`.

These observations support an oracle over this smooth branch region; an
epsilon plateau alone is not a proof of the exact derivative. Existing Libxc
fxc does not establish derivative consistency with builtin PBE's thresholds.

## Same-builtin analytic directional response

`evaluate_pbe_hxc_response` now evaluates the first response without perturbed
potential calls. It uses a private, first-order real dual of the actual
Slater/PW0/PBEx0/PBEc0 potential expressions, preserving the production
constants, including PW's rounded `a=0.031091`. It is intentionally a narrow
PBE probe, not a generic alternative XC architecture. The matching source
expressions live in `xc_lda_exch.cpp`, `xc_lda_corr.cpp`, `xc_gga_exch.cpp`, and
`xc_gga_corr.cpp`; independent production snapshot differences test the copy.

Let $n=\rho+\rho_{core}$, $g=G_h n$, and
$\delta g=G_h\delta\rho$. Core is fixed. The dual uses
$\delta|n|=\operatorname{sign}(n)\delta\rho$ for local scalar expressions,
while $g$ and $\delta g$ retain their signed-density convention. The response is

$$
\delta V_{xc}^{Ry}=2\delta v_{LDA}+2\delta v_1
-D_h\left[2\delta v_2 g+2v_2\delta g\right].
$$

The base-gradient construction follows production's operation order: separate
rho/core FFTs, followed by a reciprocal sum. All FFT buffers are independently
owned. Hartree uses the non-publishing `evaluate_hartree` on the signed
direction. Local/GGA branches match builtin PBE; exact density/gradient cutoff
boundaries are outside the analytic probe's scope and rejected collectively.
No density clipping, charge normalization, or Libxc backend change is made.
The new wrapper repeats the supported snapshot input checks rather than
editing the existing snapshot or evaluating an unnecessary primal potential.

The initial analytic focused executable had seven tests; native and two-rank
CTest entries passed. The three new XC/response/test TUs again passed C++11 syntax
checking; the runtime executable retains the project's GNU C++14 build setting.
Analytic XC versus independent production FD errors at epsilon
`0.1, 0.05, 0.025, 0.0125` were respectively
`9.32957e-5, 2.33079e-5, 5.82597e-6, 1.45643e-6` in global-grid L2 norm.
At epsilon `1e-4`, the error was `9.22737e-11`; spatially varying NLCC core
gave `9.69267e-11`, and the production negative-total-density extension gave
`8.46491e-11`. Analytic noncollinear-direction additivity error was
`1.48462e-16`. Independent Fourier Hartree and nonzero direction-charge
assertions also pass for the analytic entry.

Tests cover exact zero direction, fixed/spatial NLCC, signed base and direction,
scope/cutoff failures agreed over the pool, invalid low-level rho pointers,
configuration/energy/cache noninterference, repeated calls, and analytic owned
results outliving their inputs. This is evidence for the isolated density-to-
potential first response only. It does not validate C-to-rho/Gint integration,
the complete PT/CN propagator, moving S, multi-spin/hybrid response, or material
accuracy. No INPUT/runtime caller is added, so parameter documentation is
unchanged.

A final fail-closed review added an eighth test and intermediate finite gates.
Base/direction reciprocal arrays, gradients, sigma/delta-sigma, local response,
and directional flux are checked collectively before sending a known invalid
quantity into a subsequent FFT. This prevents a NaN gradient from silently
selecting an inactive GGA branch. Finite but extreme (`1e306`) input on one
pool rank is rejected collectively for both a direction and a base density.
The final native/every-rank MPI2 suite passed all eight tests, and the three
changed TUs again passed C++11 syntax checking. Smooth-domain numerical values
above remain unchanged. This hardening is separate from the retained seven-
test analytic snapshot and does not reinterpret finite overflow as a physical
instability.

## Second path derivative, without a Hessian tensor

The independent `codex/pbe-second-response-20261031` branch starts from the
retained first-response commit `5e0ecc90ca`. Its new
`evaluate_pbe_hxc_second_response` takes two signed local-grid directions:

$$
\rho(s)=\rho_0+s\rho_1+\tfrac12s^2\rho_2,
\qquad V_2=DV[\rho_2]+D^2V[\rho_1,\rho_1].
$$

The returned `first` and `second` are **actual derivatives**, not Taylor
coefficients. Primal V0 is omitted so the caller can reuse its independent
snapshot. The two charge-integral fields are the unchanged integrals of rho1
and rho2. The real parameter s has the caller's units: choosing Hartree atomic
time makes rho1/rho2 time derivatives per au/per au squared; this API performs
no fs or Ry-to-Hartree conversion. NLCC core remains fixed.

The four private potential expressions are now CPP-local scalar templates,
instantiated by the original first-order `Dual` or a separate `Jet2`. The
first-response path retains first-order arithmetic and does not compute any
second-order jet. Jet2 stores `(value, first, second)` with actual derivatives.
There is no global AD framework, perturbed-potential call in the analytic
implementation, or complete Hessian tensor.

With $g_i=G_h\rho_i$ (and core included only in $g_0$),

$$
\sigma_1=2g_0\cdot g_1,\qquad
\sigma_2=2|g_1|^2+2g_0\cdot g_2,
$$
$$
\delta^2 h^{Ry}=2\left(v_2''g_0+2v_2'g_1+v_2g_2\right),\qquad
V_{xc,2}^{Ry}=2v_{LDA}''+2v_1''-D_h\delta^2h^{Ry}.
$$

On a fixed-sign density branch, abs(n)' and abs(n)'' each receive sign(n0),
while gradient directions remain signed. Hartree's second response is just
Hartree(rho2), without a rho1-squared term. Pool finite gates cover both
reciprocal directions, all gradients, sigma2, both local/flux outputs and both
returned potentials. Supported backend/geometry/cutoff contracts are unchanged.

The focused suite now has 12 tests: all eight retained first-response tests
and four second-path tests passed natively and on both MPI ranks. The changed
XC/estate/test TUs passed C++11 syntax checking. The acceleration identity
`V2(u,v)-V2(u,0)=V1(v)` has global-grid L2 error `1.44631e-16`;
`V2(0,v)=V1(v)` and independent Fourier Hartree(rho2) also pass.

The two independent derivative oracles are:

1. Central difference of the already validated analytic first JVP at
   base plus/minus epsilon*rho1, with its direction held fixed, plus DV[rho2].
2. Direct production snapshot second difference on the curved density path
   rho0 plus/minus epsilon*rho1 plus epsilon squared*rho2/2.

For epsilon `0.1, 0.05, 0.025, 0.0125`, oracle-1 errors were
`1.26379e-4, 3.15662e-5, 7.88977e-6, 1.97233e-6`; oracle-2 errors were
`2.25398e-4, 5.63093e-5, 1.40748e-5, 3.51856e-6`. Both show the expected
epsilon-squared regime. Fine oracle-1 error is `1.26378e-10` at epsilon
`1e-4`; direct production second-difference error is `2.38054e-8` at epsilon
`0.001`, where second-difference cancellation is stronger. Curvature-only
rho2=0, spatial core, fixed negative sign and noncollinear mixed directions
are also checked. The mixed-direction oracle error is `9.68084e-11`, and the
negative-base first-JVP-difference oracle error is `1.52572e-10`.

For the curved path, sigma(s) is quartic. Tests therefore bound the whole
interval using gradient-norm triangle envelopes and the quadratic density
spread; they do not reuse the earlier linear-path vertex argument. The native
512-point fixture preserves 480 active/32 inactive points in the main scan,
and 504/8 for the spatial-core cases. Signed nonzero integrals, zero directions,
owned lifetime, repeated calls, original caches/configuration/energy,
single-rank invalid rho2 and overflowing sigma2 rejection are covered.

This is an isolated **full nonlinear directional density-to-potential jet**;
its second response no longer drops the density-Hessian term under a weak-field
assumption. It is not yet the complete C-to-rho/Gint/time-dependent propagator,
does not add INPUT/runtime/material activation, and does not establish a
material time-step accuracy result.

The staged governance check reports one non-blocking header-dependency warning:
the added `<utility>` is required by the new public `std::pair` return type and
is intentionally explicit instead of relying on an unrelated transitive include.

## Frozen Gram-tangent Cayley leaf (2026-10-31)

The separate `gram_tangent_cayley_step` primitive prepares a later physical
midpoint solver; it does not replace the existing CN/defect algorithm. Its
inputs are physical Euclidean-frame matrices, with full-rank but unnormalized
midpoint Q and Gram-tangent velocity V. It checks the original tangent residual,
then forms G=Q^dagger Q, Z=Q G^(-1/2), E=V G^(-1/2), B=Z^dagger E and
Y=E-ZB/2. The anti-Hermitian X=YZ^dagger-ZY^dagger retains occupied-space skew
motion and is checked against XQ=V. Whitening is for these factors only; no
potential/density is evaluated on Z, no V projection is applied, and no endpoint
Lowdin normalization is performed. The Cayley exponent is hX, rather than h^3 X.

The low-rank solve shares the old Woodbury arithmetic without changing the old
operation order, default settings or counters. Independent RHS count is allowed,
including linearly dependent columns and more RHS than basis functions. A known
anti-Hermitian dense-generator oracle checks the full-occupied/nonhorizontal,
nonidentity-Gram and partial-occupied cases; a one-dimensional analytic phase
checks h versus h^3. Zero V still passes all input/control/full-rank gates.

The frozen MPI adapter receives already evaluated Q and V on every rank; it
never invokes a density or PBE callback from its root-only solve. It agrees
metadata and the caller-owned nonnegative call index before redistribution,
checks active local finite data/storage collectively, gathers at actual BLACS
(0,0), checks global tangency, and broadcasts any mathematical failure before
scatter. Agreement of the call index does not prove physical k-point identity.
It handles one frozen call at a time with RHS count equal to occupied count,
without storing propagation history or claiming joint nonlinear closure.

Fresh focused checks pass: dense 32 tests (27 old plus 5 new), adapter native
15 (11 old plus 4 new), and both ranks of MPI2 pass all 15. The new MPI tests
cover 2x1 row and 1x2 column layouts with reversed root ownership, globally
valid tangency whose individual row fragments are non-tangent, non-I Gram,
coarse h, sequential tags, single-rank invalid data/controls/tag mismatch,
assembled non-tangency/singular Gram, failure-then-recovery, and empty row/column
shards. Four changed implementation/test translation units also compile into
objects with explicit C++11. Focused runtime binaries use the existing CMake
GNU++14 configuration. No INPUT, runtime caller, material run or scientific
accuracy acceptance is introduced by this engineering leaf.

## Pure PT affine-action derivatives (2026-10-31)

The new `pt_affine_rhs`, `pt_affine_first`, and `pt_affine_second` leaves accept
already evaluated raw generator actions. They implement pure equal-occupation
PT geometry in a fixed S=I/common physical frame, with the original full-rank,
unnormalized Q. For Q(s)=Q+sV, callers supply actual derivatives
A0=F0Q, A1=F1Q+F0V, and A2=F2Q+2F1V. They must not supply Taylor half-coefficients
or include a Q-acceleration in this straight path. Unrequested derivatives are
empty and must not be interpreted as computed zero values.

One Cholesky factorization of G0=Q^dagger Q supports the ordered small solves:
G0K0=M0, G0K1=M1-G1K0, G0K2=M2-2G1K1-G2K0. The API returns
f0=A0-QK0, f1=A1-VK0-QK1, and f2=A2-2VK1-QK2, without an explicit inverse,
normalization or derivative repair. LAPACK zpocon provides an estimated
reciprocal 1-norm condition number; the minimum-rcond control defines a
supported domain and is not a minimum-eigenvalue claim. Original action
compatibility, fresh solve residuals and full complex horizontal derivative
identities are independently checked, with finite numerator/scale gates.

Eight focused tests pass natively and in two independently launched process
copies; the latter does not claim collective MPI behavior for this pure module.
The two implementation/test translation units also compile as C++11 objects.
A complex nonidentity-Gram, noncommuting dense-generator oracle uses an
independent 2x2 adjugate projector. Its central-difference errors decrease by
about four per halved epsilon: first errors 4.90771e-5 to 7.66873e-7 and second
errors 4.62305e-5 to 7.22401e-7 over epsilon .02 to .0025. A nonlinear generator
with an explicit t*density coupling separately constructs a=f_t+f_q f,
b=f_tt+2f_tq f+f_qq[f,f], Ja=f_q a and D=Ja/12-b/24. Its independent value-only
FD D errors are 3.35315e-7, 8.38293e-8, 2.09582e-8. D is Gram tangent
(residual 9.96523e-18) but not horizontal (norm(Q^dagger D)=.0393022); it is not
projected again. Full occupation, occupied-unitary covariance, owned lifetime,
zero response, positive-definite ill-conditioned Gram, invalid controls/shapes
and finite-input overflow are covered.

Missing cross terms and a Taylor-half error are rejected for the chosen test
fixture. A deliberately erroneous A2+.7A0 remains action-compatible and passes
all geometry gates, yet changes f2 by .7f0. This negative control documents why
geometry checks cannot prove the provenance of supplied physical derivatives;
an independent straight-path oracle remains necessary. No INPUT/runtime caller,
real B/finite-A phase assembly, material run or propagated accuracy claim is
introduced in this packet.

The new header's explicit standard includes are required by its public API:
`<array>` owns fixed-size report metrics, `<complex>` defines matrix elements,
and `<vector>` owns returned arrays. Forward declaring these standard-library
types would be inappropriate; the three governance dependency warnings are
reviewed and intentional.

## Native candidate B/S and actual cached-field provenance (2026-10-31)

`candidate_bs_native_jet` is a local native-R assembler accepting the original
unfolded HR/SR, field-free D_j, and PBE Hxc response blocks. For a caller-established
reference HR/rho pair, it forms B0=.5*(Href_Ry+deltaHxc0_Ry)+(E-Eref_actual).D,
B1=.5*Hxc1_Ry+Edot.D and B2=.5*Hxc2_Ry+Eddot.D. It reuses the complete block/phase
product-rule fold, with A_dot=-E, and the fixed native overlap fold through S'''.
Both double and complex HR/S/D are supported with the actual double PBE response
block type. Full unmerged R topology, layout identity, finite values and extents
are checked; gamma-only merged maps are rejected. Ry-to-Ha conversion is
explicit and independently tested; the units of supplied arrays remain a
caller provenance contract. Outputs own local values and
retain actual candidate t/A/E and native layout/borrowed owner metadata.

The separate `finish_candidate_physical_generator` only accepts explicit global
column-major gathered vectors, then uses the existing metric-root and physical
generator jets. It does not infer that square local buffers are global; the
future collective orchestrator must establish that boundary. The fixed-time
response separately folds deltaB=.5*Fold_A(deltaHxc_Ry) and returns
`deltaF=-i*U*deltaB*U`, after baseline root/inverse/SPD/finite and symmetry checks.
It retains the true baseline F0 including Rdot*U rather than clearing R1 or
mistaking a clock derivative for a fixed-time density direction. PT action
assembly still supplies F0*a+deltaF*Q; no D projection or propagation is added.

A narrow const TD_pot_hybrid observer reports the Hartree field actually used
for its successfully built and consumed HR_fixed (cached Et/2, where the
production Et=2*E_Ha), its generation and cache/HR owners.
It does not read current global E or current Et. It invalidates before cache
rebuild/replacement and before consuming/add; only successful supported work
restores validity. Unsupported subchains, interrupted work and counter overflow
make the observer unavailable without changing the established production HR
path. HamiltLCAO forwards through its existing bound-chain identity gate.

This does not manufacture proof that Href came from rho_ref. The future real
caller must synchronously freeze and check input charge/potential, fresh-build
production HR, and capture HR/S/D plus the actual observer stamp. A raw pointer
or matching tag cannot replace that producer protocol. The assembler checks the
observed stamp's availability/nonzero generation/non-null cache and its captured
source-HR pointer; it does not authenticate forged stamps or prove a stale
reference pair's physical provenance.

Five new pure native/dense tests pass: independent explicit-exponential primal
B/S and 2x2 closed-form physical-generator differences, general lattice with
lat0=2.7, all field directions, complex noncommuting/nonidentity matrices,
production double block type, both native layouts, fixed-time baseline-relative
FD, exact mixed block/phase term, wrong reference E/units/time-layer rejection,
owner/topology/cache/finite gates and input noninterference. They are algebra
fixtures, not real PBE-source or material accuracy acceptance. B1's five-point
FD error decreases from about7.2e-9 to2.8e-11 as epsilon .02 becomes .005;
B2/S''' and F1/F2 central differences show epsilon-squared convergence. The
initial central B1 oracle had an overly small guessed truncation constant;
using its already available plus/minus2epsilon values removes that leading
oracle error, without loosening any production or existing test gate.

The actual position-integral/cache suite retains its four old tests plus one
new cache lifecycle test; all five pass natively and on both MPI ranks. It checks
changed live E with cached reuse, successful generation increment, replacement
invalidation and recovery. Five changed implementation/test TUs compile into
C++11 objects, including HamiltLCAO's forwarding method. Focused runtime binaries
use the existing GNU++14 CMake setup. The real position table still has measured
compatibility residuals 9.49510e-11/9.31558e-11 Ha (see frozen logs for exact
values), with relative ratios around1.4e-6 at field0.016 V/angstrom; these are
measured error budgets, not exact-zero evidence. No compatibility projection,
material INPUT, ESolver runtime or scientific production run is introduced.

New public header dependencies are intentional: the native frame and returned
dense packet own Matrix3/Vector3 and metric/generator values; array, complex,
vector and size_t appear in public declarations. HamiltLCAO uses only a forward
declaration for the cache snapshot, while TD_pot_hybrid explicitly includes
cstddef for the published generation type. No new global workflow control or
hidden runtime switch is introduced.

## Current-value bootstrap without artificial Hamiltonian jets (2026-10-31)

The separate `candidate_bs_native_value` requests only the actual Hxc value
change and returns owned B0 plus the actual clock S0..3. It has no Hxc1/Hxc2
parameters. Shared private block assembly requests only order0; higher blocks
remain absent and are never handed to a higher-order fold. A private complete
A-phase map and the production primal k/A fold give B0 without reading any
global field. The original full-jet API still requires actual Hxc1/Hxc2.

`candidate_physical_value` reuses an already computed MetricRootJet and directly
forms F0=-iU0B0U0+R1U0. It returns only F0 and true inverse-root derivatives
U0..2 needed for C1=U1Q+U0f0 and C2=U2Q+2U1f0 on the affine Q(s)=Q+s f0 path.
R0/R1/R2/U0 are checked, while R3 is neither requested nor certified. Zeroth
compatibility uses Sdot=R0R1+R1R0 and i(B0^dagger-B0); finite scaled residual,
SPD/inverse and F0 anti-Hermitian gates remain explicit. No false B1/B2 is
created merely to obtain F0, and source/physical-time provenance remains the
same real-caller contract as the full packet.

A review found that the legacy primal fold calls add_to_matrix even for
zero-volume atom pairs, allowing null-pointer arithmetic. This packet leaves
the global legacy function unchanged. Its private primal/overlap geometry
route returns immediately for a completely empty local extent and uses a
private nonempty-pair view for mixed maps before invoking production folding.
No dummy HR pointer, source mutation, or artificial B derivatives are used.

The focused suite passes all 11 tests (five retained full-packet tests plus six
value/empty/bootstrap tests); both changed implementation/test TUs compile as
C++11 objects. B0 agrees element-for-element with the full packet for real
and complex native maps in both layouts; F0 is compared exactly for the
complex column-major fixture. Tests remove Hxc1/Hxc2, clear or poison R3,
check output ownership and consumed-input failures, and exercise true NULL
0xN/Nx0 storage plus mixed zero/nonzero pairs. A value-only actual-clock path
rebuilds just Hxc0 at plus/minus epsilon and agrees with an independent primal;
its F1/F2 difference errors decrease by four per halved epsilon, reaching
7.89489e-7/9.67992e-7 at epsilon .005. The test never supplies higher Hxc blocks
to the value entry. No CMake, INPUT, runtime or material activation is changed.

The follow-up fixed-time direction leaf now also calls the same private primal
fold, with the Ry-to-Ha factor .5 unchanged. It no longer computes unrequested higher-order fixed-phase derivatives
merely to obtain a value. The full focused suite passes 12 tests (all prior 11 retained plus one
fixed-time empty/mixed-pair regression); both changed TUs compile as C++11
objects. Tests cover NULL 0xN/Nx0 inputs and mixed zero/nonzero pairs in both
layouts, independent explicit-exponential/raw-Hxc values, invariance under
changed clock E/Edot/Eddot at fixed A, rejection of an active NaN and source
noninterference. The prior nonzero-Rdot baseline JVP test still passes. The
44e91 value packet and its receipt remain intact; this separate increment
closes the previously recorded sibling limitation without changing global
folding code, public interfaces, CMake, INPUT or runtime activation.

## Joint all-k implicit midpoint numerical driver (2026-10-31)

The new opt-in `solve_all_k_pt_midpoint` leaf solves one joint endpoint problem
with fixed accepted left blocks, raw arithmetic midpoint (left+Y)/2 and ragged
positive occupied counts. Every valid, rejected and fresh trial calls the same
stage provider on all participating grid ranks. Only the pure hX Cayley and
real AA-II algebra run on BLACS(0,0); map/proposal blocks are then replicated.
No PBE callback is nested inside root-only work. Provider physical sources,
frame, modified-field policy and h must stay fixed/deterministic within a solve.
The driver checks explicit metadata, accepted-left replicas and full rank before
the first provider call, then checks returned velocity shapes/finite replicas
before owner math. Known provider failure returns after its own collectives;
arbitrary backend exceptions amid collectives have no recovery guarantee.

A single real flattened history covers all k and columns without occupation or
k weights. Thin real SVD uses the existing audited AA-II formula, with rank,
coefficient-L1 and step guards; rejected AA resets history and falls back to
bounded damped Picard/backtracking. All decisions are broadcast. This is a new
leaf and additive build registration, with no changed legacy call/default.

A small mixed update is not sufficient for success. A fresh all-rank stage is
evaluated at the returned candidate's OWN midpoint. The sole inner convergence
criterion is ORIGINAL endpoint-left-h*Vfresh, both joint and max-per-k scales.
Map residuals and Gram changes from the accepted left remain reported
diagnostics and do not veto endpoint acceptance. The raw fresh V is used in the
equation check rather than its approximate X*mid factor action. Absolute and
scaled endpoint residuals are returned, not mislabeled velocity errors. Only a
successful solve returns owned endpoint/report; no
Psi/Charge/accepted-history state is published. Failure reports do not return
through exceptions; diagnostic callers must retain their own stage/cost trace.

Seven focused tests pass natively and on both MPI ranks, with reversed owner
and both row/column grids. A coupled two-k density model uses a nontrivial
observable, raw complex offdiagonal non-I Gram and ragged m=(2,1). Its reference
is an independent 18-real-variable Newton solve of the ORIGINAL midpoint
equation, using central real Jacobians and dgesv from the accepted left; it
never calls the production driver, Cayley or AA and never seeds from their
solution. The new endpoint differs by4.46083e-15 and has direct original
residual4.47276e-15, with22 all-rank stage calls. Two-way cross-feedback and a
removed-feedback reference ensure the joint model is not separable. A second
multioccupied occupied-skew case exercises both low-rank and dense Cayley,
with independent endpoint CN and external nonorthogonal R/U conversions.
Picard solves the same joint problem; a zero velocity still needs a fresh call.

Inputs/ragged dimensions/settings/accepted replicas are rejected before the
provider; shape, non-root NaN and velocity replica failures hit their intended
gates. Failed/exhausted calls leave caller sentinels and accepted inputs intact,
and a following valid call recovers. Every tested callback candidate, including
rejected/fresh/failed ones, is logged with rank/call and complete complex values.
The fresh-change provider is an intentionally invalid nondeterministic negative
control. A separate deterministic eta=4e-13 approximate-tangent control passes
the primitive's configured input/action tolerances but has X=0, map=0 and
Gram=0; its direct original equation residual4e-13 correctly prevents acceptance.
This documents why map/factor gates cannot replace the stricter original gate.

The prior kernel32 native tests and parallel18 native/MPI2 tests also pass; both new TUs
compile into explicit C++11 objects, while focused runtime binaries use the
existing GNU++14 CMake setup. This is numerical-driver/collective evidence,
not integration of the real all-k stage, INPUT/runtime enablement, material
accuracy, stability/order or speed acceptance. No early fine-step startup or
cross-electronic-step curvature history is introduced; AA history is local to
one nonlinear solve and is not time-history data.

The new public header explicitly includes the existing Cayley/AA controls and
standard complex/function/vector types required by its public declarations;
these dependency warnings are intentional, with no new global control state.

Final trace verification uses single-write stderr records: mpi_test_main
suppresses non-world-root C++ cout, so the earlier cout snapshot retained only
rank0 raw records despite both ranks passing. After changing only the test
logger and rebuilding, native and MPI2 tests and both C++11 objects passed
again. Independent parsing finds18 cases/222 provider events per rank,444 in
MPI2 total, contiguous call indices, and exact equality of every submitted
raw candidate between rank0 and rank1. Earlier cout-only snapshots remain
separate; they are not relabeled as complete per-rank trace evidence.

## Shared native assembly for a joint-k candidate

The vector-frame overloads of `candidate_bs_native_value` and
`candidate_bs_native_jet` assemble the common real-space blocks once and fold
them independently at every requested k. Frames must be nonempty and differ
only in `k_direct`; lattice, time, field jets and local layout must agree
exactly. The scalar overloads retain the same interface and share the folding
implementation. Both real and complex native blocks retain their existing
support, including zero-volume local partitions.

The all-k candidate stage uses these overloads for its source, primal and clock
groups. It still evaluates the complete joint candidate density, PBE responses,
H/S jets and all original consistency/tangency gates. No k point is removed,
no response order is omitted and no INPUT behavior changes. The assembled
blocks are local temporaries destroyed on return; every folded result owns its
matrices. There is no reuse across candidates, SCF iterations or time steps.

Focused tests compare both layouts and native types against the scalar APIs
and independent primal Fourier sums, reject mixed frames and invalid sources,
and check source noninterference and result ownership. Whole-program accuracy
and speed remain separate material checks; these API contracts do not validate
a predicted compensation term or broaden the stage's supported physical domain.

## Primal density reuse within one candidate

The finite-A primal overload can return its raw real density before policy
normalization. `CandidatePrimalDensityView` borrows that buffer and its matching
primal owner only while the grid and basis remain unchanged in the same stage.
The density-jet overload accepts an explicit first- or second-derivative order;
the original API still requests the complete second jet without reuse.

Reuse requires the same grid/PW ownership, a raw buffer consistent with the
primal normalized density, and exactly equal finite DMR on every rank. Exact
element comparisons cover squared-norm underflow. A missing or invalid hint on
any rank makes all ranks use ordinary Gint. No borrowed pointer is retained and
the result owns an independent Charge and DMR. This is not a cross-stage cache.

First-order requests retain the same rho0/rho1 operations, omit the unused
second DMR folds and Gint, and return empty second derivatives. The complete
candidate stage reuses its primal for both clock and fixed-time responses; only
the clock requires second derivatives. Four density integrations replace seven
without changing the full candidate equation, occupations or acceptance gates.

## Geometric split inverse proposal

`FrozenGapPreconditioner::apply_geometry_split` is an explicit alternative to
the existing spectral inverse. Let `G=left^dag left`, `Z=left G^(-1/2)`,
`P=Z Z^dag`, and `w=residual G^(-1/2)`. The proposal is
`[P w + (I-P) B_gap (I-P) w] G^(1/2)`, where `B_gap` acts in whitened coordinates.
The occupied part is unchanged; only the transverse part receives spectral
gap filtering. This is consistent with the identity residual-Jacobian block
on occupied directions at a frozen stationary PT subspace. Away from that
case it remains an approximate inverse, not a full density-response Jacobian.
The PT runtime selects this split proposal; the original `apply` remains
available for controlled comparisons.
No physical velocity, accepted state, timestep or convergence criterion is
changed by constructing either inverse.

## Frozen-source PT model kernel

`evaluate_frozen_pt_model` evaluates the candidate-dependent PT geometry for a
frozen physical generator and its two explicit clock derivatives. It retains
the full-rank candidate Gram rather than assuming orthonormal columns. With
`a=f_t+f_Q f`, `b=f_tt+2 f_tQ f+f_QQ[f,f]`, and `Ja=f_Q a`, the frozen defect is
`D_L=Ja/12-b/24`; a supplied skew generator contributes `KQ` to the defect.
The returned modified vector field is `f-h^2(D_L+KQ)`, with h in atomic units.

`frozen_pt_remainder_generator` constructs a skew representation of a supplied
Gram-tangent remainder. Its internal inverse Gram square root changes only
the representation, never the candidate state. It rejects nontangent and
rank-deficient input instead of projecting or regularizing it. Both functions
own their outputs and have no density, MPI, history or acceptance state.
Runtime selection, fresh complete-stage checks and accepted-only calibration
remain the caller's responsibility; this kernel does not enable a model path.

The focused tests use an independent complex 2x2 adjugate projector and real
finite differences to check both explicit clock derivatives at nonidentity
Gram. They also check the skew action on one and multiple occupied columns,
step-squared scaling, input ownership, and rejection of invalid data. These
tests establish the local mathematical API, not material or timing acceptance.

## Audited-model runtime settings

`PtCompensationRuntimeSettings::evaluation` explicitly selects the original
complete stage or the frozen-source model; `Full` remains the default. The model
keeps L/Ldot/Lddot only across SCF iterations of the same electronic interval.
Its initial K comes from the previous same-step trial or the last committed
bundle. At a new interval the field-driven source is folded again; a replaced
Gint owner is rebound using the existing capture protocol.

The model solves the same midpoint equation with fresh original-equation
convergence and map/Gram diagnostics. A fresh complete stage measures
`h^3 ||D_full+(f_model-f_full)/h^2-D_L-KQ||/max(1,||Q||)` at its current midpoint.
Both per-k and concatenated all-k differences must satisfy the explicit model
stage tolerance. Calibration reuses the existing real SVD AA backend, with
bounded updates and separate counts. These local differences are neither the
inner equation residual nor a global physical-error bound.

Every converged outer SCF candidate gets another fresh complete-stage check
before its ordinary output-H closure and commit ticket. A failed check retries
only within the existing outer budget; exhaustion cannot publish an accepted
endpoint. The measured K stays in the pending bundle until the original final
nonallocating accepted-state swap, so rejected trials never seed a later step.
No cross-step source cache or separate mutable accepted-anchor container exists.
The report distinguishes model provider calls, complete-stage evaluations,
calibration updates, and the last full-check residual. Its inner report belongs
to the final midpoint solve; provider/full-stage counts cover the whole captured
SCF iteration. Clock diagnostics describe the selected provider; complete-stage
checks retain their own physical gates and evaluation count.

The exploratory runtime is selected with `td_pt_compensation=True` and
`td_pt_evaluation=full|model` (default full). `td_pt_model_thr` (default 1e-9)
sets the local complete-stage difference gate; `td_pt_model_nmax` (default 20)
bounds calibration updates independently of the inner midpoint and outer SCF
budgets. Nondefault model controls require explicit model selection. No
environment variable selects or tunes this source implementation. The caller
prints the selected mode, complete-stage count, calibration work, seed step and
fresh-check residual alongside its original midpoint diagnostics. Whole-program
observable accuracy, stability and cost still require matched material runs.

## First endpoint-density predictor in LCAO TDDFT

The default-off `td_endpoint_predictor` option overrides the existing virtual
`density_stage` only in the LCAO TDDFT subclass. On electronic steps after GS0,
its first SCF trial returns `predictor`: the common stage handler uses the full
computed endpoint density to update the potential, skips density mixing, and
forces a corrector trial before checking convergence. Subsequent trials keep
the ordinary mixing and all existing PT acceptance gates. This is the same
stage mechanism already used by PW TDDFT; the common KS implementation and PW
behavior are unchanged.

The option is available equally to original propagation, Full and AuditedModel
within its explicit PBE/sHG support domain. It has no environment-variable
control, new history buffer or startup compensation extrapolation. At least two
SCF iterations must be available. `running_md.log` marks each selected first
trial; its inherited drho value is not a newly measured convergence residual,
and that trial is never accepted as converged. Accuracy/cost comparisons must
use the same option for both the raw and compensated trajectories.

## Explicit FFT two-center grid convergence

`lcao_fft_dr` controls the target FFT two-center radial spacing in Bohr. Its
default of 0.02 retains the historical grid: `floor(rcut_max/0.01)+1` points
on `[0, 2*rcut_max]`. Explicit 0.01 gives the previously explored finer mesh
without changing the default or any propagation/physical acceptance tolerance.
The existing `lcao_dr` still controls the legacy Simpson and position-operator
tables; the two settings are independent. The FFT setting is passed through
basis initialization, with no per-step update or retained compensation history.

Refinement changes overlap, kinetic and projector tables together and therefore
requires matching raw/Full/Model controls at the same grid. It does not impose
the continuous metric/connection identity on independently tabulated operators.
A successful refined-grid trajectory is numerical-convergence evidence, not an
algebraic repair of that identity. Check the actual fixed-time compatibility,
source-clock, SCF, endpoint and fresh model gates at every accepted step.

## Absolute occupied-orbital orthogonality diagnostic

The PT runtime reports `orth_measured`, `orth_diag_max`, `orth_offdiag_max`, and
`orth_frob_max`. These measure the actual selected coefficient columns against
the actual right-time overlap: `G = Cright^dag S(Aright) Cright`. The three
numbers are the maximum diagonal error `abs(Gii-1)`, maximum off-diagonal
element `abs(Gij)`, and maximum Frobenius norm `norm(G-I)`, respectively, over
all k blocks. The seed is measured against its own physical overlap as well.
The existing `gram` field continues to mean the scaled change from the previous
endpoint Gram. None of these diagnostics applies Lowdin or an acceptance gate.

The runtime measures G directly with BLAS after converting the returned
Euclidean endpoint back to physical coefficients. It reuses the owned overlap
already folded for that endpoint metric; it does not substitute the midpoint
overlap or infer absolute orthogonality from successive Gram differences.

For the implicit midpoint equation `Y-L=h V(M)`, `M=(Y+L)/2`, a Gram-tangent
velocity satisfies `M^dag V+V^dag M=0`. Consequently,
`Y^dag Y-L^dag L=h(M^dag V+V^dag M)=0`: an orthonormal seed remains orthonormal
for an exact solve. A nonidentity seed Gram is preserved rather than repaired.
With endpoint residual `r=Y-L-h V`, the exact defect identity is
`Gright-Gleft=h(M^dag V+V^dag M)+M^dag r+r^dag M`. Actual absolute diagnostics
are therefore needed when interpreting finite-tolerance trajectories.

### Single-stage correction

With `td_pt_evaluation=single_stage`, the first trial in each electronic
interval solves the uncompensated PT midpoint equation with the current PBE
density. At the resulting midpoint $M_p$, the full stage supplies its defect
$D_p$ and physical skew generator $L_p$. Let $D_s(M)$ denote the PT defect
calculated using the constant generator $L_p$ and candidate $M$. The existing
Gram-tangent construction gives a skew matrix $K$ satisfying
$K M_p=D_p-D_s(M_p)$ for each k point.

The corrector solves $Y-Q_n=h[f(M)-h^2(D_s(M)+KM)]$ with
$M=(Q_n+Y)/2$. Each evaluation rebuilds the joint PBE density and primal $f(M)$.
The static term retains the dependence of the fast occupied-to-empty rotations
on the current midpoint. Only the remainder uses the action calibrated at the
predictor. The constant source and remainder stay with this electronic interval
through outer SCF iterations and are discarded at commit. The final residual
measures the corrector equation at the returned midpoint. The first trial logs
the predictor evaluation count and one full stage. Later trials log zero for
both. The actual endpoint density and output-H closure still decide outer
acceptance.

### Interaction-picture orbital step

`InteractionPictureStep` evolves the occupied columns in the coordinates
$Q=S^{1/2}C$. Given the native equation $iS\dot C=BC$, its Hermitian
Hamiltonian in Hartree is

$$
H_Q=S^{-1/2}BS^{-1/2}+i(\partial_t S^{1/2})S^{-1/2}.
$$

`prepare_all_k_orbital_hamiltonian` computes this matrix for every k from
one joint trial density and the field at the requested time. Repeated calls
reuse the metric factors at that time and rebuild the PBE potential. The
reference and the underlying grid/layout must outlive the callable. The source
retains the existing all-k PBE occupation and layout requirements.

The step diagonalizes a Hermitian reference, evolves its free phase exactly
after trace removal, and integrates the interpolated difference in its
interaction picture using energy-gap-dependent weights. A unitary Cayley
update applies the integrated difference. `apply` takes a fresh right
Hamiltonian on each trial and leaves the accepted input matrices untouched.
Cubic interpolation uses the two previous accepted times, the left endpoint
and the trial right endpoint. A self-consistent auxiliary half-step supplies
the midpoint for a quadratic first interval. The second interval uses three
consecutive endpoint times. The standalone kernel also supports reuse of one
spectral reference across a bounded number of equal steps in a common frame.
Select the orbital method with `td_pt_compensation=true` and
`td_pt_evaluation=interaction_picture`. The arrival uses the accepted native
left orbitals at every outer SCF trial. Its initial right Hamiltonian comes
from the current input density. On density convergence, the existing output-H
probe supplies the measured potential difference. The driver folds the output
Hamiltonian at the same right field and reapplies the orbital step. The output
map must reproduce the published state within `td_pt_inner_thr` per k and
jointly. Only the final store commit makes this measured Hamiltonian available
to the next step. The startup uses the frozen RT occupations on the accepted
GS orbitals. Retry state owns only dense matrices, so a Gint rebuild can
replace the old grid. The spectral basis is refreshed for each startup
stencil and every four cubic steps. In the diagnostic record,
`orbital_left_sources` counts the accepted times available at the start,
`orbital_reference_step` identifies the spectral reference, and
`orbital_output_checked` identifies measured output-density equation errors.

`InteractionPictureCoupledStep` provides a time-local alternative for numerical
tests. A single reference diagonalization serves both the midpoint and the
endpoint. Both maps integrate the quadratic interpolant through the accepted
left, trial midpoint and trial endpoint Hamiltonians, starting from the same
left orbitals. Their limits of integration are $h/2$ and $h$. Self-consistency
requires testing both mapped states against the states used to construct their
PBE Hamiltonians. Select the time-local scheme with
`td_pt_evaluation=interaction_lobatto` and `td_pt_compensation=true`.
Each outer trial evaluates the joint midpoint PBE potential once. The first
midpoint guess uses the accepted left source; a retry takes the previous
same-interval midpoint map. Before commit, the measured output-density
Hamiltonian must reproduce both the midpoint used to build its PBE source
and the published right orbitals. The log records both maximum per-k and
joint residuals. Only the closed right source enters the next interval.
Each interval uses its measured left Hamiltonian as the spectral reference.
The midpoint, endpoint and all SCF retries within the interval share this
diagonalization. Reusing a spectral reference across intervals in the coupled
scheme introduced a periodic current error in a frozen-density sHG replay.

With `td_pt_evaluation=interaction_lobatto_predict` and
`td_endpoint_predictor=true`, the first interval uses the ordinary coupled
startup. Each later interval uses up to four consecutive accepted orbital
Hamiltonians to predict its first midpoint and endpoint sources. Both
trial orbital blocks are propagated from the same accepted left state.
The predicted endpoint seeds the unmixed density update and cannot be
accepted. The next trial evaluates the real midpoint PBE potential and
the real endpoint potential. The usual density, output-H and two orbital
residual checks govern acceptance. The record `orbital_predictor_nodes`
counts history sources used only on the first trial; rejected trials
cannot enter the history.

In this scheme the moving-frame Hamiltonian is projected to its Hermitian
part after the generator compatibility checks. The same relative Frobenius
tolerance limits the skew before projection. The log records the largest
$h\,\|H-H^\dagger\|_F/2$ among sources projected in the current trial.
