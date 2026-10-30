# Actual-map coupled compensation reference

2026-10-09. Exploratory CPU/global-dense kernel, not a production runtime option.
No INPUT, physical SCF driver, or accepted history mutation. An explicit-input
MPI bridge was added on 2026-10-23; it does not select a material provider.

## What this adapter preserves

`actual_map_defect_step` accepts explicit root/inverse pairs at left, right,
and stage, the existing coefficient-space stage generator $L_{C,s}$, equal
packed orthonormal left columns $Q_-$, and the physical raw-map cubic defect K.
Generator and defect may be non-anti-Hermitian; they are never silently repaired.
Their stage/time/physical compatibility remains the caller's responsibility.
This is distinct from the anti-Hermitian orthonormal reference kernel.

The zero-defect map is exactly

$$Q_+=\mathcal N\!\left(R_+\operatorname{Cayley}(hL_{C,s})R_-^{-1}Q_-\right),$$

where $\mathcal N(C)=C(C^\dagger C)^{-1/2}$ uses the existing equal-weight
occupied Lowdin routine. It is not replaced by an orthonormal Cayley solve.
An exactly zero K returns this raw endpoint directly, after all input, frame,
linear-solve and endpoint-Gram checks; it performs no X iteration or small
factorization. No magnitude threshold replaces a nonzero K with zero. This
matters when $Q_-+Q_+$ is singular: the uncorrected map can still exist even
though no arithmetic-midpoint correction frame exists. Nonzero K retains
the midpoint-rank and corrected-endpoint closure requirements below.
At every inner iteration, normalize the corrected-candidate midpoint to $Q_s$,
then form $Y=-(I-Q_sQ_s^\dagger)KQ_s$ and
$X=YQ_s^\dagger-Q_sY^\dagger$. The actual injection is

$$Q_+=\mathcal N\!\left(R_+\operatorname{Cayley}
 (hL_{C,s}+h^3R_s^{-1}XR_s)R_-^{-1}Q_-\right).$$

X is recomputed from the current candidate, never accumulated into history or
the next timestep. The returned endpoint must pass a separately recomputed X
and propagation, endpoint Gram, and linear CN backward residual gate. A failed
call throws before returning an accepted state and does not mutate inputs.

Root pairs are independently checked for shapes/finiteness, Hermiticity,
positive definiteness (three LAPACK Cholesky checks), and both inverse products.
This does not prove that a caller supplied the physically correct endpoints.
Units for h, L, K and supplied frames must be consistent: $hL$ and $h^3K$
dimensionless. K extraction remains external, not inferred from raw history.

## Explicit candidate-defect experiment

`actual_map_defect_step_with_candidate_defect` is a separate CPU-only entry
point; the fixed-K API and its default behavior are unchanged. Its synchronous
evaluator receives the exact normalized physical/common-frame $Q_s$ used by
that map evaluation. It returns a finite column-major $N\times N$ cubic defect
$K(Q_s)$ in the fixed-K contract's units, without multiplication by $h^3$.
The kernel then constructs $Y$ and $X$ from that same $Q_s$ and $K(Q_s)$.
The supplied endpoint-average CN stage generator remains fixed throughout the
inner solve; this callback does not replace it with a state-dependent stage.

Every map call, including the independent returned-endpoint check, calls the
evaluator afresh and validates shape and finiteness. A zero returned K still
requires the candidate midpoint and fresh closure: one zero evaluation does
not establish that K vanishes at all candidates. Empty callbacks, adaptive
correction, and `correction_scale != 1` are rejected explicitly in this first
experiment. The fixed-K adaptive path is unchanged. Dense and LowRank both use
the same candidate factors; LowRank can therefore retain its fixed-stage CN LU
while rebuilding the rank-$2N_{occ}$ correction at every map call.

The evaluator must be deterministic and must not mutate inputs or history.
Exceptions propagate without a returned endpoint or library input mutation;
the library cannot undo side effects owned by an external callback. Successful
results count evaluator calls separately in `candidate_defect_evaluations`,
which equals `map_evaluations` on this entry point. The fixed-K paths, including
the existing MPI wrapper, leave that counter zero. This does not add a dynamic
MPI evaluator, INPUT switch, material provider, or runtime activation, and does
not establish correctness for changing nonorthogonal metrics.

The sequential two-state verification uses $S=I$ and evaluates
$P_s=Q_sQ_s^\dagger$, $\dot P_s=-i[H[P_s],P_s]$, and
$\ddot P_s=-i[\dot H_s,P_s]-i[H[P_s],\dot P_s]$ at the callback's actual
$Q_s$. Its linear density functional gives $\dot H_s=DH[\dot P_s]$ and
$\ddot H_s=DH[\ddot P_s]$. These jets pass through the existing preparation
kernel to form K; the outer density/output-H SCF still uses its original
endpoint-average stage. No oracle trajectory supplies these candidate-local
jets. An independently integrated scalar Bloch ODE supplies only the accuracy
reference. Separate startup-matched controls compare causal history against
candidate-local jets after the same two refined intervals. Frozen complex
endpoints from an independent joint-endpoint equation also check the nested
inner/outer solve without rephasing. These tests distinguish asymptotic order,
finite-step accuracy, and solver closure; none implies material acceptance.

## Independent PBE density-potential snapshot bridge

`source_estate/module_pot/density_potential_snapshot` provides an isolated
forward Hxc evaluation, not a propagation or output-H/JVP implementation.
`evaluate_pbe_hxc_snapshot` accepts an allocated candidate Charge on a fixed
cell/grid and returns owned local-grid Hartree, XC and Hxc matrices plus the
production Ry energy terms and the unmodified valence-density integral.
Its initial domain is CPU double complex PW, nspin=1, NCPP, the configured
PBE exchange/correlation ID pair, and `gga_grad=0`. Other configurations are
rejected collectively before backend FFTs. It does not select or restore XC.

The helper uses a separate vector-backed scratch Charge and copies real rho
and rho_core without clipping, normalization, electron-count matching or
mixing. This is necessary even though v_xc takes const Charge: built-in PBE
gradcorr writes reciprocal-density caches through its pointer members.
Hartree uses only valence rho and the nonpublishing evaluate_hartree entry;
core density enters XC only. The borrowed PW object still supplies mutable
FFT scratch, so calls must be sequential on the same grid, collectively
ordered on its pool, with identical stable XC configuration. Known local
shape/nonfinite/scope errors are reduced before any FFT. This is not a
general recovery protocol for allocation or backend failures.

The focused fixture links real Charge, PW FFT, Hartree and PBE/gradcorr
objects; only geometry construction/destruction is stubbed. It checks a
nonuniform density with nonzero core, two integrals below 0.1 unrelated to
nelec, an analytic Fourier Hartree oracle, production-XC primitive agreement,
input reciprocal/core/ELF-cache sentinels, static Hartree-energy and public XC
configuration preservation, result lifetime, repeated calls and rank-local
MPI input rejection. This is lower-layer noninterference evidence, not a
running-solver or material acceptance test. The cached build exercises the
built-in PBE branch; a LibXC-enabled target links its real library but that
runtime branch has not been verified in this experiment. No Gint/solver
dependency, INPUT option, active Potential/vnew/HR update, ionic/nonlocal
Hamiltonian or field term is introduced. Finite-difference response versus
an independent LR-JVP remains a separate next gate.

### Frozen input density and local-potential consistency

`capture_pbe_input_potential_snapshot` adds a move-only source-value packet in
`density_potential_snapshot`, restricted to the existing `is_builtin_pbe()`
analytic-response domain. The original forward snapshot API keeps its broader
configured-PBE behavior. A new Charge is allocated with the same borrowed PW
and pgrid, then only real rho_in/core are copied; Charge caches and arbitrary
internal pointers are not cloned. Veff, Vfixed and independently rebuilt Hxc
are separately owned. Core is retained as supplied, with no normalization,
mixing, clipping, global Hartree-energy update or active-state publication.

The production `Potential::get_eff_v()` is an nspin by local-nrxx matrix;
`get_fixed_v()` is a single vector pointer whose extent comes from that same
owner's `get_rho_basis()->nrxx` (and must equal Veff.nc). Its cal_v_eff first
copies this fixed potential, then adds dynamic components. The caller must
copy the actual same-owner fixed vector, never infer it from Veff minus Hxc.
The packet checks, in native Ry values,

$$r=\frac{\|V_{eff}-V_{fixed}-Hxc[\rho_{in},\rho_{core}]\|_{pool}}
{\max(1,\|Hxc[\rho_{in},\rho_{core}]\|_{pool})}\le\epsilon_H.$$

The tolerance is explicit, finite and pool-uniform. The stamp stores exact
step/iteration integers and frame/source-version strings plus atomic time;
these are caller labels, not proof of a Potential/HR owner or runtime timing.
Likewise a small r proves only consistency of the supplied value arrays. A
later synchronous runtime caller must still bind this packet to its actual
Htrial capture and selected/manual-occupation identity. Other dynamic terms
or missing Hartree/XC terms cannot silently be folded into this Hxc check.

Owned rho/core/Veff/Vfixed/Hxc survive changes to, or destruction of, their
original value owners. The PW/pgrid owners remain borrowed and must outlive
the packet, with sequential FFT use and unchanged initialized configuration.
An explicit collective `validate_context` checks visible cell/lattice,
PW real/FFT shape, reciprocal geometry and mapping values/addresses, pgrid
public dimensions and public XC parameters. It first compares size/address
headers before reading stored-size arrays. The PW must use the exact current
pool handle/rank/size; congruent duplicate communicators are outside this gate.
Frozen local handle bytes do not certify communicator/FFT-plan generations or
prevent handle recycling. No getter performs hidden collectives. Const Charge
and matrix observers remain shallow const because their public pointers can
be written through; caller writes through these observers are forbidden.

Four added tests use the existing real-PW/builtin-PBE fixture, with original
Potential-owner provenance established by source inspection rather than an
instantiated Potential object. They cover independent ownership/moves, source
value/Charge destruction while PW survives, mismatched rho_out/core or local
potential rejection, rank-local bad shapes/nonfinite values/pool metadata,
pool-uniform labels/tolerance, explicit geometry/mapping/pgrid/XC change
rejection and subsequent valid recovery. The original five forward-snapshot
tests remain. There is no CMake, INPUT, ESolver, TD-operator, runtime history,
material, propagation-order or speed change in this increment. Known supported
input/metadata errors reject collectively; arbitrary allocation/backend errors,
unbounded external XC metadata and concurrent owner replacement are not a
general recovery contract.

### Candidate PBE density to independent DeltaHR

`module_rt/candidate_density_hr_snapshot` joins two independent real PBE/Hartree
snapshots to the actual Gint local-potential integrator. It accepts reference
and candidate Charge on one identical, nonempty PW grid, with the same core
and fixed cell, and returns both owned Hxc snapshots and the owned native-Ry
contribution

$$\Delta H^R_{\mu\nu}=\int\phi_\mu
[V_{Hxc}(\rho_{candidate})-V_{Hxc}(\rho_{ref})]\phi_\nu\,dr.$$

This is only an Hxc difference, not a complete fresh Hamiltonian or a proof
of SCF closure. The full reference HR provides sparsity, orbital layout and
the diagnostic norm. Its identity as H[rho_ref] in the same native, unshifted,
unfolded NAO/R frame as Gint is the caller's prerequisite. Both Gint and the
reference HR must retain non-gamma, unmerged R storage. A full candidate H would
explicitly copy the reference VALUES and add DeltaHR: common ionic, kinetic,
nonlocal and field/connection terms remain fixed and cancel. In particular,
HContainer's topology-copy constructor alone does not copy its values.
Complex reference storage does not enable SOC/HSE or a phase-folded frame.

The bridge creates no Potential, GintInfo, grid transfer, runtime owner or
accepted history. It borrows the sole installed Gint geometry and uses a
function-private, no-file OutputDensityHProbe. That probe's `accepted=true`
argument is only its integration gate; it does not accept the candidate in
an SCF or propagation. There is no live capture/history publication.
Result matrices own values; DeltaHR retains a borrowed Parallel_Orbitals
layout that must outlive the result. PW FFT scratch remains mutable and calls
must be sequential with stable XC/geometry/layout, as for the lower helper.

All WORLD ranks enter the same call; kpar=bndpar=1 and complete rank-ordered
pool/orbital communicators are required because Gint HR transfer uses WORLD.
Before either FFT, the bridge checks CPU fp64, cell/core identity, global mesh
dimensions/volume, and every actual Gint local-to-global grid index against
the PW slab's nplane/startz_current order. Equal nrxx alone is insufficient.
It also distributes the actual Gint IJR union via existing reduction wrappers
and checks every locally owned required reference block, shape, allocation and
finite value. Known rank-local failures become a collective rejection before
FFT/Gint. This is not general recovery from arbitrary backend/allocation
failures. No second GintInfo is constructed: its BigGrid static geometry would
otherwise overwrite the active context. Empty or mismatched slabs are
unsupported and no double-grid transfer is provided; the older potential-only probe supports
empty Gint slabs. Gint already performs the distributed HR transfer; the
returned DeltaHR is not reduced again (only its diagnostic norm is reduced).

The focused real Gint fixture links production Charge, PW, Hartree and built-in
PBE/gradcorr. It checks nonuniform, non-nelec candidate densities with nonzero
core, an independent orbital real-space quadrature for the actual Hxc
difference, preservation of arbitrary common fixed-H terms, equal-rho zero,
reverse difference, repeat/result ownership, real/complex reference storage,
Charge reciprocal/core/ELF-cache sentinels, active HR/grid contexts and static
Hartree energy/XC configuration. Rank-local bad density/core/shape/slab,
unsupported scope, missing pair/R and unallocated anchor are rejected and a
subsequent valid call is checked. These are lower-layer engineering gates;
active solver integration, multi-k candidate density assembly, independent
LR-JVP agreement and material accuracy remain separate gates. The density
policy is intentionally external: this bridge does not choose between legacy
CN electron-count normalization and an unnormalized PT arithmetic midpoint.

### All-k coefficient to independent candidate density gate

`module_rt/all_k_candidate_density` assembles the complete shared candidate
density from ALL k-point coefficient blocks together. It first reuses the
bridge's WORLD support, PW/Gint mapping and complete IJR-layout preflight,
without performing an Hxc FFT. It deep-copies each local band-major C block
into a private Psi, constructs private DMK/DMR and Charge, and copies only the
reference core onto the borrowed PW grid. The established PW, cell/grid and
Parallel_Orbitals must outlive those returned owners. No production Psi is
passed to dm_from_psi, whose const interface still changes its selected-k
cursor. No active Charge, HR, mixing or accepted history is published.

The actual production sequence is dm_from_psi, cal_dmr(all_k=-1), then
dm2rho(skip_normalize=true). The supplied global wg already contains the full
occupation/k weights and is used exactly once; DMR contributes only its usual
k phase. There is no extra k, spin or MPI-density factor/reduction. The first
gate is CPU fp64 NCPP/PBE, nspin=1, fixed cell and a caller-asserted fixed NAO
metric, with explicitly zero A. Nonzero A, moving-metric declarations and
empty local basis/band-column layouts are rejected; this is not complete
sHG/PT frame transport. The local wavefunction descriptor must have the same
context/block/source distribution as the native orbital descriptor, with
correct basis/band dimensions, local band prefix and contiguous Psi LLD.
Complete k/wg, policy, target and frame metadata must agree across WORLD;
the distributed local C values are not required to be identical.

The caller explicitly chooses `UnnormalizedCandidate` or `LegacyNormalized`.
Raw leaves the real-space density untouched, including off-nelec or zero
candidates. Legacy applies only the production formula N_target/I(rho) to the
private real rho, requiring finite raw and target counts above the existing
sum_rho threshold 0.1. It checks the factor, scaled values and final integral,
without clip/abs/mix or the legacy member's global log-stream effects. DMK,
DMR, orbitals and occupations remain unchanged by this choice. This gate does
not select which policy is appropriate for a CN or PT algorithm.

Focused tests use two non-equal k weights and complex coefficients. Independent
explicit DMK, phased DMR and orbital Bloch-sum density references check the
conjugation/phase convention and weight once. Raw two-k density is compared
with the sum of individual contributions and a joint (k,C,wg) reorder; scaling
C by s gives s^2 rho, while scaling wg is linear. Legacy preserves its target
under C scaling and is compared numerically with a separate Charge's actual
production renormalize member (whose normal test-only IO is acknowledged).
Raw additivity is not asserted for globally normalized single-k densities.
The assembled density is also sent through the real Hxc/Gint bridge and its
DeltaHR is checked by independent real-space orbital quadrature. Rank-local
bad C/frame/layout/descriptor/weights and inconsistent k/wg/policy metadata
are rejected collectively; recovery is checked. These are fixed-S/A0 assembly
tests, not self-consistent propagation, moving-S, finite-A or material gates.

### All-k coefficient directions and density/potential jets

`all_k_candidate_density_jet` takes the complete supplied joint list with fixed
wg and k, with $C(s)=C_0+sC_1+s^2C_2/2$. Here C2 and rho2 are actual second
derivatives. All-k does not recover star/sewing or charge symmetry: irreducible
runtime lists need their established recovery path, not multiplicity alone.
This clarification also applies to the original zeroth-order factory.

With Q the existing Raw coefficient-to-density graph and
Cross(A,B)=Q(A+B)-Q(A)-Q(B),

$$\rho_1=Cross(C_0,C_1),\qquad\rho_2=2Q(C_1)+Cross(C_0,C_2).$$

The first gate uses six Raw evaluations: Q(C0), Q(C1), and two signed probes
for each cross. For positive real scales a,b, each cross is restored from
$ab[Q(A/a+B/b)-Q(A/a-B/b)]/2$. This is a quadratic polarization identity,
not a small-step difference of Q(C(s)), which is quartic. A frexp/ldexp
restoration avoids forming ab, including cases where ab itself overflows or
underflows but the density contribution is representable. Temporary private
Psi/DM/Charge owners are released after each probe; only the original C0 base
owner and signed rho1/rho2 vectors remain. Core density exists only in the
base; both core directions are zero.

The scales are WORLD maxima of real/imaginary components in strictly positive
wg columns. Strictly zero weights contribute identically zero and their
auxiliary columns are cleared before division or addition. The original C0
and input arrays remain intact. Positive weights are never thresholded away.
Conditioned nonzero weighted products must stay in the normal-double domain;
otherwise the helper rejects collectively rather than returning a spurious
zero. This conservative range gate can reject otherwise benign inputs with
tiny irrelevant components; it is not full-domain numerical stability.
Ordinary plus/minus cancellation remains. The returned raw_linf,
reconstruction_linf and signal_fraction expose the signal relative to the
absolute reconstruction scale. An unrepresentable diagnostic is also rejected.
Known input/domain errors are collective, but arbitrary allocation/backend
failure recovery is not claimed.

Legacy normalization is applied once to the shared raw jets. With
$I_j=\int\rho_j$, $a=I_1/I_0$, $b=I_2/I_0$ and $f=N/I_0$,

$$\rho_0^N=f\rho_0,\quad\rho_1^N=f(\rho_1-a\rho_0),\quad
\rho_2^N=f[\rho_2-2a\rho_1+(2a^2-b)\rho_0].$$

The base real density changes under this policy while its private Psi/DMK/DMR
retain Raw values, as in the zeroth-order factory. Individual directions,
auxiliary probes and k contributions are never normalized separately.

Focused gates compare against independent orbital Bloch-amplitude first/second
derivatives, including nonzero C2, separate-k addition/reordering, local-zero
directions, C0/C1 zero cases and per-band independent phase paths. Phase errors
are measured against composition-scale roundoff budgets, not relative error
to the exact zero. Zero-wg huge columns and positive subnormal weights test
correct exclusion versus explicit range rejection; additional large/small
coefficient/weight cases test exponent restoration. The resulting Raw and
Legacy density jets feed the actual builtin PBE second-path response, then
real Gint. Independent primal C(s) paths provide a finite-difference oracle
only for that test, with its truncation retained and reported. This is still a
fixed-S/A0 engineering chain, not an activated compensation or material result.

### Complex DMK and finite-A density-direction packet

`all_k_candidate_phase_density_jet` adds an explicit given-C-jet path. It does
not generate a dynamical Cjet or transport a moving metric. The caller must
supply native physical coefficients and a common parameter point/frame. The
phase packet encodes $A'=-e$, $A''=-\dot e$: e and dot-e are the physical
field/time derivative only along the clock path. A fixed-time state direction
uses zero phase derivatives even when the Hamiltonian's field value is nonzero.
In particular the prospective frozen extended line has Q2=0; constructing its
C1/C2 from inverse-root jets remains an upper-layer responsibility.

The shared `all_k_candidate_dmk` preparer owns its Psi/DM, uses the actual
production conj-first `dm_from_psi`, and multiplies full wg exactly once. It
has no implicit A0 interpretation. The old density and density-jet APIs retain
their fixed-metric/A=0 guards and use the same extracted quadratic driver.
Their rho-valued diagnostics retain their units. The new packet evaluates the
quadratic graph in complex DMK space, flattened as k-major, native local
column-major element order, adjacent real/imaginary values. Its diagnostics
are explicitly DMK-component valued, not bounds on real rho. The existing
strict-zero-wg auxiliary exclusion, normal-product domain and cancellation
limitations are retained; no small positive occupation is discarded.

For a lattice translation $R_c=lat0\sum_jR_j a_j$ (latvec rows, bohr),

$$p_0=e^{iA\cdot R_c},\quad p_1=-i(e\cdot R_c)p_0,\quad
p_2=[-(e\cdot R_c)^2-i(\dot e\cdot R_c)]p_0.$$

These maps contain only A; `cal_dmr_td` supplies its own k phase. Every actual
local DMR translation and an R=0 sentinel occurs in all three maps. Even
identically zero derivative maps remain nonempty because the backend gives
an empty map identity semantics. Field/lattice metadata are WORLD-uniform and
finite before any distributed DM work. Independent scratch folds form

$$D_{R,0}=fold(D_{k,0},p_0),\quad
D_{R,1}=fold(D_{k,1},p_0)+fold(D_{k,0},p_1),$$
$$D_{R,2}=fold(D_{k,2},p_0)+2fold(D_{k,1},p_1)+fold(D_{k,0},p_2).$$

Each backend fold clears its scratch DMR. Six folds are accumulated into three
independent DMR owners, followed by exactly three unnormalized Gint rho calls.
Legacy N/I derivatives are applied only to the assembled real rho jet. Core
has no direction components. Psi, complex DMK and real DMR remain raw. No live
Psi cursor, Potential, HR, input Charge/cache, accepted history or INPUT changes.

The five new native/MPI2 gates compare with independently summed cube Bloch
amplitude derivatives, including nonzero A/e/dot-e, generic C2, zero phase
maps and pure phase directions. Independent primal C(s), A(s) paths use only
manual zeroth-order phase weights and production density/PBE evaluation; their
central differences resolve the derivative graph with the expected quadratic
truncation. A deliberate omission of 2D1*p1 or D0*p2 gives rho2 errors about
1.10e-4 or 2.63e-4 in the fixture. Nonorthogonal lattice/lat0!=1 is checked in
the standalone phase-weight helper against hand Cartesian translations; the
real PBE/Gint fixture remains cubic. k+A representation covariance is checked
through rho0/1/2, PBE response and real Gint, not claimed as full LG/VG physical
equivalence. Rank-local field/shape/value errors and inconsistent field/policy
metadata reject collectively, then a valid evaluation recovers.

This is an isolated CPU fp64 nspin1 NCPP/PBE engineering packet for the entire
supplied joint k list. It supplies no star/sewing/symmetry reconstruction,
independent moving-S compatibility proof, production caller, propagator order,
material accuracy or speed result. Known preflight/domain failures are
collective; general allocation/backend recovery is not guaranteed.

### Global erf field integration order gate

The existing `td_field_test.cpp` now has a sequential fixed-T gate for the
production TDFieldManager, without modifying integration or sampling. The
frozen profile is a single y erf, rate 2/fs, center 0.4 fs, plateau input
0.016 V/Angstrom, over T=1.1 fs, with N=8/16/32/64. This asymmetric interval
avoids a forced cancellation of Simpson's leading error. Start is zero and
the cutoff stays beyond T; there is no restart or file-A source.

Each level actually calls prepare_arrival on every step and compares against
the existing independent erf antiderivative in atomic time, including the
production rate/time/amplitude unit conversions exactly once. Endpoints,
stored left anchors and physical midpoint queries are all compared with
A_exact(t)=J(0)-J(t). The stored left value is used only to isolate the local
half-interval increment; it is never the reference for global midpoint error.
The endpoint chord A_prop is a separate negative control, not a true midpoint.
Queries are checked not to mutate clock or A state.

All 120 interval records and per-level maxima are printed. Predeclared order
windows are 3.5–4.5 for global endpoint/anchor/midpoint, 4.5–5.5 for local
half-interval error, and 1.7–2.3 for the endpoint chord. A diagnostic roundoff
floor is 32 machine eps times the actual primitive/add-subtract magnitude;
the fine error must exceed four such floors before its ratio is accepted.
The floor is not subtracted from or substituted for the measured error.
This is an external-field arithmetic/order gate on a fixed sampled grid,
not a propagator, full-time continuous supremum or material acceptance test.

## Low-rank path and cost boundaries

DenseReference remains default. Explicit LowRank reuses one physical CN LU
within a single fixed-physical-stage call. With $M=I-hL_{C,s}/2$, $a=h^3/2$,

$$U=R_s^{-1}[-aY,\ aQ_s],\qquad
 V^\dagger=\begin{bmatrix}Q_s^\dagger\\Y^\dagger\end{bmatrix}R_s,$$

$$W=M^{-1}U,\qquad
 C_+=C_{raw}-W(I+V^\dagger W)^{-1}V^\dagger(C_{raw}+C_-).$$

Both sides of the corrected CN equation are updated. Endpoint normalization
is applied after transporting this coefficient solution to the right frame.
The small factorization is size $2N_{occ}$; if it is comparable to N, do not
assume a net benefit. Counters distinguish full CN LU, small LU and root
Cholesky checks. Root generation, validation, Gram eigensolves, matrix products,
and residual checks are additional costs, not eliminated by the single-CN-LU
counter. No measured speed claim is made.

Linear acceptance checks the CN residual in the stage-root norm:

$$\epsilon_{CN}=\frac{\|R_s(C_+-C_- -hL_{C,s}(C_++C_-)/2
-h^3R_s^{-1}XR_s(C_++C_-)/2)\|_F}
{\max(1,\|R_sC_+\|_F+\|R_sC_-\|_F)}.$$

For the low-rank path the correction action is evaluated through U/V factors,
without rebuilding a full X. This is a backward residual gate, not a guarantee
of forward accuracy for arbitrarily ill-conditioned CN matrices.
If physical H changes in an outer SCF iteration, its LU must be rebuilt;
cross-SCF/time reuse is not implemented or authorized.

## Fresh verification

Fresh focused C++11 CMake/CTest passes 25 actual GTests: 11 prior orthonormal
kernel, 7 root/connection, and 7 actual-map tests. Actual-map tests cover
independent frozen NumPy raw/coupled endpoints, multioccupied raw order 2 vs
complete order 4, complex dense/low-rank agreement, occupied gauge covariance,
projector reversal, 16-basis/one-occupied thin-space factorization reuse,
bad frames/controls, failed closure input immutability, and an intentionally
unresolvable linear tolerance. No test reference was relaxed to get a pass.

Workspace evidence outside source Git:
`analysis/quasistatic-defect-theory/cpp-kernel-20261009-actual-adapter-linear-gate/verification.json`
and `actual-adapter-oracle-20261009.json`. The former freezes hashes and checks
actual RUN/OK counts; the latter binds the independent oracle generator.
Earlier 24-test receipt without the new linear gate remains preserved.
These are focused serial tests, not a full ABACUS build or MPI/material acceptance.
Header complex/vector includes are needed by owned value members. No INPUT
metadata regeneration is needed because no INPUT behavior changed.

On 2026-10-23 the actual-map target passes 10/10 tests, adding exact-zero
regression coverage for both solvers. A hand-derived two-state rotation with
$R_-=R_s=I$, $R_+=\begin{pmatrix}2&1\\1&1\end{pmatrix}$ and
$L=2(1+\sqrt2)\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ at $h=1$ maps
$Q_-=e_1$ to the valid normalized endpoint $-e_1$, whose arithmetic midpoint
is zero. The test checks that K=0 succeeds without constructing that midpoint.
Separate tests retain nonzero 1e-30 real/imaginary K in the iterative path and
verify that zero K cannot bypass invalid frame, left Gram, timestep, NaN,
matrix shape, linear residual, or endpoint normalization gates.
The prior order test's factorization assertion is now conditional: raw K=0
has zero inner iterations/small solves, while compensated steps retain the
original count check. All projector-error and order-2/order-4 assertions are
unchanged. This is an intended counter-contract change, not relaxed accuracy.

## Explicit packed MPI bridge (2026-10-23)

`actual_map_defect_packed_parallel` gathers a packed coefficient RHS to BLACS
coordinate (0,0), forms $Q_-=R_-C_-$, invokes the dense kernel, and returns
an independently owned distributed $C_+=R_+^{-1}Q_+$. Its input matrices and
settings belong only to that grid coordinate, which need not be world rank 0.
No corrected endpoint is published before all ranks agree that root validation
and the solve succeeded. Repeated calls start from the same explicit left
state; no trial or history is retained. The bridge uses the existing BLACS and
ScaLAPACK connectors, not new direct MPI calls.

The time input is Hartree atomic time: $h=dt_{fs}/AU\_to\_FS$, and the raw
ABACUS stage corresponds to $L_c=-iS_s^{-1}H_s^{Ry}/2$. Root pairs must be
the positive Hermitian metric roots, not Cholesky factors. The caller must
still establish their correspondence to its actual endpoint/stage S and use
equal occupied weights with endpoint Lowdin enabled. This interface does not
enable fractional-weight compensation or infer a material H error bound.

Fresh `MODULE_LCAO_actual_map_defect_parallel_test` passes 5/5 on each rank
at 1, 2, 4 and 6 MPI ranks, with reversed rank-to-grid maps and both row and
column grids. Four-column grids cover empty local RHS columns; six-row grids
cover empty local rows for the four-basis fixture. Tests compare K=0 to an
independent diagonal CN plus endpoint Lowdin oracle and nonzero K to the
frozen independent reference, and check shared diagnostics, input preservation,
repeated calls, collective root failure, malformed local layouts and excessive
integer-count extents. Dense and local allocation/communication dimensions are
guarded before multiplication or redistribution. No real material is used.

The full CPU/MPI executable links after this registration. The header includes
`actual_map_defect_step.h` because its input owns complete Frames and Settings
values; `Parallel_Orbitals` is only forward declared. No INPUT change or generated
metadata update is needed. The production SCF/selected-band orchestration and
the material derivative/error provider remain separate, unfinished steps.

## Explicit CPU propagation caller (2026-10-28)

An additional `evolve_psi` overload accepts an explicit fs timestep and a
borrowed `ActualMapDefectCallerContext` on every grid rank. A collectively null
context delegates to the original overload. Existing callers remain unchanged.
The enabled path supports CPU propagator 3 with positive equal selected weights
and endpoint Lowdin on each call. It rejects moving gauge and legacy orthogonal
raw/repaired diagnostics. This API has no solver/INPUT activation yet.

The context supplies the physical left S separately: the existing S_laststep
may be a history refolded in the common propagation phase. Full H/S and WFC
descriptors, grid coordinates, local extents, selection/order/weights and timestep
are agreed before borrowed-descriptor communication. Frame checks use actual
half-H stage matrices or the explicit midpoint override and verify the three
root squares and $S_sL_c=-iH_s^{Ry}/2$. The Ha timestep must equal fs/AU_to_FS.

Each call packs the same explicit accepted left coefficients, obtains a private
corrected endpoint, computes endpoint band energies, and publishes selected
columns/energies only after collective success. It neither stores history nor
accumulates X from the preceding trial. Nonselected columns and energies are
preserved. The returned endpoint is already normalized by the kernel.

At source e8283cd969595c7b706d39c98f9dd358f84cf14c the standard CMake caller
suite passes 16/16 GTests per rank at 1, 2 and 4 MPI ranks; the parallel bridge
passes 5/5 per rank. References include an independent complex two-level CN
solve with endpoint normalization and the existing independent frozen nonzero-K
oracle through both solvers. Tests cover distinct left/stage/right metrics,
reversed selected order, empty packed columns, repeated calls, exact default-off
equivalence and collective error/no-writeback behavior. The full CPU/MPI ABACUS
executable links. These tests supply K explicitly and do not exercise a material
derivative provider or outer physical SCF acceptance.

## Fixed-ion sHG provider boundary (source audit, 2026-10-23)

This is a provider design constraint, not a completed material implementation.
The sHG operator factory (`td_stype=2`) uses ordinary kinetic/nonlocal operators
plus `TD_pot_hybrid`, not the velocity-gauge `TDEkinetic`/`TDNonlocal` explicit
A and A-squared terms. For fixed geometry its saved real-space matrices have
the form

$$H_R^{Ry}(t)=\overline H_R^{Ry}[\rho(t)]+2\sum_j E_j^{Ha}(t)D_{j,R},
\qquad D_{j,R}=\langle\mu0|r_j|\nu R\rangle-R_jS_R.$$

Here R is a Cartesian lattice translation in bohr. This follows directly from
`TD_pot_hybrid::cal_HR_IJR` and `update_td`; it does not authorize replacing the
operator by a different symmetrized dipole matrix. Fixed-ion saved SR has zero
block time derivatives; its folded time derivatives come from the A-dependent
phase. In contrast, the frozen-phase HR curvature includes density response
and the explicit field term and cannot be set to zero.

A prospective provider should subtract the known connection from each accepted
HR snapshot, interpolate the Hermitian density-dependent remainder, and add
the analytic E, E-dot and E-double-dot connection jets. Differencing the full
HR while using analytic overlap jets can give inconsistent connection
derivatives even when the physical density response is perfectly converged.
Only accepted endpoints enter history; the current SCF trial stays disposable.

The continuum translation identity is

$$D_{j,-R}^{\dagger}-D_{j,R}=R_jS_R.$$

With folding phase $\exp[i(k+A)\cdot R]$ and $\dot A=-E$, the Hartree-unit
folded generator matrix B then obeys $B^\dagger-B=i\dot S$ and its first two
time derivatives obey the differentiated identity. These are conditional
identities, not guarantees about independently tabulated numerical integrals.
`PosOpCalc::pos_matrix` uses its own overlap table for translations, whereas
`TD_pot_hybrid` subtracts the production SR. A real-operator test must measure
the paired-block residual

$$\Xi_{j,R}=D_{j,-R}^{\dagger}-D_{j,R}-R_jS_R$$

with correct reverse atom pairs/translations and distributed ownership. Do not
force this residual to zero or relax the compatibility gate to conceal it.

The physical-generator/time-jet routines take Hartree H and atomic time; the
existing CN interface still takes Ry H and an fs timestep. Convert H and all
of its derivatives/phase shifts exactly once at the provider boundary, never
S. The production endpoint-average A used for propagation must also remain
distinct from the true-time midpoint A used in a physical jet; the common-phase
stage expansion already includes the endpoint-average phase correction.

Still missing are owned, three-direction D_R data from the production operator,
a non-interfering true-time field/phase query, the full density-history provider
and measured error/noise evidence. A raw HR closure residual is not a certified
H error bound, and an explicit K caller does not close these gaps by itself.

## Density-dependent response gate

An independent NumPy finite model uses
$F(P,t)=-i(H_0+\kappa\operatorname{diag}(\operatorname{diag}P)+E(t)V)$,
$P=QQ^\dagger$, with noncommuting H0/V, two equal occupied states, and moving
exponential metric. It recomputes endpoint physical H and corrected X together,
then independently rebuilds H/K/X at the returned endpoint.
For this linear density functional,

$$\dot P=[F,P],\quad\dot F=DF[\dot P]+\partial_tF,$$

$$\ddot P=[\dot F,P]+[F,\dot P],\quad
\ddot F=DF[\ddot P]+\partial_{tt}F.$$

This is a nonlinear density evolution, but does **not** exercise a nonzero
functional Hessian $D^2F$. The field is smooth monotone erf. Full correction
uses the actual-map defect plus $\ddot F/12+[F,\dot F]/12$; dropping the density
parts of these derivatives keeps physical SCF closure but loses fourth order.

Independent nonlinear RK4 with 2048/4096 steps differs in projector by
$2.60\times10^{-14}$; all measured model errors are resolved above it.
12 trajectories give complete orders3.979/3.995/3.999, raw near2, and
density-response-omission control2.088/2.022/2.006. This proves a model need for
response derivatives, not an ABACUS Hartree/XC/EXX or mixing validation.
The existing C++ adapter holds physical stage fixed; this nonlinear driver is
not connected to it or to production. Next: general matrix-jet extraction,
actual H/S/operator response, startup/history-noise and physical SCF gates.
Precision, tangent stability, and cost remain separate requirements.

## Joint density and measured-H acceptance

The compensation runtime returns acceptance only after both density convergence
and the independent native output-H closure pass. A valid measured closure above
its unchanged threshold is a pending SCF candidate: finish the current trial,
append no accepted history, and permit a new capture at the next SCF iteration.
Invalid stamps, layouts, residual metadata, nonfinite values and allocation or
append failures remain collective terminal errors. Exhausting the original SCF
iteration budget remains fatal; no raw fallback or threshold relaxation occurs.

The TDDFT solver uses this returned acceptance before endpoint/history saving,
occupation capture and observables. If the base density finish has already built
Vout via cal_converged/get_vnew but H closure is pending, that Vout becomes the
next trial potential and its provisional force correction is invalidated.
Default-off runs retain the original SCF path. No INPUT switch or default changes.
