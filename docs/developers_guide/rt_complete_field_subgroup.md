# Complete field-preserving spatial subgroup: staged development

## Spinor fixed-frame implementation

The [SOC implementation specification](ABACUS_SOC_reduced_fixed_frame_implementation_spec.md)
gives the AO conventions, group composition, center phase, and discrete propagator.
Its spinor implementation starts from `d8629ce95`. The two spin rows of each
spatial AO share the same center phase and electric connection in Ry. Rotation
acts in both orbital and spin space. Each representative has one k slot with a
two-component coefficient for each AO. Density restoration transforms the four
spin entries into charge and Cartesian magnetization before grid integration;
the velocity-operator consumer contracts the original spin matrix.

The [Si engineering inputs](../../examples/22_rt-tddft/03_Si_spinor_fixed_frame/README.md)
exercise PBE full/reduced forces, both currents and Berry polarization, and HSE
complex RI with the commutator current. Both full and reduced spinor runs support
native binary continuation on a compatible MPI layout. Each rank saves its
accepted real-space H/S, four charge and potential components, density predictor
history and the SCC potential increment used by semilocal forces. Complex HSE
also saves the four actual exchange blocks. In the unfolded fixed-frame spinor
RI calculation, three exchange contractions suffice. The down/up block for
atom pair (a,b,R) is the adjoint of the up/down block at (b,a,-R). The up/down
contraction covers the union of the irreducible sector and its reversed images.
Each partial block is routed to its own destination before SU(2) mixing.
Exchange energy uses each channel's own mixed density. Spinor HSE forces remain outside
this path. For a finite field, check the
operator covariance of the full-grid reference as well as the trajectory
difference. The dated sections below record earlier scalar development stages.

## Baseline and ownership

Common baseline: `main@06e679f01ca1727939663c2da08d580c960c60b4`.
Development branch: `codex/develop-full-field-subgroup-20261008`.
This branch is exploratory; neither a published scientific version nor acceptance
of an expanded production subgroup is implied by its unit tests.

Keep the conservative field-preserving static-center selection unchanged. Do not
merge historical branches wholesale. Compensation belongs to another workstream;
current-product reuse and WFC borrowing performance candidates remain in their
existing worktrees. No performance expansion is part of this development.

## Scope and missing capabilities

The target group consists of spatial unitary operations preserving the **entire
same prescribed field trajectory**, not merely its initial or endpoint vector.
Time reversal and field-reversing operations are excluded. The first scope is
fixed ions, existing supported spin/layout modes and no k-pool parallelism.

The conservative implementation additionally requires equal field projection of
permuted orbital centers. The complete implementation must remove that restriction
only after establishing finite-$A$ sewing for displaced centers, fractional
translations and atom-return lattice vectors. Existing conservative propagation,
full-state restoration and observable consumers should be reused.

The modern coefficient convention is $C_{full}=M^\dagger C_{rep}$, with the stored
conjugate-first density $Q=\overline C f C^T$ restored as
$Q_{full}=M^T Q_{rep}\overline M/n_{star}$. Coefficients are not divided by star
size. Historical $M^T C$ notes are not the current contract. This orientation alone
does not settle the complete finite-$A$ operator or time-dependent generator.

## Stage 1: candidate planner (implemented, not connected)

`FieldSymmetry::complete_unitary_operation_indices` accepts the original affine
operation table, atom maps/types, actual lattice/positions and the nonzero
directions spanning the trajectory. It reuses geometry and Cartesian field
checks, retains original operation IDs, and does not impose the static-center
condition. Empty, zero or nonfinite direction specifications are invalid;
zero instantaneous fields are not trajectory-direction specifications.

Row-vector affine composition is checked as

$$
(R_l,t_l)(R_r,t_r)=(R_lR_r,\;t_lR_r+t_r),
$$

including periodic translation equivalence and atom-map composition
$p_r(p_l(a))$. Every selected pair must have exactly one matching selected
operation. Repeated rotation matrices with distinct fractional translations are
allowed; rotation-only closure is insufficient. Malformed tables fail explicitly,
without silently repairing geometry or projecting density.

Tests cover a field-preserving glide rejected by the conservative selector,
missing affine closure, repeated rotations with fractional translations,
multi-direction trajectories at very small/large amplitudes and invalid maps,
types and directions. The unchanged conservative tests remain in the same suite.

No INPUT parameter, default, production caller or existing guard is changed.

## Stage 2: finite-A sewing and propagation contracts

Before any production hookup:

1. Derive phases from the implemented sHG basis and its gauge-end phase. Verify
   direct/Cartesian units and sign against $\exp(i2\pi A_d\cdot L)$; do not reuse
   a historical sign convention without a physical basis test.
2. Exercise nonzero fractional translations, nonorthogonal cells, reciprocal
   wraps and noncommuting operations. Composition must evaluate its factors at
   the correct intermediate k-point, not only at a single common k.
3. Verify finite-$A$ overlap/Hamiltonian covariance using independently built
   member matrices, and occupied-space $C^\dagger S C$ plus little-group/coset
   independence. Do not enforce agreement by density averaging.
4. Verify the implemented discrete propagator at stage and endpoint times. A
   time-dependent coefficient transformation requires a generator/connection
   derivation; instantaneous sewing covariance is not an evolution proof.
5. Use small synthetic matrices and existing engineering fixtures first. Any
   material calculation requires separate user authorization.

## Stage 3: full-state and observable integration

| Gate | Required checks |
| --- | --- |
| Evolution | Independent full/member propagation versus representative restoration; occupied projector, S-orthogonality, electron number and accepted/trial time layers |
| DMK/EDMK/DMR | Direct WFC contractions versus matrix restoration; star weights exactly once; complex storage orientation; independent real-space import |
| Polarization | Restored occupied WFC neighbor overlaps, determinant/Berry branch continuity and phase cancellation; compare polarization changes rather than arbitrary absolute branches |
| Force | Total forces, including EDMK-dependent terms, with explicit component/frame ordering and independently propagated reference |
| Current | Both supported current consumers; principal and weak transverse components, absolute and scale-aware errors; inspect any unrestored k-space dependency |
| Cache | Time-dependent A/stage refresh separate from static geometry; trial/accepted isolation; lattice, positions, atom maps, star IDs and distributed layout invalidation |
| MPI | Existing AO distribution/BLACS ownership; serial and 2/4-rank engineering tests without assuming MPI rank equals BLACS coordinates |

Run the conservative regression path throughout. Add an explicit opt-in only once
the new runtime path has engineering evidence; never default-enable the expansion
based on planning tests. Scientific tolerances and long-time acceptance must be
set from matched, authorized full/reduced cases, not inferred from a unit-test pass.

## Evidence for this first slice

WSL Ubuntu-22.04, GNU C++ 11.4, C++11-compatible source, Release CMake,
MPI/LCAO enabled, ELPA/LibRI/LibXC disabled. The focused CMake target
`MODULE_CELL_SYMMETRY_field` passes all 22 tests (17 existing, 5 added).
This is a focused engineering build, not a complete ABACUS application build or
an MPI/material/observable validation. Raw logs and dirty-source identity belong
under `data/full-field-subgroup/`, with a replay/collection script under
`analysis/full-field-subgroup-20261008/`.

## Stage 2a evidence: finite-A phase and discrete limitation (2026-10-09)

The explicit `shg_center_sewing_phase` component implements

$$
M_A(\kappa)_{\bar\mu\mu}=M_0(\kappa)_{\bar\mu\mu}
\exp\{i A_{cart}\cdot[(\tau_{\bar\mu}-\tau_\mu)L]lat0\}.
$$

`A_cart` has the same Cartesian inverse-bohr convention as `TD_info::set_A_prop`;
`L` contains the dimensionless lattice rows and `lat0` is in bohr. There is no
extra $2\pi$ in this Cartesian formula. The existing ordinary Bloch matrix
already contains $\exp(-i2\pi\kappa_d\cdot L_{g\mu})$. The equivalent affine
expression contains the global fractional-translation phase as well as the
$k+A$ return-lattice phase. The caller must establish preservation of A and
consistent AO/image representatives before dressing M0.

The independent real-space Gaussian Bloch probe uses two s orbitals, a half-cell
translation and a nonorthogonal lattice. It evaluates active translation directly
on $U_A\Phi^0(k+A)$, independently of the sewing matrix. Complete basis-action
residual: `6.2063e-16`; overlap covariance: `2.2888e-16`; affine versus center
sandwich: `2.2204e-16`. Keeping M0 or omitting the global translation factor gives
roughly `.333` basis-action errors. The squared operation reproduces the proper
ordinary lattice-translation Bloch phase. Evidence:
`data/full-field-subgroup/finite-a-20261008T155300Z/verification.json`.

The actual `cal_Ms_for_operations` constructor is now tested with the same
fractional translation, nonzero k and skew lattice. Applying the component to
its distributed AO matrix matches an independent affine/Bloch oracle. The cached
ordinary matrix and geometry generation stay unchanged. All 26 field and 15
rotation tests pass; the new production-matrix component test also passes on
2 MPI ranks. This is not a complete finite-A restoration/evolution test.

The synthetic time-dependent coefficient example confirms the exact continuous
connection relation, but two independently constructed midpoint CN steps do not
exactly satisfy endpoint transport. Halving dt yields local-error ratios
`7.9887, 7.9972, 7.9993`, consistent with $O(dt^3)$. This diagnoses a limitation
of a generic CN covariance claim, not a failure of an existing material run.
The current main additionally folds old/new H/S at common `A_prop`, and uses
`A_state` endpoint H/S for orthogonalization and energy. That actual chronology
must be included before choosing a discrete complete-subgroup implementation.

Next: finite-A operator snapshots with explicit stage/endpoint identities,
noncommuting and reciprocal-wrap composition, then a test invoking the actual
propagation solver with nonorthogonal S. Production activation remains gated by
these tests and subsequent authorized observable comparisons.

## Goal continuation: snapshots and actual solver (2026-10-09)

The user reauthorized speed optimization after complete-subgroup correctness.
Existing dirty performance candidates remain independently owned; no whole-branch
intake is implied. Scientific material/remote authorization remains separate.

`make_shg_sewing_snapshot` produces owning finite-A matrices using the static
`cal_Ms_for_operations` cache, without overwriting that cache. It records A,
electronic step, propagation/endpoint layer, geometry generation and the matrix
layout descriptor. Collective checks reject nonfinite or rank-inconsistent field
and chronology metadata. AO dressing follows BLACS local-to-global ownership.
The API is currently consumed only by engineering tests. Consumers must still
validate frame/layout identity when the full-state route is added.

`test_solve_propagation.cpp` invokes actual distributed `solve_propagation` on a
four-dimensional nonorthogonal metric and independently transformed generator.
An explicit dense elimination oracle verifies both CN maps at `2e-13`; halving
tests retain the $O(dt^3)$ discrepancy against endpoint sewing transport.
The test uses reversed BLACS ranks and passes with 1, 2 and 4 MPI ranks. It checks
the actual linear solver, units and distribution, but does not include real-space
common-phase folding, self-consistent H construction or endpoint Lowdin.

The first exploratory run reused `tddft_test_lib` and its missing MPI finalize
caused nonzero exits despite passing assertions. The new test now owns an isolated
entry point using project MPI wrappers; finalization and terminal exit are part
of acceptance. Existing shared test runners were not modified.

Governance check: no blocking findings. The added `<complex>` dependency in
`field_symmetry.h` is required for its explicit `std::complex<double>` return
type; no standard-library template is redeclared to avoid that include.

## Finite-A full-state restoration reference (2026-10-09)

`restore_shg_dm_full_order` and `restore_shg_wfc_full_order` now validate the
snapshot and delegate to the same matrix kernels as conservative restoration.
`restore_shg_unitary_state` shares source/weight/chronology checks with the static
full-state factory, producing endpoint Trial DMK or Accepted DMK plus WFC and
ordinary owning Psi. Existing runtime/default dispatch still uses the conservative
factory; these are explicit development entry points.

Snapshots bind exact geometry construction metadata, k/spin routing, descriptor,
generation, field, electronic step and time layer. A changed k-point list without
a geometry-cache rebuild must reject restoration. Frame/layout/finite-matrix
checks reject collectively before distributed GEMM, including one-rank damage.
The corrected WFC header convention is $C_f=M^\dagger C_r$.

The actual affine fixture now also includes a twofold spatial operation plus
half-cell translation in a skew xz lattice. It preserves y-directed fields and
maps two distinct k points, while swapping centers along y. The complete planner
retains both operations; the conservative selector retains identity only.
Independent affine phases predict restored WFC and weighted DMK in original full
k order. Tests cover nspin=1/2, endpoint/trial isolation, weights divided once,
owning Psi, mismatched field/layer/layout/k routing, nonfinite local matrices,
inconsistent geometry records and invalidated generations. The rotation suite
has 17 cases and the new two restoration cases pass MPI2/4.

The first spin2 fixture incorrectly initialized pool ownership with spin-doubled
k count. Pool metadata is spatial; that fixture caused an out-of-range gather.
The fixture now follows the production spatial-then-spin convention, and the
restricted constructor rejects a spatial count larger than kstars/kvec buffers
collectively before constructing M. This is a malformed-metadata boundary check,
not evidence of a production material defect.

Remaining gates: noncommuting/wrapped finite-A composition, production DMR import,
physical H/S and EDMK/force contracts, common-phase discrete propagation, full
runtime opt-in, material/observable accuracy and matched performance validation.

## Finite-A native DMR consumer gate (2026-10-09)

The glide fixture now also exercises the actual `UnitaryDmrWorkspace`,
`dm_from_psi`, `cal_dmr_td` and `import_dmr_values` with two atoms, positive and
negative lattice translations, and skew Cartesian geometry. An independent
coefficient/occupation/Fourier oracle predicts each local real-space atom-pair
entry. It checks real and complex DMR and both collinear spin channels at three
different finite fields. This is a matrix-level engineering case, not a material
trajectory or a validation of the SCF/polarization/force/current consumers.

All three field frames reuse one allocation but always refresh values. Static
sewing matrices/generation remain unchanged; importing full DMR preserves the
representative DMK. Independent Fourier values, recovered-WFC native DM producer
and restored-DMK native DMR agree within the `1e-12` test tolerance. These three
new cases pass with 1, 2 and 4 MPI ranks and terminal exit0; the whole existing
DMR target is also run to detect conservative-path regressions.

Remaining DMR-specific scope includes trial/accepted chronological integration
into complete-subgroup production propagation; the conservative runtime remains
unchanged. Noncommuting/wrapped composition, physical H/S, EDMK and the discrete
propagation gate still precede runtime activation and performance claims.

## Noncommuting affine composition and reciprocal wraps (2026-10-09)

A native `cal_Ms`/finite-A snapshot fixture now tests the 16 operations of
xy D4 rotations/reflections combined with a half-z translation, on eight
off-origin s-AO centers. All operations preserve a z-directed trajectory;
the complete planner retains the entire closed affine group. Eight generic k
frames are folded into `[0,1)`, including nonzero reciprocal shifts. They are
explicit operator frames for testing, not a production irreducible mesh.

For row-vector operations applied left then right, the test independently
constructs atom permutations, lattice returns, centers and the composed affine
operation. If its translation differs from the stored representative by the
integer vector $T$, the convention is

$$
M_{h,A}(k_f) M_{g,A}(k_i)
= e^{-i2\pi k_f\cdot T} M_{gh,A}(k_f),
\qquad k_i=k g,\quad k_f=k_i h
$$

where k frames can be reciprocally folded because the return vectors are
integer. The finite-A dressing telescopes but the nonsymmorphic Bloch cocycle
does not disappear. Every one of 256 ordered pairs is checked, as are all
128 independently predicted matrices. This tests both noncommuting rotations
and the half-translation-square phase. It does not substitute a same-k ordinary
matrix representation for the k-dependent sewing composition.

The one-rank maximum composition residual is `5.46721e-16`. Negative controls
omitting the lattice cocycle, using the wrong k frame or reversing matrix order
give maximum errors `1.32262`, `1.99605`, and `1`, respectively. MPI verification
is recorded with the source/binary receipt; this is still an engineering gate.
Remaining scope is actual common-phase H/S propagation, physical EDMK and
observable consumer chronology, then opt-in runtime and matched performance.

## Native finite-A H/S and endpoint EDMK gate (2026-10-09)

The glide fixture now builds an independent geometric s-AO shell (including
nonzero off-diagonal overlap) and the electric position-integral model matching
`TD_pot_hybrid::cal_HR_IJR`: $E_{Ry}\cdot(\langle r\rangle-RS)$.
It exercises actual `RealSpaceHSHistory`, `fold_unitary_endpoint`,
`folding_HR_td`, and `edm_tddft`, not a supplied pretransformed full H/S.
This tests native folding and EDMK using model integrals; it does not instantiate
the full orbital/integrator/operator-chain SCF or establish material accuracy.

Let $B=M_A^\dagger$ and $\dot A_{Ha}=-E_{Ha}$. In current Ry Hamiltonian units,

$$
S_f=M_A^\dagger S_r M_A,\qquad
K_{Ry}=2i\dot B B^\dagger,\qquad
H_f=M_A^\dagger H_r M_A+S_f K_{Ry}.
$$

For this s-AO permutation, $K_{Ry,jj}=E_{Ry}\cdot(\tau_j-\tau_{g j})$,
with centers in Cartesian bohr. H here is the hybrid coefficient generator,
not a generic Hermitian static observable. The source's right-sided electric
connection is essential. At three finite fields, overlap and full generator
relations agree at approximately `1e-16`; omitting the connection yields
`0.08646..0.08652` Ry error. Static M at finite A also fails the overlap check.

For conjugate-first stored Q, define the native EDMK functional

$$
\mathcal F(H,S,Q)=\tfrac12[(HS^{-1})^TQ+Q(S^{-1}H)^T].
$$

The complete-subgroup endpoint contract is therefore

$$
E_f=\frac{M_A^T E_r\overline{M_A}}{n_{star}}
 +\mathcal F(S_fK_{Ry},S_f,Q_f),
\qquad Q_f=\frac{M_A^T Q_r\overline{M_A}}{n_{star}}.
$$

The functional is linear in H, so the additive term follows from generator
covariance, not a new density projection. Native full-grid EDMK agrees with
independent dense inversion/contractions within `1.2e-16`; the corrected EDMK
relation is within `4e-16`, whereas naive DMK-style restoration misses
`0.0335..0.0680`. The reference consumer path should continue to form EDMK from
full endpoint H/S/Q; any optimized direct restoration must include this term.

All three extended glide cases pass MPI1/2/4. This is instantaneous endpoint
evidence, not common-A old/new propagation, endpoint Lowdin or force acceptance.
Code inspection also flags `edm_tddft`'s legacy IPIV allocation by local matrix
area for a separate ScaLAPACK buffer-contract audit; numerical MPI success alone
does not establish memory safety for all layouts. No production behavior is
changed by this stage.

## Small-column ScaLAPACK buffer contract (2026-10-09)

The [Netlib PZGETRF contract](https://www.netlib.org/scalapack/explore-html/d1/dcb/pzgetrf_8f_source.html)
requires IPIV of size `LOCr(M_A)+MB_A`. PZGESV uses that factorization, and
PZGETRI takes the same pivot layout. Local matrix area is not a safe bound:
a 1-by-4 process grid for a two-dimensional operator has empty-column ranks
with zero local matrix elements but nonzero pivot ownership/workspace.

A safely padded probe records writes beyond the old local-area boundary,
without ever passing an undersized allocation. Its guards beyond the proper
row-plus-block boundary remain intact. Numerical success on the old allocation
did not rule out the buffer violation.

Both `solve_propagation` overloads and `edm_tddft` now allocate IPIV by local
rows plus descriptor row-block size. Matrix/coefficient temporary buffers are
padded to at least one element on empty blocks; logical dimensions and copy
counts do not change. This is a scoped RT/EDMK correctness change that applies
to full and reduced routes, not a new symmetry selection or speed claim.

Tests invoke both actual CN solve overloads on the small column grid, and actual
EDMK/endpoint restoration on the same distribution, with reversed BLACS ranks.
One-, two-, and four-rank checks cover empty columns and independent scalar or
dense contraction references. Existing finite-A folding/DMR, noncommuting sewing,
and four-dimensional nonorthogonal CN tests remain regression gates. This stage
does not audit all other repository ScaLAPACK call sites or all error statuses.

## Actual common-phase CN and endpoint Lowdin gate (2026-10-09)

The geometric finite-A model now invokes actual history folding, `half_Hmatrix`,
`solve_propagation`, and distributed occupied Lowdin. Old/new H(R) are different
by a symmetry-compatible potential, both folded at the same `A_prop`. Initial
and accepted metrics are independently folded at initial/end A. A single occupied
band is propagated at four halved steps and three finite-field frames. Its
independent accepted Gram agrees with one within `2e-14`. Full orbital integrals,
SCF and multi-band occupation blocks remain later gates.

Independent physical-coefficient midpoint CN and endpoint sewing still differ
locally by $O(dt^3)$: the first field gives `8.20971e-6` at dt=0.2 atomic time
and `1.60525e-8` at dt=0.025, with halving ratios approaching 8. Endpoint Lowdin
does not remove this discrete covariance discrepancy. These steps are atomic
time units, not femtoseconds, and these errors are not material-current errors.

An explicit fixed-sewing-frame reference instead uses

$$
D_A=\operatorname{diag}(e^{iA\cdot\tau_j}),\quad Y=D_A^\dagger C,
\quad S_Y=D_A^\dagger S D_A,\quad
H_Y=D_A^\dagger H D_A-S_Y V_E,
\qquad (V_E)_{jj}=E_{Ry}\cdot\tau_j.
$$

This follows from $\dot A_{Ha}=-E_{Ha}$ and the Ry generator convention.
The transformed coefficients obey $Y_f=M_0^\dagger Y_r$ with time-independent
M0, so common-phase averaging, CN and endpoint Lowdin are compatible with the
same static sewing. Convert initial C to Y at initial A and accepted Y back to
C at endpoint A; do not use propagation A for those endpoint conversions.

The reference holds full/restored accepted WFC to roughly `1e-16` and passes
MPI2/4. Its physical coefficients differ from original CN locally by $O(dt^3)$,
also with halving ratios near8. This validates a candidate symmetry-compatible
second-order step, not bitwise equality to the legacy discretization, long-time
accuracy or scientific acceptance. Any runtime benchmark needs the same frame
and discretization in full/reduced, plus a matched baseline convergence test.

The first new fixture left `nloc_wfc` unset when creating only descriptors;
its initial coefficient buffer was undersized. The fixture now explicitly sets
the one-band distributed coefficient metadata. HContainer copy construction
copies structure/zeros only, so new chronological values are explicitly added
before modifying them. Neither incident diagnoses a production material bug.

Next extract the tested frame algebra as an explicit reusable kernel and test
multi-occupied/noncommuting shells and accumulated propagation error before
connecting opt-in runtime. Existing default propagation remains unchanged.

### Reusable local fixed-frame kernels

`module_rt/fixed_sewing_frame.{h,cpp}` now owns the operator and coefficient
algebra above. Inputs are explicit local row/column AO phases, column connection
energies in Ry, and column-major buffers. AO indexing remains with the caller's
BLACS descriptor; the kernels introduce no communicator, collective, global
INPUT dependency or runtime switch. They preserve padding and support empty
tiles. Invalid phases, sizes, connections and aliased H/S buffers are rejected
before mutation. Headers require complex/vector because these are the public
value types, not new cross-layer dependencies.

The existing native common-phase CN/endpoint Lowdin fixture calls these kernels
for operator transforms and distributed initial/final WFC conversion, while its
analytic sewing and independent Gram checks remain unchanged. Focused tests
cover rectangular tiles, multiple local bands, round-trip coefficients, empty
tiles, padding and rejected inputs. Multi-band *propagation*, noncommuting
propagation and accumulated time-error validation are still required; a
multi-band coefficient round trip alone does not close those gates. There is
no new INPUT and no production dispatcher activation in this extraction.

### Multioccupied accumulated discrete-step gate

`SolvePropagation.MultioccupiedFixedFrameAccumulationAndSecondOrderConvergence`
propagates two occupied columns in four AOs with a nondiagonal positive metric,
complex offdiagonal Hamiltonian, a changing field and fixed total atomic time
0.8. It runs 20/40/80 actual CN steps with distributed occupied Lowdin. Constant
rotation/reflection sewing maps do not commute; each mapped full trajectory is
propagated independently. At every accepted step, compare it with the rotated
representative, measure the complete 2x2 occupied Gram (including offdiagonals),
and compare with a separate scalar dense CN plus dense Lowdin oracle. Reversed
1xN BLACS layouts exercise rectangular WFC distribution and empty coefficient
columns when N=4. No MPI-rank-derived AO mapping is used.

The physical-frame reference has the same total time and instantaneous physical
generator but its own original CN/endpoint Lowdin steps. Its difference from
fixed-frame CN decreases quadratically globally: in serial, 1.21792e-6,
3.04468e-7, 7.61164e-8 for 20/40/80 steps. Accepted sewing, Gram and scalar-oracle
residuals are about 1e-15 in this model. Atomic time is not fs and coefficient
error is not a material response error.

This gate uses explicitly constructed compatible matrix families, not generated
orbital integrals, an actual noncommuting crystallographic mesh or self-consistent
potential updates. Combined with the earlier geometric glide/history gate it
supports runtime integration work, but does not prove multi-band material,
Berry, force, current or complete-subgroup scientific acceptance. No runtime
dispatcher/default is changed.

### Explicit CPU evolution interface

The CPU `evolve_psi` extension accepts an immutable `FixedSewingStep` containing
global AO-indexed initial/common-propagation/endpoint unit phases and Ry
connection energies. Legacy overloads delegate with null. No new INPUT or
ESolver activation is introduced in this stage. CPU CN, occupied
orthogonalization and explicit physical endpoint matrices are required; moving
ions/gauge and other propagators are rejected. Presence, validity and identical
global frame values are checked collectively before mutation.

Both chronological H/S pairs must arrive folded at the same propagation A.
Private copies are transformed before existing midpoint averaging and CN.
Initial coefficients use the initial phase; occupied Gram repair uses the
fixed-frame endpoint metric, and final coefficients are converted back to the
physical endpoint phase before energies are computed from physical endpoint H.
Selected-column packing passes the context explicitly, preserving excluded
bands and energies. H/S inputs, endpoint matrices and previous WFC are not
modified. The existing PARAM timestep read is retained, not a new dependency.

Endpoint tests on reversed row/column BLACS layouts exercise non-prefix occupied
selection `{2,0}`, empty local selected RHS, three distinct phases, physical
endpoint energy, unchanged borrowed inputs and one-rank invalid/inconsistent
frame rejection. Their zero fixed-frame generator checks conversions/packing,
not nonzero-generator material evolution. Earlier separate multioccupied CN
tests cover nonzero-generator accumulation. The evolution test now supplies its
own project MPI init/finalize wrapper so a passing test also exits cleanly.
ESolver/Evolve_elec context creation and complete-subgroup consumers remain
unconnected and must be verified separately before opt-in runtime acceptance.

### AO-center construction and upper-layer transport

`make_fixed_sewing_step` derives global AO phases from the real UnitCell atom
ordering and fractional coordinates multiplied by `latvec*lat0`. Cartesian A
is inverse bohr (no extra 2pi); Cartesian field is Hartree and the connection
uses `2 E_Ha dot tau` in Ry. nspin1/2 share spatial AO centers; SOC/nspin4 is
not silently treated as a scalar basis. Incomplete/overlapping AO ownership,
nonfinite geometry/fields, invalid counts and invalid spin are rejected.

The geometric glide fixture tests three time layers and the Ry factor, then
changes its skew-cell position to (.2,.5,.3), lat0 to2 and orbitals per atom to2.
The independent center oracle is (1.08,2.1,.76) bohr. The missing factory first
failed all three glide tests (empty phase vector), then the implementation
passed. This covers actual UnitCell AO mapping, not a material run.

Evolve_elec now takes an explicit borrowed fixed-frame pointer and passes it to
CPU evolve_psi. Tensor/LAPACK/GPU/non-CN/moving-gauge or missing occupied endpoint
contexts are rejected, rather than silently falling back. Existing ESolver call
sites pass null, keeping conservative behavior. Production tddft object target
compiles; upper runtime dispatch and source time-layer identity checks remain
to be connected and exercised. These interfaces alone do not establish an
enabled complete-subgroup workflow or its physical-quantity/performance gates.

### Chronological electric connections must be distinct

The real TDFieldManager samples E at the arrival index, while the saved H(R)
retains the preceding accepted field. Folding both histories at a common A does
not make these electric connections equal. Each physical H/S pair must be
transformed with its own field before averaging:

$$
H_{Y,old}=D_{prop}^\dagger H_{old}D_{prop}-S_{Y,old}V_{old},\qquad
H_{Y,new}=D_{prop}^\dagger H_{new}D_{prop}-S_{Y,new}V_{new}.
$$

FixedSewingStep therefore requires both `history_connection_ry` and
`connection_ry`, including collective size/finite/rank agreement checks. The
factory explicitly accepts both Cartesian Hartree fields. Neither connection
may be inferred from just a single endpoint field or replaced by a common
scalar field unless the chronological sources certify that equivalence.
When overlap changes, subtracting an averaged field after averaging H/S also
misses cross terms; transform each pair first.

The actual evolve_psi fixture now has chronological connection0.02*j and
current connection0.08*j with a zero fixed-frame generator. Its expected
physical output first failed by0.0059 to0.4675 with the old shared connection;
the separate connections restore the independent endpoint oracle. Constant-field
earlier tests did not cover this gap. This is a development-interface bug, not
evidence that conservative production materials were affected. The endpoint H
used for physical band energy remains untouched. Runtime creation must read
the field tagged to preceding H(R), not resample it from current TDFieldManager.

### Explicit experimental runtime dispatch

`td_fixed_sewing_frame` defaults to false. With it disabled, the previous
conservative subgroup and physical-coefficient propagation remain selected.
With it enabled and `td_kpoint_symmetry=false`, full BZ uses the same fixed-frame
CN discretization; with both enabled, the complete field-preserving affine
planner and finite-A endpoint snapshots restore trial DMK and accepted WFC/DMK.
Do not compare a new-frame reduced run only against legacy-frame full BZ and
attribute the discretization difference to symmetry error.

The preceding accepted H(R) carries a source-tagged lattice field in Ry.
Runtime recovers Cartesian Hartree E by `inverse(latvec)*lattice_field/(2*lat0)`;
the current connection uses the arrival TDFieldManager E. Initial/common/endpoint
phases use its distinct A_left/A_prop/A_state. Untagged history and file-A are
rejected, not guessed. All atom mobility flags must be zero; cell-changing
NPT/MSST and restart are unsupported. Both fixed-frame full/reduced retain the
existing experimental consumer gate (including EXX/stress rejection).

This is source dispatch, not material acceptance. Existing kernels have native
engineering tests; actual SCF trajectories, Berry/force/current accuracy, cache
invalidation under the connected workflow and matched-accuracy speed still
require independent acceptance. Scientific runs remain separately authorized.
Input docs are generated through native ParameterHelp registrations and the
repository Markdown generator; the temporary metadata dumper is not an ABACUS
CLI or a complete application build.

### Native sHG overlap-force consumer gate

The connected restricted force path recomputes EDMK from restored full DMK and
full accepted physical endpoint H/S. Its sHG overlap term does **not** consume
the ordinary real-space EDMR made by CalEDM: `td_stype=2` instead invokes
`cal_foverlap_rt` with the full density, grid and endpoint provider. Ordinary
EDMR Fourier transformation therefore must not be mistaken for this gate.

That native overlap-force implementation retained a local-area IPIV allocation
after the propagation/EDMK fixes. It is now extracted into
`force_rt_overlap_kernel` with explicit density, endpoint, derivatives, A/E and
phase inputs. The old entry still supplies the existing TD_info/H_TDDFT_pw values;
no new global reads or changed force formula are introduced. PZGETRF pivot size
is local rows plus descriptor row block; empty local matrix buffers have one
scratch element. The final sum uses the AO communicator, not MPI rank order.

For column-major stored Q=conj(C) f C^T, its per-atom derivative contraction is

$$
F_{i,d}=\operatorname{Re}\sum_k\sum_{\mu\in i}
\left[2Q_k^T H_k^\dagger S_k^{-1}G_{k,d}-Q_k^T P_{k,d}\right]_{\mu\mu},
$$

where G folds dS(R) with exp[i(2pi k.R+A.R_cart)] and P folds it with the
additional E_Ry.R_cart factor. The numerical test oracle uses independent
scalar 2x2 multiplication/inversion and explicit signed-R Fourier sums, skew
lattice and lat0=2, three finite A endpoints, nonzero E, noncommuting complex
H/S, weighted Q and one/two spin channels. Reversed 1xN BLACS layouts include
empty AO column blocks. Invalid-field and mismatched-phase regressions verify
collective rejection before output mutation. This proves this contraction,
not total material force, operator-integral derivatives or SCF acceptance.

The kernel now checks each PZGETRF/PZGETRI status collectively (including the
workspace query). A singular physical endpoint S previously continued through
the failed inverse and wrote a plausible nonzero force; the explicit rank-safe
regression now requires a runtime error and untouched output. This is failure
handling, not an eigenvalue cutoff or conditioning/physical acceptance rule.

### Restored WFC into native weighted-current contraction

The finite-A glide fixture now feeds `make_unitary_psi` output directly into
the native distributed `cal_velocity_matrix` and `contract_current_comm_weights`
functions. The oracle uses explicit analytic full coefficients and complex
noncommuting velocity probes, including three A endpoints, all Cartesian
components and one/two spin channels. It verifies the star-divided occupation
is consumed exactly once. A static-center wrong-frame counterexample must differ
by more than 1e-3, so this test cannot pass because the response vanishes.

The focused DMR target links the actual current implementation with function
sections/garbage collection as the existing native-current target does, avoiding
unrelated orbital integral and writer dependencies. The production source is
not replaced by a mock. This verifies restored-WFC consumption, not construction
of a physical velocity from real orbital integrals. Existing separate native
current tests exercise phase-dependent H/S/position folding and weighted output;
neither test alone proves the combined SCF/material current trajectory.

The native geometric glide now also invokes the actual phase-dependent
velocity builder and feeds it the restored physical WFC. Independent signed-R
geometric sums compute dH and dS, then the dense oracle forms
`V=dH-H*inverse(S)*dS` and its weighted expectation. Zero position probes isolate
this derivative term; actual position-integral covariance is still separate.
The hybrid model's position law uses `(tau_i+tau_j-R)/2`, not a right atom
already displaced by R. An initial mistaken oracle canceled this R and failed
the complex velocity test by .00415 even while real current nearly matched;
the corrected explicit geometric sum is required for matrix-level verification.

Current-basis LU shared the same local-area pivot defect as earlier consumers.
It now uses local rows plus descriptor MB, owning vector scratch, nonempty
empty-tile buffers and collective failure checks after LU/inverse query/inverse.
The native singular-S test failed with no exception before the checks. Band
velocity scratch is also padded for empty occupied blocks. These are correctness
changes, not current caching or performance claims.

### Independent frozen-source operator diagnostic (2026-10-10)

`measure_sewing_operator_covariance` is an explicit, collective, read-only API
in `fixed_sewing_frame`. For the coefficient convention
$C_{member}=M^\dagger C_{rep}$, it reports residuals of

$$
\Delta S=M S_{member}M^\dagger-S_{rep},\qquad
\Delta H=M H_{member}M^\dagger+S_{rep}K_{rep,Ry}-H_{rep},
\qquad K_{rep,Ry}=2i\dot M M^\dagger.
$$

The caller supplies independently constructed H/S at the same field/time layer,
M and the full connection matrix. A full, noncommuting K is supported; substituting
$KS$ for $SK$ is not permitted. The API does not assume that a hybrid-gauge
Hamiltonian is Hermitian, apply occupation/star weights, construct a projected
reference, change inputs or choose a physical acceptance threshold. It reports
maximum-entry and absolute/relative Frobenius H/S residuals plus
$\max|M^\dagger M-I|$. A zero reference norm yields zero for zero residual and
infinity otherwise; it is not regularized into an artificial pass.

AO tiles share an initialized, consistent BLACS layout. Distributed products
use its descriptors and reductions use its communicator. No global AO gather or
MPI-rank-to-BLACS assumption is introduced. Every rank rejects a short/nonfinite
logical tile or nonfinite product before reporting a result; empty tiles have
scratch padding and input padding is ignored and preserved.

The existing geometric glide fixture folds both full-k H/S from one frozen
real-space shell using native folding before calling this diagnostic. It does
not generate member H/S by sewing. Three finite fields, real/complex DMR and
one/two spin channels retain measured S/H residuals around $10^{-16}$.
An independent nonorthogonal two-AO oracle adds a full noncommuting connection
and non-Hermitian H. Negative controls detect omitted connection, wrong but
still-unitary M, a member-H-only perturbation and a nonunitary M. One-owner
invalid data fails collectively; reversed 1xN and 2x2 grids cover MPI1/2/4 and
empty columns. The four focused cases pass at each rank count; the eight-target
symmetry/DMR/evolution/current/Berry/INPUT regression passes (2.07 s).

This is diagnostic infrastructure and synthetic frozen-source evidence, not a
new material run. Normal runtime dispatch/defaults are unchanged and the API is
not automatically called in production. Initial-SCF Si H covariance, occupied
state stationarity, folded derivative antisymmetry and first actual propagation
remain separate scientific gates; the old material outputs are not reattributed
to this source. Scientific reruns require separate authorization.

### Complete full-grid audit routing (2026-10-10)

`Symmetry_rotation_k::make_full_grid_sewing_audit` builds an independent owning
diagnostic snapshot for **every full k point and every permitted operation**.
It copies the full view through its supported copy assignment, enriches only
the copy's kstars and uses a separate sewing constructor. Neither the original
identity-only full propagation map nor a reduced restoration cache is changed.
The output stores spatial source/target indices, original operation IDs and
integer reciprocal shifts satisfying $k_{source}R^{-1}=k_{target}+G$. Spin blocks
reuse the spatial routing with an explicit block offset.

The inverse is required by the production convention: the stored operation
maps member k to representative k, while the coefficient map restores
$C_{member}=M^\dagger C_{rep}$. Using forward routing in the independent audit
can falsely report large operator residuals for rotations of order greater
than two. The wrapped C3 routing regression uses an independent coordinate
permutation oracle; involutive rotations alone cannot distinguish this bug.
This correction only changes diagnostic routing, not propagation or restoration.

Operations sharing a target are not deduplicated: all little-group checks must
survive even at a fixed k point. Missing members, periodically duplicate targets,
invalid/antiunitary operation IDs, inconsistent spin order, rank-inconsistent
sizes/order and nonfinite input fail collectively. Supported scope remains
nspin1/2 and KPAR1; the caller must supply the already-selected whole-trajectory
subgroup. Snapshot A preservation alone is not a replacement for that planner.

The native glide fixture now covers three full points, including a point fixed
by both operations, six distinct audit pairs, an explicit reciprocal shift and
one/two spin channels. Negative routing/cache-isolation checks pass MPI1/2/4.
The independent frozen geometric H/S fixture then feeds both directions and
identity pairs from this factory to the read-only covariance diagnostic. All
three finite fields and spin modes pass MPI1/2/4; eight-target CTest passes.

This completes routing-to-native-frozen-operator engineering coverage, **not**
SCF runtime output hookup or real-material verification. The next integration
must fold actual captured full H(R)/S(R) at one explicit A/E/source/time layer,
then diagnose all returned pairs without constructing member operators from M.
No production diagnostic flag, propagation default or scientific rerun has
been added at this stage. Nontrivial pairs must be reported separately from
identity checks; identity-only output cannot establish subgroup covariance.

### Accepted-source runtime audit opt-in (2026-10-10)

`td_sewing_diagnostics` defaults to False and requires
`td_fixed_sewing_frame=True`. It opens `td_sewing_operator_diagnostics.tsv` in
the normal output directory. The hook runs only after actual SCF convergence,
tagged accepted H(R)/S(R) capture and construction of the same-source physical
endpoint provider. It includes the initial converged SCF state and subsequent
accepted electronic endpoints; max-iteration force-save and intermediate SCF
iterations are not labeled accepted or audited by this hook.

Both full and reduced fixed-frame paths use the same complete trajectory-field
selector, including for an identity-only full propagation map. The diagnostic
creates a separate full-grid snapshot and reads endpoint matrices independently
folded from accepted real-space source values. It never reconstructs member H/S
by sewing, changes the propagation map, projects a matrix or averages a density.
The endpoint cursor is reset to its newly constructed initial k=0. The original
restoration geometry/generation is not used as an audit-only cache.

The electric connection is built from the accepted history's tagged lattice
field, not a new TDFieldManager sample:

$$
E_{Ha}=L^{-1}E_{lattice,Ry}/(2lat0),\qquad
V_\mu=2E_{Ha}\cdot\tau_{\mu,cart},\qquad
K_{rep,Ry}=V-MVM^\dagger.
$$

For the center-phase sewing, angular rotations act within same-center AO blocks,
so $K_{rep,Ry,\mu\mu}=V_\mu-V_{g^{-1}\mu}$ and other entries vanish. The explicit
`make_center_sewing_connection` function uses UnitCell AO/atom maps and BLACS
ownership; independent finite-A glide tests check its sign and Ry factor under
nspin1/2 and MPI1/2/4. Invalid one-owner operation metadata is rejected collectively.

TSV fields bind step, SCF iteration, accepted source version, spin, spatial
source/target k indices, operation ID, reciprocal shift and nontrivial flag,
Cartesian A (inverse bohr) and E (Hartree). S/H maximum-entry and absolute/relative
Frobenius residuals and $\max|M^\dagger M-I|$ follow. H absolute residuals are
in Ry; relative residuals are dimensionless. Identity rows do not establish
nontrivial covariance. A zero reference norm may give infinite relative error.

The audit has no tolerance-triggered scientific pass/fail, fallback or projection.
Malformed metadata, nonfinite arithmetic and file failures raise errors; all
residuals from finite valid data are reported without changing the physical state.
Full distributed matrix products can be expensive: disable this flag for timing.
False leaves the previous default/conservative behavior unchanged.

The coefficient convention fixes the sandwich direction, independently of the
Hamiltonian fixture. The initial diagnostic in commit `c6921177d8` used the
opposite sandwich and member-frame connection. Its C2 glide oracle did not
expose this because inverse sewing differs only by a scalar phase. The corrected
representative-frame diagnostic additionally checks the coefficient metric norm
and an independent three-site fractional translation of order three. This is a
correction to diagnostic infrastructure, not evidence that propagation or the
Si force discrepancy has the same cause. The forward/member-frame relation
earlier in this document remains unchanged.

Fresh engineering verification: the independent C3 geometric Fourier fixture
has H residual $1.12575\times10^{-16}$; deliberately using the forward/member
connection gives $0.111897$. Together with the coefficient-norm oracle and three
native glide cases, all five focused cases pass at MPI1/2/4, including reversed
BLACS layouts and empty columns. The eight-target symmetry, DMR, evolution,
current, Berry-overlap and INPUT regression passes in 2.55 s. The application
build and native CLI help confirm the default-off INPUT metadata. These checks
do not execute a real SCF endpoint with this new runtime hook; material TSV,
force and evolution acceptance are pending separate authorized runs.

### C3 native propagation and consumer-chain regression (2026-10-10)

The three-site fractional-translation test now propagates an arbitrary
two-occupied-band state and its independently constructed symmetry image with
native distributed CN and endpoint Lowdin. Physical H/S are independently
summed from the same geometric shell at initial, common and endpoint A; old/new
potentials differ while both are folded at the common propagation phase. The
fixed-frame operators and coefficient conversions are production functions.
This is a little-group image at the same k, not an artificial three-member
physical star, and no little-group projection is assumed.

At three timestep values and different endpoint A/source versions, the test
checks the physical S-Gram, analytic endpoint image, production finite-A WFC
and stored-DMK restoration, native WFC-to-DMK closure, full-endpoint EDMK,
DMR workspace versus independently propagated density, and native current
contraction with explicit complex probes and unequal band weights. Static
sewing matrices/generation and DMR allocation generation remain unchanged;
the owning state and workspace source version follow each new endpoint.

The fixture passes at MPI1/2/4 and the eight-target regression passes in 2.10 s.
Errors remain at floating-point scale. Runtime behavior, defaults and INPUT
metadata are unchanged in this test-only extension. The current probes are
not physical velocity operators, the geometric sums are not a real SCF run,
and the fixture does not prove material polarization, force, evolution or
speed acceptance. Those gates remain pending separate evidence.

Parser/default/guard and native connection/operator engineering checks accompany
the hook. A compiled hook and passing synthetic tests do not prove real SCF TSV
output or force/evolution acceptance; an actual material run remains separately
authorized. Example diagnostic flags (not a submission authorization):

```text
td_fixed_sewing_frame 1
td_sewing_diagnostics 1
# td_kpoint_symmetry 0 for fixed-full; 1 for complete reduced
```

### Overlap-force empty-row coverage (2026-10-13)

The overlap kernel and actual-input snapshot tests now exercise both reversed
1-by-P and P-by-1 BLACS maps. A 2-by-2 global matrix with block size one and
four ranks explicitly verifies zero local columns or zero local rows on two
ranks, rather than inferring empty-rank coverage from the MPI process count.
The finite-field dense force oracle, two spin channels, observer on/off equality,
collective rejection and snapshot identity/payload checks cover both layouts.

The nine focused `ForceRtOverlapKernel.*:OverlapForceSnapshot.*` tests pass with
OMP/OpenBLAS threads set to one at MPI1/2/4. This is a test-only extension: no
production formulas, INPUT behavior or defaults changed. The earlier six-test
MPI4 run covered empty columns only. These engineering checks do not establish
material force convergence, general cache correctness or clean timing gains.
