# Collective choice of k-point propagation

The output ranks vote on persistent handles along with the existing
metadata check. If any rank needs a smaller descriptor footprint all
writers close per record. At the end of MD the root and peers close
their assigned files concurrently, then agree on any close error.
Spinor position sharing requires paired orbital blocks.

Automatic single-pool commutator output partitions independent files
by rank, maintaining a separate k counter for each spin. The current
vector is already reduced across the pool. The original summation order
for the total is unchanged. Current handles can persist for up to 1024
files per rank within three quarters of the descriptor limit. Other
cases still close each file after writing. Every frame is flushed.
The eigenvalue stream does not depend on wavefunction output format.

On full-zone spinor steps, the hybrid-potential operator records the
unphased position on both spin diagonals. The current can take these
blocks only for the same overlap object, ordered graph, step and layout.
An already available frame has priority. No position array crosses a
change of ionic geometry.

For collinear spin, validate the two k ranges together before using the
accepted column path. Each spin gathers its own occupied width and uses
its own offset in the host weights, wavefunction and density matrix.
The independent DMK check assembles both sets of columns before calling
the host builder. The existing host selection for an empty spin channel
is unchanged. No overlap or Hamiltonian bank is shared between spins.

At acceptance, the full-zone single-channel and spinor paths can use
one variable-length gather of disjoint k ranges to build the physical
density matrix and to scatter the same occupied columns locally into
the host wavefunction. ABACUS_RT_COLUMNS=off restores separate exchanges.
The k owners retain their columns for observables. Empty bands remain
untouched. The next geometry still has a complete reciprocal density
matrix for image transport and real-space reconstruction.

For mixed-gauge spinor forces without stress, the overlap calculation
uses the physical density matrix. Skip the separate energy-weighted
matrix when there is no observer or supplied EDMK. ABACUS_RT_SKIP_EDM=0
restores the previous computation.

In a scalar file-seeded run, Gaussian occupations can be frozen for RT.
The occupied set must be captured and
each propagation checks all weights against that snapshot. Retain even
small positive weights. Such a moving step can use the existing local
density fit and the k owners can supply the accepted density matrix
when their prefix check succeeds. PREDICT=off and DMK=off under the
ABACUS_RT_ prefix independently disable these two operations.
The convergence threshold and the physical output schedule are unchanged.
Gaussian seeds require explicit ABACUS_RT_SCF=drift for the fit because
forces can differ at loose tolerances. The accepted matrix transfer
remains independent of this choice.

For ordinary scalar PBE file starts in automatic mode, iteration one
builds the TD-phase density after init_dm. The remaining initial iterations
have identical file orbitals, occupations, field and geometry. They retain
DMK and DMR and restore the normalized output grid before charge mixing.
Every iteration still evaluates the physical residual and updates the
potential. This storage ends before after_scf and is never checkpointed.
ABACUS_RT_SEED_DENSITY=off requests repeated construction.

Automatic mode can write several independent complex wavefunction
files concurrently. One native redistribution per k still delivers the
columns to the root. The root holds at most eight matrices with a
32 MiB batch budget. One matrix is always permitted. Only the calling
thread runs collectives. Every output stream is closed and checked
before reuse, and ranks agree on any write failure before returning.
Unordered indices, repeated names, append mode and real wavefunctions
use the serial path. ABACUS_RT_WFC=off disables batching, and batch
requests it independently of propagation.

Extended full-grid potential products use private buffers for the
stored upper-image blocks. The original native offsets still select
both Hamiltonian destinations. Use `ABACUS_RT_GRID_COMPACT=off` for
the full buffer. Response trials keep their original offset convention.
The 7, 13 and 27 column combinations already have specific dispatch.

An opt-in experiment, `ABACUS_RT_DRIFT_HISTORY=secants`, projects only
the unexplained part of the current residual onto directions measured
inside the preceding accepted ordinary step. It transports no raw
iterate or density across the geometry change. Missing history at
restart simply starts a fresh fit. The original full-density checks
apply at every iteration.

For extended scalar panels, automatic mode requests LIBXSMM products
for the actual left width, padded right width and active row count in
each geometry. Missing kernels retain the original product path.
`ABACUS_RT_GRID_SHAPES=off` skips material dispatch. With
`ABACUS_RT_GRID_TRACE=1`, the counts refer to products performed by
this table, not the number of compiled functions. A missing count does
not imply BLAS, since other paths can supply their own JIT kernels.

For position tables, automatic mode forms each left orbital times the
radial coordinate once per angular channel. It groups independent radial
integrals by Bessel order and reciprocal grid. Each integral uses the
original Simpson order, vectorizing across independent integrals only.
Set `ABACUS_RT_RADIAL=off` for individual tables,
`batch` to select grouping directly or `check` to compare every tabulated
value and derivative against an individual integral. The comparison
uses the same left products. Separate baseline runs cover their reuse.

Ordinary full-zone SCF spinors with SOC can use the CPU owner sweep in
double precision PBE without U, with fixed occupations and CN plus
occupied orthonormalization at every step. The original field is used.
All ranks check occupation prefixes before automatic feedback. The host
retains accepted DMK construction. In automatic mode, the commutator
current and overlap force may independently collect occupied columns
from the accepted state, including the initial or restored frame.
As for scalar TD, the per-k current writer can keep up to 32 streams
per rank open, flushing each record and closing the streams on MD exit.
The density and potential share Pauli panels for a single geometry
where supported. Explicit grid and observable settings take precedence.
Moving trials
can fit the full four-channel density after a drift. Ordinary binary
restart uses the atom-ordered spinor structure with final velocities,
charge, field clock and all requested wavefunction columns. A zero-weight
column can still acquire a periodic image phase during a drift.

Set `ABACUS_RT_ZONE=auto` consistently on all ranks to opt in. An unset
option keeps the existing host default. Manual `off`, `check` and `feedback`
remain available. Automatic selection leaves the physical inputs, initial
state, output cadence and motion settings unchanged. Consistent explicit
settings take priority over the automatic defaults.

Ordinary k owners request plane and series reuse when the interval option
is absent. Moving spinor calculations from compatible imaginary-time seeds
can also prepare paired grids and hand accepted columns to current, density
and force consumers. A local capability check runs before the collective
choice to release the host matrices. Every moved geometry gets a fresh
anchor. The sampled trial requires the supported mesh and occupations.
Use `ABACUS_RT_PREDICT=off` with `auto` to retain the exact handoff without
sampled updates. `TD_HANDOFF=off` disables the handoff independently.
Inspect `TD_PROBE`, `RT_ACCEPT` and `RT_ACCEPT_DMK` for actual use.

Current and overlap force can gather occupied columns directly from an
eligible endpoint, including a restart frame with no preceding transfer.
These consumers still check their own field time, layouts and output
requirements. `ABACUS_RT_CURRENT` and `ABACUS_RT_FORCE` remain independent
overrides. The automatic mode requests shell reuse in the two-center
integrator unless `ABACUS_RT_2C` was specified explicitly.

Each rank examines the current layout before a trial is started. The
existing eligibility checks cover the solver, spin representation, k-point
coverage and field clock. The automatic path also checks occupied
prefixes, wave redistribution descriptors and integer range. One collective
combines the requests and constraints. The decision is identical on every
rank even if only one cannot redistribute its columns.

Ordinary compatible calculations use feedback. Trial density matrix
consumers, fixed frames and conflicting explicit controls keep the host
path. The first step logs `RT_ZONE_AUTO`. The detailed `RT_ZONE` records
show actual k-point owner work. Conflicting rank requests, corrupt state
and failures after a trial has started remain errors.

This policy checks capability. It does not estimate whether a specific
rank count or k mesh will be faster. Use a same-state measurement when
choosing layouts.

## Spatial integration and output

For ordinary CPU PBE MD in double precision the spatial grid can build a
plan on the first matching real bank of each geometry. Spin channels 1
and 2 use the same orbital panels but independent matrices and outputs.
Choose a uniform 13-orbital kernel when it covers the actual block shape,
otherwise try the variable-width family. Unsupported shapes and bank
layouts retain the native contraction. A partial channel fallback resumes
at the first untouched density. This choice changes neither FFT dimensions
nor quadrature points. Explicit GRID and SUPPORT settings take precedence.

In ordinary binary-wavefunction or restart runs the two spatial spin modes
can keep the eigenvalue writer open. Scalar, single-pool per-k output can
share disjoint files among ranks after reduction, keeping up to 32 handles
per rank and otherwise using transient writers. Each step is flushed.
Explicit EIG and IO settings retain their original scope. Orthonormality
diagnostics bypass these automatic integrations and writers.

On the scalar path, a position bank is shared only within the existing
owner and electronic-step scope, subject to the original operator checks.
The automatic grid may use the existing force window without stress and
the four-rank box redistribution with its coverage check. Explicit POSITION,
POS_PAIRS, FVL, SLAB and GRID requests retain priority.

For extended panel widths in scalar PBE NVE, automatic blocking runs after
FFT dimensions are fixed and before distribution. It enumerates divisors
from 2 through 6, up to 125 points, and keeps the original shape as a
candidate. The proxy multiplies estimated support overlap, amortized
per-block setup and the busiest slab fraction. The 16 point-equivalents
are a heuristic, not a measured constant. This selection is skipped for
manual blocks, explicit grid or slab modes, double grids and symmetry.
Rank zero broadcasts the final shape. RT_GRID_TILES reports the decision.
Only the block dimensions and counts change.

## Moving scalar endpoints

The automatic route admits a position matrix only inside the electronic
step after a prepared drift. It does not transport that matrix to a new
geometry. The operator publishes the three unphased components to the
current step. The consumer checks owner, step, overlap object, distribution
and ordered graph, then takes them once. A missed publication or a first
frame uses the independent integral, with disjoint bra rows on CPU.
The older explicit shared mode retains its previous moving-basis behavior.

Accepted scalar k owners can build the physical DMK directly and the
grid can consume the reduced real density. Only an accepted unphased
H/S bank may be borrowed by the history, current and force consumers.
The scalar history shortcut still requires adjacent accepted versions on
the same layout and excludes checkpoint replay and export. The final
wavefunction and endpoint files keep their existing cadence.
Scalar maps use the real exchange only on collective agreement. Workspace
reuse is confined to a sweep. The dipole integral caches only angular data
keyed by displacement, degree and derivative flag. Force pair work uses
private contributions and the original reduction. Hybrid overlap skips
unused EDM construction only under the existing observer and empty-EDM
checks. Every explicit performance option remains authoritative.

## Choosing spatial kernels

In ordinary scalar CPU PBE NVE, the MD driver and the charge-grid FFT
planner each bound their own kernel selection scope. The defaults apply
on the calling thread before opening the worker team, with nested calls
restoring the parent setting. They never change process environment
variables. The choices include independent FFT lines, orbitals by atom,
species radial tables, batched projectors and the existing shared PBE
grid. Every kernel keeps its layout and capability checks. Shared FFT
transport remains opt-in.

For a rectangular k plane with P residues and N orbitals the dense buffer
requires P*N*N entries per transform. Prefer direct summation when the
packed H graph is smaller. The four-point sign transform and spinors keep
their existing rules. Read plane_k in RT_ZONE to see actual use. The
interval label describes the requested method before local selection.
For uniform scalar orbital panels below eight dense matrix equivalents,
prefer the variable-width direct packer. This is a performance heuristic.
Neither choice changes the k points, quadrature, residual or output cadence.

## Local response after an ionic substep

On the scalar fixed-occupation path, a prepared drift in ordinary PBE
NVE may use the measured response to the first full density update.
The existing contracting secant method partitions grid points by density
scale. It clears the fit on arrival and never samples a subset of the
grid. Every full iteration can converge. A missing fit or loss of
contraction returns to the configured mixer under the existing progress
rule. A collective vote precedes the iteration. RT_SCF records mode=drift,
update count and fallback. Explicit SCF modes take priority. PREDICT=off
or motion_exact disables this trial policy without changing the basis
connection. No prediction changes the MD time grid.

The force consumer alone can use the scalar occupied path with a smearing
label when each k point passes the existing exact positive equal-weight
prefix and zero-tail check. A nonuniform occupation or incompatible layout
stays on the reference path. No weights are rounded. The electronic
readout and drift model retain their fixed-occupation requirement.
Spatial arithmetic can use its normal scope with text wavefunction output.

## Coupled collinear drift

In ordinary two-channel collinear propagation with fixed occupations
the fit uses both spin densities in one vector. The coupled least-squares
coefficients reflect both channels' contribution to the potential. Before
applying a proposal, remove its projection on the integrated population
of each spin, using that spin's output density as the compensation shape.
Sum over the complete pool first. Empty channels and corrections that fail
the norm test use the ordinary mixer. The raw spin-resolved output is saved
before applying a correction. Only the two next input rows can change.
RT_SCF reports drift_spin. Neither the grid kernel selection nor the
four-component spinor route is widened by this change.

## Spatial charge records and collinear replay

When automatic TD is active inside an MD force evaluation, multiple
ranks can assemble scalar or two-channel charge records on the root.
The native index order, each complex charge component and both record
markers are retained. The root uses additional storage for the gathered
indices or one density component. A single rank or an unsupported
collective count retains the sequential writer. An explicit
ABACUS_RT_RHOG choice takes precedence. No write is deferred by default.

Spatial binary runs store the completed ionic step in AO order with
round-trip precision. Collinear output includes each atom's scalar
magnetic moment. Replay of ordinary collinear PBE with a moving basis
uses the same direct-coordinate and field clock path as scalar replay.
It requires the matching wavefunction generation, structure, MD and TD
clocks. Set init_chg to file to read the binary charge explicitly.
The spinor restart path is unchanged.

## Full-grid spinor response

The sampled moving spinor path has priority on its supported layout.
For a prepared SOC substep outside that layout, automatic mode can fit
the four real Pauli components together at the new geometry. Only the
charge correction is projected to zero integral. Projecting all three
magnetic components would suppress a physical change of magnetization.

This uses ordinary mobile imaginary-seed PBE with static onsite U,
fixed occupations and no mixing restart. In that case the host's DMR
mixing after a mixing restart cannot be active. The predictor changes
only the next grid trial. The full trial DMR, endpoint U projection,
occupations, force and convergence test retain the host path.
RT_SCF reports drift_soc. PREDICT=off disables the fit independently of
the moving-basis connection and k-point column handoff.
