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

For ordinary full-grid CPU TDDFT with symmetry disabled, one k pool,
one band group and spin 1, set both `ABACUS_RT_ZONE=auto` and
`ABACUS_RT_WFC=tar` on all ranks to pack numbered, non-appended
complex binary wavefunctions. At least two k points in canonical order
are required. Records larger than the ustar size limit use loose files.
The regular output controller selects this path. Explicit plateau,
response and seed writers retain the existing layout.

For electronic step q the root publishes `WFC/wfg<q+1>_nao.tar` by
renaming a closed sibling .part file. Each regular member retains its
native name and bytes. The root uses the same gather batches, a shared
512 KiB serializer and a 2 MiB file buffer. This changes storage only.
Field and MD restart files still need to match q. Keep a single writer
per directory and never mix loose binary files and an archive at the
same step. A stale .part blocks a new archive write until the owner
has checked its provenance. Only the final name is read.

The binary restart reader recognizes the canonical archive regardless
of the write setting. It rejects a conflicting layout, an invalid
member sequence, a bad header, inconsistent dimensions or a missing
trailer. Tar checksums cover headers only. For older binaries, extract
the archive into an empty WFC directory under a separate restart root
and retain the matching companion files. Do not repack the archive
with an external tool for direct reading.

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

## Ordinary moving scalar CPU runs

The automatic CPU runner owns the outer OpenMP team. On MKL builds it
limits the inner BLAS team for the duration of the runner and the
accepted force calculation and restores the previous limit on return.
This assumes a single simulation in a process. A separate one-rank
container transfer uses the existing single-destination operation.
It avoids a self-directed Alltoallv in the one-process BLACS grid.
Multi-rank redistribution is unchanged.

An M=1 geometry is prepared by the runner, while the M>1 drift is
prepared in the interval loop. Both can share position integrals among
trials at the same geometry only. Variable-width scalar grid blocks
use compact thread-private buffers when they reduce allocated space.
The active block descriptors and the contraction order are unchanged.

For automatic scalar moving fits, loose SCF thresholds above 1e-8
retain the host mixer. A small density residual at a loose threshold
does not bound the force difference between two mixers. This policy
does not tighten the input threshold or disable the moving connection.
For eligible fixed-occupation M=1 runs the automatic policy uses a
recycled secant basis if 8 times the squared AO dimension is smaller
than the grid size. Otherwise it requests field reuse and a sampled
residual proposal when the collective eligibility checks permit it.
This size crossover is a tuning heuristic, not an accuracy criterion.
Explicit fit settings take priority. Only a complete trial can converge.
ABACUS_RT_PREDICT=off disables the moving fit.

### Restart state for the force and the next extrapolation

The binary charge from the final orbitals is an output density.
The Hamiltonian that produced those orbitals used the input of the
last SCF iteration. At a finite residual the two can give different
forces, particularly at a loose threshold. For an automatic scalar,
ordinary full-grid PBE moving NVE trajectory with fixed occupations,
forces, no symmetry, and a joint MD and numbered binary WFC checkpoint,
the solver also writes `Restart_density_<q>.bin` for the positive
electronic step q. This is independent of the WFC container choice.
It supplements the existing charge, wavefunctions, atom order,
velocities and MD/field clocks. Copy all files from one generation.

The companion stores native integers and doubles. Its RTD2 header
identifies the step, FFT grid, spin, extrapolation order, atom counts,
history age and stride. It records the time step, lattice, field,
type indices, masses and periodic direct coordinates, then displacement
history and one to three global real fields in x/y/z order (z fastest).
The fields are the last SCF input and the old charge differences needed
after the next history shift. The pool redistributes the fields at
restart, so rank count need not be preserved. This is not a portable
encoding across byte orders. Identity checks are not a substitute for
matching the original basis, pseudopotentials, input and field history.

A replay restores the potential before SCF initialization, refreshes the
Hamiltonian before reading out the stored orbitals, and does not replace
the companion at the join. Absent companions allow old seeds to retain
their original behavior. An incompatible, nonfinite or truncated
companion triggers a collective error. Restarting without the companion
does not provide the improved force continuity. The history of trial
accelerators is not part of the physical checkpoint. It may change the
next iteration count and last-place differences after restart.

For a regression check, compare an uninterrupted trajectory with an
otherwise identical run split at one MD and WFC checkpoint. Check the
join and at least the next complete MD interval separately, including
forces, positions, velocities, vector potential, occupations, coefficients
and the requested dipole or total and k-resolved currents. Repeat with
the unpacked native WFC files and a changed rank count. Test the WFC
reader with one and two ranks and the policy test under C++11.

## Parallel grids with fewer z tiles than MPI ranks

In a scalar moving run the self-consistent response must be eligible on
the entire pool. If a native automatic block choice would leave empty
slabs, reduce its z length to the largest divisor that gives each rank
at least one layer. Keep x, y, all FFT dimensions and the physical
quadrature unchanged. This applies only where the FFT depth permits
such a split. Explicit blocks, explicit grid policies, other spin
layouts and fixed sewing frames retain their own setup. Retain the
initial layer count to distinguish this case from already balanced
grids. A repaired complete xy slab needs no second redistribution to
supply a sampled trial.

A four-plane stencil may now extend past a direct neighbor. For thin
slabs, derive both periodic halo lists from global z ownership once per
layout. Exchange requested planes by the existing variable-count wrapper.
Pack successive real lines as the two components of a complex transport
element. Keep the original halo exchange for ordinary thick slabs.
The sparse exchange does not change the field fit or the 4-point
stencil radius. Tests compare values at both periodic boundaries to a
whole-mesh reference.

## Conservative mixing and optional trial work

In a moving scalar run with more than one electronic step per ionic
interval and a loose threshold, changing the mixer can noticeably change
the force. Automatic fixed-occupation runs may instead use sampled
corrections **inside** Broyden. The first trial at the new geometry is
complete. Use the existing x/y half-mesh on each axis for density and
potential increments on interior trials only. The host mixer still
receives a full-length array. The eight-times-threshold rule controls
whether to request another proposal. It does not replace the threshold.
There are at most three consecutive proposals. A final full trial is
mandatory even if the proposal appears converged. Explicit prediction
disablement, incompatible grids or unavailable trial buffers retain the
ordinary full update. This is a predictor, not bitwise equivalence.

The force retains its own radial quadrature and both directions of
each density block. Its small matrix products can reuse a matching
kernel from the density plan at the same geometry. The product inputs
are always the current force-specific orbitals, potential and density.
Automatic evaluation uses fixed local gradient arrays for compatible
non-spline shells. The explicit gradient choice retains precedence.

### Worker-local BLAS in batched scalar projectors

A force block contributes the same magnitude with opposite signs to its
left atom and projector center. An error can cancel in the cell total.
With a threaded oneMKL build, nested 8 by 34 contractions with an inner
dimension of 702 or 713 have produced finite but incorrect elements.
The comparison used the actual ket and packed density from one call,
with a direct contraction as the independent reference.

The batched scalar projector code sets the local oneMKL thread count to
one on the worker doing the contraction. Row and center parallelism is
preserved. Both the Hamiltonian and the derivative use the same scope,
independently of the automatic TD driver. On exit it restores the previous
local setting, including zero for inheritance. No dimensions, materials,
or input parameters select this safeguard. Other BLAS backends keep their
existing behavior. The separate solver guard for dense propagation remains
in effect.

Check both the initial force and the force after moving the atoms. Compare
individual components, including the nonlocal projector contribution.
The ProjectorBlas regression checks the two observed shapes, an alternate
row partition and nested restoration on OpenMP workers.

### Output lifetime across electronic and ionic steps

On the automatic single-pool MD path the last runner finishes all current
records before force evaluation. A helper can close the per-k streams
during the last force. It performs no MPI operations. The owner assists
with outstanding slots, waits for the helper and checks all ranks inside
the original MD timer. Early termination keeps the ordinary close path.

For scalar automatic runs, accepted interior steps with contracting or
host-mixed trials can hand off a private copy of a gathered density backup.
A later write, including a synchronous endpoint, must first join the prior
write before opening the same restart path. The force scope joins any
remaining work. Trial and replay writes keep their
synchronous boundaries. An I/O failure on the single-pool TD path is
reported even if the next electronic step is ready to replace the data.
Check the density file, per-k currents and per-band records after moving
ions with both one and several electronic steps per force.

### Restart identity and consistent charge reads

For ordinary binary, single-pool hybrid-gauge TD restarts, compare each
saved Cartesian k vector with the current k vector before scattering
coefficients. All readers agree on success. The old overload remains
available for ordinary initial-state readers. A change in task ownership
does not change k order. The fixed-sewing and representative paths have
their own mapping conventions and do not opt in to this comparison.
Ordinary moving-basis restarts additionally check that the electronic
clock equals the ionic step multiplied by estep_per_md. The comparison
uses the actual two files, independent of how often they are written.

The binary density reader validates the record markers, component count,
finite values and length before publishing the new state. File-order G
indices are translated through their physical Miller labels. All ranks
receive the same label array before building their local lookup. The
intersection with a different valid cutoff is retained. Missing modes
are zero, as are missing spin components. The collinear-to-spinor
conversion transfers the second component to the z channel. Truncated
input, duplicate in-grid labels, excess spin channels and invalid
destinations report failure collectively. The caller retains standard
cube-file fallback. A structurally valid density cannot establish that
all other files come from the same physical state.

### SCF energy criterion and forces

With a positive scf_ene_thr, evaluating the energy of the output density
can already update the effective potential before the final convergence
decision. Preserve the potential entering this iteration. After the
usual update and synchronization, a converged iteration exposes the
final minus input potential to the SCC force. Rejected energy probes do
not leave a valid SCC correction. Predictor stages keep their own
contract. With the energy criterion disabled no potential grid is
copied for this purpose. A saved correction from an older program is
not retroactively recomputed.

Exercise ReadWfcNaoTest against an ordered, permuted, shifted and short
list, ReadRhogTest with more than one MPI rank, and the two
PotentialNewTest.EnergyProbe regressions. A restart trial should compare
per-atom forces before and after changing the distribution and verify
all occupied and empty band records, not only the integrated charge.

### Contracting s, p and d force gradients

For an ordinary scalar force tile whose images all carry two s shells,
two p shells and one d shell, keep the three coordinates, five radial
derivatives and three nonconstant angular scales per point. The original
four-point value and derivative stencil and the cutoff test are shared.
For a solid harmonic R of degree l, the gradient of f(r)R/r^l is

    (f' - l f/r) R r_vec / r^(l+1) + f grad(R) / r^l.

The directed density product supplies the orbital coefficients. Apply
them to the solid harmonics before expanding the three components. For
the contracted quadratic Q, Euler's identity gives 2Q = r_vec . grad(Q).
The weight appears in the input orbitals exactly once. Neither the
potential nor the value of an orbital enters a denominator. Use actual
coordinates for the angular part and the original lower bound for the
radial distance.

Tiles with other shells, spline interpolation, point-major layouts and
explicit derivative overrides keep their existing implementations. The
summation order may differ in the last bits. Compare all force components
and use the native local-force check when adding another shell shape.

### Publishing paired checkpoints

For an accepted final substep that saves both the ordinary scalar
moving-basis state and the ionic checkpoint, the master rank can close
the packed wavefunction temporary file during observations and force
evaluation. MPI gathers and file publication stay on the calling
thread. The background worker owns the writer and its buffers. It never
calls MPI. Rank agreement on eligibility uses the archive layout vote.
A failed thread launch closes the same temporary file synchronously.

For eligible PBE runs the gathered scalar charge uses a separate file
in the target directory. Only the main thread replaces the checkpoint
after a successful close. Without a pending archive this join precedes
the usual field marker. With a pending archive the force scope first
joins the charge, then publishes the archive, then replaces the field
clock. All ranks check the result between publications and before
the integrator writes ionic state. The archive and field roots need
not be the same. The field manager must still be at the recorded step.
Startup, replay, intermediate wavefunctions and loose files keep their
existing synchronous wavefunction path.

Individual replacements do not provide a transaction across the entire
output tree. Use a complete matched generation and verify the clocks,
ordered k coordinates, density state and restart seam. Ignore failed
runs until the source of the failure has been established. Timings
include the final wait inside the MD driver.

## Scalar inverse transform

In the scalar workspace path, direct inverse transforms keep the original
complex products, phase factors and local k order. The first tile owns
all entries of the real feedback buffer and replaces old contents. Later
tiles accumulate real parts in order. Empty owners contribute zeros.
Plane transforms, spinor Pauli conversion and sampled probe transforms
keep the full complex accumulator. No derivative of a moving orbital,
connection or matrix from a previous geometry is reused by this change.

## One early residual on an aligned slab

Ordinary scalar motion with one electronic step per ionic step can use
an interlaced trial with the automatic recycled secant solver. The current
geometry must have an unchanged, complete xy slab whose global mesh,
local z start, depth and element count match the density FFT on every
rank. An explicit grid, fit or sampling schedule retains its own policy.
The existing loose-threshold and other spin routes keep their selection.

The first iteration computes a double-precision reference. Only if that
residual exceeds 1000 times the input threshold and a third iteration is
available may the second iteration use an increment on the all-even and
all-odd sites. The factor reserves three decades of potential rapid
contraction. It changes neither the threshold nor the convergence test.
The sampled result can suggest an input even when its reported residual
is small. Only a full iteration may finish the step. The third and any
later iterations run on the original full grid.

The within-step fit can use the trial to guide its next input. A separate
history stores differences between consecutive full measurements for a
later step. For example, when iteration 2 is sampled, the first exported
difference spans iterations 1 and 3. Only this history can be recycled.
The trial works with a fresh full reference even after a restart with no
past secants. No predictor state is added to the checkpoint format.

Compact panels store the selected columns once in the precision of the
residual products. Full evaluations still use the original double
columns. Prefix counts map support intervals to selected rows, including
empty intersections. Buffers expire at the electronic step boundary.

## LCAO block ownership for spinors

Spinor atomic orbitals use adjacent components (2i, 2i+1). The overlap,
kinetic energy and overlap-gradient kernels address these components
together. With more than one rank in the diagonalization communicator,
a block boundary between the two components can cause an incorrect
matrix element or an out-of-bounds write.

The LCAO grid initializer keeps the automatic block sizes. For a positive
odd explicit nb2d in a distributed nspin=4 run, one becomes two and a
larger odd request uses the adjacent lower even width. A single-rank
communicator retains the requested width. The input file remains unchanged.
The running log reports an adjusted explicit width.

Before allocating wavefunction descriptors, every rank uses the same
global counts of basis blocks and band blocks to decide on the existing
minimum-width fallback. When even that width leaves a process column
empty, use fewer MPI ranks and more threads per rank. A smaller block
cannot keep spin partners together.

The parallel orbital tests check the actual atom-local indices, including
13 spatial orbitals per atom, odd and even requests, an isolated communicator,
automatic thresholds and too few bands for the minimum block.

## Full spatial density on tiles of 64 points

On AVX-512 builds, the default mixed-width scalar path can regroup a
64-point tile when each image has 13 spatial orbitals. For each group
of 16 mesh points, one worker transposes the orbital values into its
own scratch, then accumulates all contributions to each right image
before contracting with its orbitals. Each pair uses the original
row interval. Masked loads clear both partial ends. A diagonal pair
still uses the original packed triangle and the full mesh. No density
or orbital values persist across calls.

The scratch holds 16 doubles per local tile column, sized for the
largest tile on the rank. If unavailable, the existing product handles
the tile. Mixed atom widths, point-major alternatives, explicit density
kernel requests, residual trials, and builds without AVX-512 retain
their original paths. Force and potential integration are unchanged.
ABACUS_RT_GRID_TRACE reports tile counts and bytes per worker.

## Real scalar feedback within an electronic interval

An owner can send replacements for an already replicated H(R). Automatic
selection requires a single real channel with at least 65536 elements,
a nonempty direct k tile on every rank, and both interval optimizations.
Checking, sewn or representative calculations, a plane transform on any
rank, or explicit bank or interval settings keep the original exchange.
The first trial is dense. Later trials check the graph, compare owner
chunks by bytes (including signed zeros), and exchange disjoint spans of
absolute values in rank order. A dense trial on any rank, including
metadata cost, selects the full exchange everywhere. Validate all spans
before changing H. A fresh ZoneStep starts with no retained local values.

Bind the fixed part of the Crank–Nicolson right side using the existing
interval solver. Keep the connection term, overlap, k weights,
orthogonalization and both endpoint phases. The real density output of
a direct scalar interval with fixed right side is the real part of D z.
Pack the real and imaginary columns of D and the real and negated
imaginary columns of z into a real matrix product. Only the first tile
overwrites the output. Subsequent tiles accumulate in double precision.
This changes rounding order. Complex density requests and sampled
indices retain the complex contraction. Scratch for phases is allocated
at bind time, outside parallel loops. No trial operator, phase packing
or right side survives transport to a new geometry.

RT_ZONE reports scalar_interval and, for a sparse exchange, changed_h
in elements including chunk padding. RT_SCF_SUMMARY reports the actual
threshold and mixing route, counts panel proposals and marks the last
trial. The initial flag denotes ground-state SCF, not every q=0 replay.
A direct mixer can use fitted responses even with zero panel proposals.
RT_SCF and RT_SCF_FIT give the response strategy when applicable.
Acceptance is unchanged. To assess forces, compare both mixers at
equal tolerances to a tighter trajectory from the same seed and field.
Report geometry differences and distinguish residual convergence from
force accuracy.

### Mobile-ion controls and Gaussian continuation

`ABACUS_RT_KEEP_RAW_FORCE=1` retains the assembled LCAO force after
symmetry and before subtraction of the arithmetic mean for ordinary
mobile TD MD. Omit it or set it to 0 for the original gate/efield-aware
rule. The first force writes both decisions as [TD10_FORCE]. The policy
affects the actual velocity kick. A continuation must use the parent
policy. Do not compare trajectories with different force definitions as
a timing regression. This switch does not add terms to the force.

Positive-step scalar automatic moving checkpoints with Gaussian
occupations use RTD3. After the 11 native 32-bit header integers, store
the two dimensions of wg, sigma, the frozen smearing energy correction
and Fermi level, followed by the row-major double weights. The remaining
layout follows RTD2. The reader checks the binary orbital occupations
and restores the two ground-state scalars before reconstructing the
Hamiltonian, charge history, energies and forces. Fixed occupations
retain RTD2. A missing companion follows the legacy restart path.
Use the RT_INPUT_RESTORED message to confirm a matched replay.

Both distributed propagation solves reduce solver status and nonfinite
coefficients within the active solve grid before publishing any result.
A useful regression compares forces and occupations at the join and
at later steps, including a run with nonzero fractional occupations.
