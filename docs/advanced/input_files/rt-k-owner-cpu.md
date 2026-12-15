# CPU whole-k propagation experiment

This branch adds an opt-in CPU execution path for the occupied, endpoint-metric
Crank閳ユ彉icolson solve in LCAO real-time propagation. Existing INPUT files and
restart formats are unchanged. The environment variable below is intended for
engineering comparisons on a single full-zone AO communicator.

| ABACUS_RT_K_OWNER | Behavior |
| --- | --- |
| unset or off | Use the original distributed solver. |
| check | Run both solvers for each SCF trial, compare all selected coefficients and band energies, and retain the original outputs. |
| whole | Solve each k on its owning process and restore the occupied results in the original layout. |
| dense | Use a private serial LAPACK workspace per active k and parallelize complete k points on the owner. |
| dense_check | Compare dense results with the distributed solve and retain distributed outputs. |

Set the same value on every rank before launching MPI. Unsupported or
inconsistent explicit requests raise an error. Unset the variable for the
original path. Check mode reports absolute maximum differences in the
RT_K_OWNER log record and rejects a coefficient discrepancy above 1e-9 or an
energy discrepancy above 1e-10 Ry. These are numerical diagnostics. Compare
forces, current, spin components, SCF counts and restart continuity separately.

## Eligibility and ownership

The experiment expects distributed CPU CN (td_propagator 3), full per-k
coefficient storage, a separate endpoint provider, and occupied Lowdin
orthogonalization on every trial. Each k must use the same nonempty prefix
of positive, equal-weight occupied columns. Weights may differ between k
points. The AO and WFC matrices must use compatible zero-origin square tiles,
column-major local storage, and unpadded leading dimensions. The fixed sewing
frame, tensor backend, optional moving-gauge probe, Eij printing and Gram
diagnostics are outside this path. Ordinary ionic motion in the supported
hybrid gauge retains the existing geometry and history updates.

Each trial creates a communication plan from the actual BLACS coordinates.
Scheduling a batch of up to eight points per rank bounds the number of
resident k points. Smaller tails include owners with no work. Stage H/S,
previous H/S, arrival H/S and the occupied initial coefficients are copied
before the next provider call. Every owner assembles full matrices with a
single-process BLACS grid and calls the same evolve_psi implementation as the
reference. A separate Lowdin workspace lives only for this invocation.

A second variable-size all-to-all restores the occupied AO blocks. A sum over
one nonzero contributor per k publishes selected energies. Inactive columns
and energies stay untouched. The caller must keep distinct output storage
for all points in a batch. No electronic step may be accepted before the
full sweep completes. All ranks must abandon the trial on an error.

The outer solver continues to construct and mix the density, update onsite U,
write current, evaluate force and advance the ions. A dynamics driver can
continue to use the existing MD boundary. This change adds no trajectory
replicas or time-parallel approximation.

## Validation

Build the MODULE_LCAO_evolve_selected_test target and run it with four MPI
ranks and one OpenMP thread per rank. The KOwner fixture uses a reverse
BLACS mapping, empty local occupied blocks, an uneven final batch, distinct
endpoint energies, inactive sentinel columns, and a deliberate discrepancy
on one rank. Also run an actual moving-ion restart twice with identical
inputs and rank/thread placement. Compare the complete interval from the
replayed MD frame through the next frame, including all electronic currents
and the new force. Keep initialization and diagnostic dual solves separate
from speed measurements.


## Dense CPU comparison

The dense modes require LP64 BLAS and LAPACK in addition to the eligibility
conditions above. Use one BLAS thread per worker, with at most eight
simultaneous k points per rank. For OpenMP builds of BLAS, disable nested
parallel teams. Always verify the actual thread layout on the target host.

Each dense worker receives six full matrices (stage, arrival and left H/S)
and the occupied columns of the same accepted left state. The driver passes
the electronic time step in fs. The owner converts it to atomic units once.
The private solver forms both midpoint operators, calls ZGESV, applies the
existing dense occupied metric transform in the arrival overlap, and takes
the real diagonal of the arrival Hamiltonian in the corrected states.
The stage pair is private scratch. No operator in the shared input is modified.

All ranks join each batch exchange even on a short tail. Dense mode holds
the local trial output until the entire sweep has succeeded. The caller
keeps all destination columns and band-energy storage valid until report().
The modes preserve the existing checkpoint layout, physical outputs,
global k order and host SCF cycle. A failed solve is reported collectively.
There is no automatic recovery from a broken MPI process group.

Run the MODULE_LCAO_evolve_selected_test executable with one and four
MPI processes and two OpenMP threads to exercise the analytic scalar
solution, the singular final batch, and unchanged inactive columns.

## Accepted-density current experiment

For ordinary full-grid CPU propagation with the hybrid gauge, nspin=4 and
out_current=2, ABACUS_RT_CURRENT selects an experimental evaluation path.
Use the same setting on all ranks. It does not change the stored checkpoint
or add a physical output.

| Value | Action |
| --- | --- |
| unset or off | Retain the existing current evaluation. |
| check | Write the original current once. Compare the occupied-band contraction (A), the same velocity matrix contracted with the accepted density (B), and a direct trace without constructing the velocity (C). |
| dmk | Use the existing direct-trace path on the accepted density matrix. |

Check mode compares the stored density against a reconstruction using the
same wavefunctions and occupation weights. It compares arrival phases and
post-U H/S before inversion. RT_CURRENT identifies the absolute electronic
step, accepted source version, and effective mode. Each pair reports the
largest absolute k-resolved discrepancy before cell-volume normalization,
the one-based k index and zero-based axis, and the largest discrepancy of
the three total current components after normalization. An unsupported or
mixed request can fall back to the original output. Confirm the mode and
finite diagnostics at every endpoint, including restart replay. A successful
exit alone does not establish numerical equivalence.

The direct density already includes the k and band weights. No extra
weighting or explicit transpose is applied at the host boundary. The test
must be repeated when the model, source layout or folding path changes.
Use a separate run without the extra calculations for timing.

## Paired real-space folds for the CPU experiment

`ABACUS_RT_FOLD` requires a matching explicit dense owner request when enabled on MPI builds. The
default is `off`. This experiment covers the ordinary full-zone mobile
imaginary-time-seeded PBE+U layout, complex spinors and column-major CPU
matrices. Keep the ordinary per-k path for other cases. Use single-threaded
BLAS inside each OpenMP region.

* For a comparison set `ABACUS_RT_K_OWNER=dense_check` and
  `ABACUS_RT_FOLD=check`. The regular per-k update and distributed
  propagation supply the reference and continue the trajectory. Compare
  **both** phase choices for H and S, then feed the paired blocks to the
  alternate solver. Inspect every `RT_PAIRED_FOLD` and `RT_K_OWNER` line.
  Check the accepted current separately with `ABACUS_RT_CURRENT=check`.
* For a separate timing trial set `ABACUS_RT_K_OWNER=dense` and
  `ABACUS_RT_FOLD=batch`. Select the current implementation independently.
  Confirm the effective modes and number of trials in the output.

After the first real Hamiltonian update in the SCF trial, H(R) and S(R)
must remain fixed through the k sweep. The last k update restores the
host's final matrix and cursor. Maintain the host's per-k updates for
any operator with a separate k correction, spin-dependent bank switch or
changing topology. Every trial starts with a new provider. The previous
accepted H/S at the common propagation phase, the post-convergence Hubbard
update, the current, the force and the native restart retain their own
existing lifetimes.

For each local atom pair, pack its row-major AO block at each translation
as a separate column of X. Columns of W contain the positive Bloch phase
times the existing stage phase or the independently constructed arrival
phase. Compute XW in complex double precision with the CPU BLAS connector.
Scatter into column-major local matrix blocks. No Hermitian assumption,
conjugation or spin compression is applied. H and S use their own lists
of translations. The tile size of 32 concerns memory and cache reuse only.
BLAS reduction order may change low bits. Repeat the electronic, magnetic,
force and restart comparisons when changing the layout or model.

## Reusing fixed owner operands inside one full-zone electronic step

The same MPI experiment accepts two additional `ABACUS_RT_FOLD` modes.
They require the paired full-zone provider described above.

* Use `resident_check` with `ABACUS_RT_K_OWNER=dense_check` for the full
  reference. Send every original matrix and compare all saved operands
  with their freshly gathered values at each k before reuse. The regular
  distributed propagation supplies feedback. These timings include a
  second calculation and full communication.
* Use `resident` with `ABACUS_RT_K_OWNER=dense` to exercise the short
  transfer. Compare it directly with `batch` on the same binary and
  input. Check the force, current, occupation and magnetic outputs after
  all accepted steps. A successful full check cannot validate the short
  transfer by itself.

Only the owner holds the arithmetic midpoint of stage and left S, the
arrival S, left H and selected left coefficients. Compute that midpoint
in the same order used by the ordinary dense solver. Both variable H
blocks are still gathered every iteration. The local folds still construct
S. The Crank–Nicolson operator, right-hand side, pivoted solve, Löwdin
transformation, band energies and returned coefficient layout are unchanged.
The storage per owned k is `(3 * basis^2 + basis * occupied)` complex doubles.

The electronic solver starts a fresh lifetime whenever left history is
prepared and drops it before leaving the SCF interval. Consecutive trials
require the same step, accepted source, geometry and image mapping, fields,
time step, occupations and layout. The host keeps the k sequence, geometry
and selected occupations fixed within this scope. Check the field and
source versions, batch width and rank order separately. A miss on any rank
requires a full transfer on every rank. No cache is serialized. A trial
is eligible for reuse only after all owner batches and comparisons succeed.

`RT_RESIDENT` reports one line per completed trial. `hit` indicates reuse,
while `short` identifies a two-H input transfer. The two element counts sum
actual MPI segment lengths across the group, including each rank's own
segment. They exclude the separate energy reduction. Do not interpret them
as physical network traffic. Include initial allocation, assembly, all
iterations, output and the final force in the wall-clock comparison.

## Full-zone CPU density feedback experiment

This experimental branch also accepts `ABACUS_RT_ZONE=check` or
`ABACUS_RT_ZONE=feedback`. The default is `off`. Leave the old
`ABACUS_RT_K_OWNER` and `ABACUS_RT_FOLD` options unset for both modes.
The current implementation is selected independently. The full-zone
mobile spinor PBE+U eligibility, frozen equal positive band prefix, LP64
and single-pool restrictions apply. Iteration-time consumers of a complete
wavefunction or DMK are outside this path. Use one BLAS thread per worker.

1. Check every trial with the original solver supplying feedback. The
   independent solver reads the host's actual real-space operators after
   the reference update, including both historical operators already
   transformed to the right periodic images. It redistributes the left
   occupied columns once per interval, then carries out its own matrix
   folds, propagation, Löwdin transform, energies and Pauli density.
   Compare all occupied coefficients, energies and all local real-space
   density entries before grid reconstruction. The ordinary solver still
   supplies the density used by the host.
2. Measure feedback in a separate run. Assemble H(R) through the first
   host k update and restore the host's final k cursor. Each rank keeps
   its own contiguous k range and feeds back real-space density and
   energies each iteration. Candidate coefficients stay local until the
   host accepts this step. Only then redistribute the occupied columns
   and rebuild the ordinary host DMK for current, force and history.
   Preserve the original post-acceptance Hubbard update. A terminal
   unconverged trial must never enter the legacy force-save path.

`RT_ZONE` logs the step and iteration, k count, occupied count, global
real density size and, during checks, maxima dC, dE_Ry and dDMR. A
`RT_ZONE_EXPORT` record is expected once per accepted feedback step.
The per-trial local time omits first-step setup, the initial Hamiltonian
update and accepted export. Check mode additionally executes the original
density pipeline. Use complete, matched intervals for performance.

The layout adapter reconstructs the global rectangles and integer
translations from the actual rank-local metadata. It does not assume
that H, S, their histories or the density use identical graphs. Each
rank processes up to 16 complete points at a time, accumulating complex
density over all tiles before conversion to real Pauli channels.
The initial bridge uses an all-reduce of these channels followed by local
extraction. The host owns all field, mixing, ionic, force and restart
decisions. No zone scratch or tentative trial is serialized.

## Accepted current on the k owner

The experimental CPU LP64 build supports `ABACUS_RT_CURRENT=zone_check`
and `zone` for the ordinary full-zone spinor case with the same layout
as the density experiment. The current option is independent of the
propagation option. With no option the original output path is unchanged.

The writer receives exactly one raw triplet per k. The first mode retains
the published DMK result, runs the local calculation on the same accepted
inputs and logs maximum raw and cell-normalized differences. The second
mode publishes the k-group result directly. The normal writer retains its
unit conversion, k ordering and file numbering. Unsupported requests are
visible in the existing fallback record. Verify the actual mode at each q.

Use the final wavefunction and the operator after the on-site update,
including at the restored endpoint. Import the three position banks on
their own real-space maps. The translation derivative is i R in Bohr,
using the original lattice image. For occupied columns C solve both
S Z = H C and S^H Y = H^H C with a single overlap factorization. Form the
three contractions from C W C^H, C W Y^H and Z W C^H with the actual band
weights. If every spin block in S and in all three position banks equals a
scalar times the identity exactly, move spin into the right-hand-side
index for these operators only. H and its derivatives always keep the
full spin structure. Non-scalar inputs take the full-dimensional path.

Two optional diagnostics are for isolated tests:

- `ABACUS_RT_CURRENT_TRACE=1` writes the pre-volume triplets in global
  order to standard output for offline comparison of two separate runs.
  Apply the same option to both runs. Compare the actual current output
  with the sum of triplets divided by cell volume.
- `ABACUS_RT_CURRENT_SAMPLE=1` with `zone_check` at source 1 saves a
  native binary replay fixture in a fresh working directory. The first
  group stores the shared position and H/S banks. Each nonempty group
  records its k range, columns, weights and the reference triplets.
  Require full coverage and valid hashes before replay. Incomplete
  sampling is diagnostic only. Do not use capture runs for timing.

Per-stage seconds refer to the writer process. They exclude portions of
the host such as position generation and file I/O. Compare complete
matched MD intervals for performance.

## Per-interval operators in the full-zone CPU propagation

With the independent full-zone propagation active, the optional
`ABACUS_RT_INTERVAL` accepts `off` (default), `fold` and `rhs`. Keep this
option consistent across ranks. The check and feedback modes use the
same local math. The ordinary host propagation and the accepted current
selection are unchanged.

The first trial uses the previous accepted coefficients, the transported
left operator banks and the current overlap. Fold both overlaps and the
left Hamiltonian at the current propagation phase, and the new overlap
at the arrival phase. Save the overlap midpoint M, the arrival metric and
the left Hamiltonian by local k index. Each metric can be stored in a
quarter of the entries if every folded spin block is exactly a scalar
times the identity. Expansion restores the full matrix before use. The
Hamiltonian and the CN solver retain the full spin dimension.

For every trial the k owner folds both new Hamiltonians, factors the
current CN matrix and orthonormalizes in the arrival metric. With
A = M + i dt (H_left + H_trial) / 8 and B = 2 M - A (H in Ry, dt in atomic
units), `fold` still forms B C_left each time. In `rhs` the first trial
also stores D = 2 M C_left. Each trial solves A Y = D and subtracts
C_left before orthonormalization, recovering X from A X = B C_left.
This rearrangement changes floating-point rounding. Check the original
equation before orthonormalization when testing the solver.

The owning interval ends at acceptance. New geometry, a new field step
or a restart constructs a new interval even if the layout is unchanged.
The final potential and Hubbard refresh are not supplied by the cache.
The trial log identifies the first assembly and subsequent reuse.
Element and compact metric counts refer to the writing k group only.
Always include the cold trial and the final cleanup in timing.

## CPU real-space Pauli panels

The opt-in experimental grid path is independent of the k solver. Set
`ABACUS_RT_GRID=panel` for BLAS or `ABACUS_RT_GRID=xsmm` for optional FP64
small-matrix kernels. With no option the previous grid path is unchanged.
The CMake option `-DABACUS_GINT_XSMM_ROOT=/path/to/libxsmm` selects a
local installation with include/libxsmm.h and lib/libxsmm.a. No library
is downloaded or installed by the build. Without this option, or when
dispatch returns no kernel, the same panels use the CPU BLAS. The plan
record reports the selected backend, not a count of generated kernels. RT_GRID reports actual non-null dispatches and total pairs separately for density and potential.

Use this experiment on a non-Gamma spinor grid with all four Pauli
components, CPU FP64 and symmetric density. The diagnostic option applies
to compatible grid instances in the process. Ordinary scalar, GPU and
asymmetric density kernels and force gradients keep their existing paths.
When the real-space layout lacks a required opposite image, use the
existing general implementation.

An instance of GintInfo owns packed spatial orbitals, local mesh indices
and the common support window for each atom-image pair. Rebuilding
GintInfo for moved atoms replaces the whole plan. Only relative matrix
offsets are retained. No density, potential or integral from an earlier
trial is reused. Storage for orbitals scales with the number of local
mesh points times the number of supported spatial orbitals per block.

For density the gathered spin block is read as a matrix with four times
the target width. Use the same lower spatial triangle on each diagonal
spin component as the existing symmetric multiply. Count off-diagonal
image pairs twice. Local potential uses physical atom order instead.
Each worker accumulates contiguous four-component tiles, then combines
its sums with the others and restores the transposes of opposite
same-atom images. The normal spinor assembly and MPI remapping still run.

Measure complete ion intervals including geometry setup and redistribution.
The rank-local operator replays omit that setup and cannot establish the
trajectory speedup.

## Trial density prediction within one geometry

For the experimental mobile four-component CPU feedback path with onsite U,
set `ABACUS_RT_PREDICT=trace` for first-iteration measurements or
`ABACUS_RT_PREDICT=joint` to also change the first guess. It is off by
default. Set the same environment on every process.

The history lives on the runner stack for a single ion interval. After
three consecutive accepted steps within that interval, the next first
guess uses 3 X(t) - 3 X(t-1) + X(t-2) for both the four normalized mesh
fields and the real Pauli DMR. Each DMR includes its own arrival phase.
The two guesses are extrapolated independently because renormalization
is nonlinear. The usual charge extrapolation still maintains its native
history and structure factors. The host renormalizes and makes the
potential from the guess before saving the first input density. The
onsite projection reads the guessed DMR. The first propagation replaces
that DMR and all later iterations use the existing feedback code.

The predictor does not replace the accepted wave functions, the left
Hamiltonian and metric, the field clock, or the final onsite projection.
No polynomial history is saved at an ion boundary. Replay and response
workers do not use it. INPUT and restart formats are unchanged.

RT_PREDICT reports the four first-trial L1 residual contributions and
the Euclidean distance between the first projected onsite occupation and
the final accepted occupation. The latter is a diagnostic. The original
density convergence criterion and the mixing scheme are unchanged.
A different first guess can change the stopping iteration and the final
observables within finite SCF tolerance. Evaluate those differences before
using this experimental mode.

## Occupied overlap force at the mixed-gauge endpoint

`ABACUS_RT_FORCE=zone` enables a CPU LP64 experiment for the ordinary
full-zone feedback path. The switch is off by default. Keep the same
setting on all ranks. It changes only the overlap term for four spin
components in mixed gauge. Fixed-frame overlap observers, other gauges
and unsupported modes use their original implementation.

Take the endpoint field, electric field in Ry units, three real overlap
gradients and the occupied wave functions from the force call. Use the
first k to assemble the endpoint and leave the host cursor at the last
k. The real-space banks keep their individual translation lists. For a
translation x in bohr, the partial time derivative uses the real factor
E dot x multiplying the same phase as the gradient. No imaginary unit
or intracell displacement enters this factor.

For a coefficient matrix C and weights W, solve S^H Z = H C. Form
L = C W Z^H and Q = C W C^H. For each axis, reduce the real diagonal of
2 L G - Q P by atom, with G the folded gradient and P its folded partial
time derivative. Neither H nor S is assumed Hermitian. When S and all
three gradient banks have exactly identical diagonal spin blocks and
zero spin off-diagonals, combine the spin columns in the same products.
H always retains the full spinor form. Only the assigned k points are
processed locally. The force reduction uses the AO communicator.

Set `ABACUS_RT_FORCE_TRACE=1` for a matched comparison. Each line gives
the electronic step, total overlap force per atom, then contributions in
[k][atom][direction] order. With the fast path off these are increments
of the original accumulated diagonal and include rounding from the
subtraction. The original reduction supplies the reference force.
The trace is optional. No INPUT option or restart record has changed.

## Equal-weight metric transform and plane folds

On the experimental full-zone CPU path, `ABACUS_RT_INTERVAL=series`
selects the same interval cache as `fold` and a fast equal-occupation
Löwdin transform. `planes` selects local FFTs for the two Hamiltonian
folds. `planes_series` requests both. Other modes and the existing
INPUT and restart formats are unchanged.

For each trial the Gram matrix is computed with the actual arrival
overlap. The series is eligible when the Frobenius norm of the raw
Gram matrix minus the identity is at most 0.0005. The Hermitian part
of that difference, E, has no larger spectral norm. The polynomial is

    I - E/2 + 3 E^2/8 + E^2 (-5 E/16 + 35 E^2/128).

At this radius the neglected inverse square root tail in spectral norm
is bounded by (63/256) r^5 / (1-r), less than 7.70e-18 in exact
arithmetic. Both matrix multiplications reuse the local workspace.
Otherwise call the original spectral transformation with the original
Gram matrix. The occupied columns are still orthonormalized on every
trial. Unequal occupations do not enter this experiment.

For complete x-fast rectangular planes inside a k owner, collect each
atom-pair block in Fourier bins after applying the full image phase of
the first point of the plane. Use an unnormalized positive-sign FFT for
the in-plane increments. A collision of two images never replaces the
individual stage and arrival phases. The temporary plane holds two
complex matrices per k. Its stage is consumed in place and both are
rebuilt on every trial. Irregular or split planes that fail the local
geometry check use the ordinary fold. The density back transformation
and the other real-space operators use their existing maps.

The per-trial trace records the actual plane coverage and, when requested,
the series hit count and largest pre-orthogonalization raw Gram defect.
Use complete wall time to include plan construction and reductions.
