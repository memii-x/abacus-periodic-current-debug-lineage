# CPU whole-k propagation experiment

This branch adds an opt-in CPU execution path for the occupied, endpoint-metric
Crank鈥揘icolson solve in LCAO real-time propagation. Existing INPUT files and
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
