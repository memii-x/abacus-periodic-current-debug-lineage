# Streamed atom/angular-block trial density restoration

The reduced spatial-unitary trial path now restores each member DMK using exact
nonzero columns of the consumed sewing matrix and immediately accumulates its
ordinary-frame DMR. Full-K identity propagation retains the existing direct
`cal_dmr_td` path. Accepted WFC/DMK, EDMK, forces, Berry and their dense reference
restoration APIs are unchanged. No INPUT parameter or scientific setup changes.

## Mathematical contract

For stored $Q=\overline C W C^T$, the algorithm applies
$Q_f=M^T Q_r\overline M/m_r$. Exact identity members copy and scale by $1/m_r$.
For other members, the actual matrix provides the atom permutation and angular
shell support, including all finite-A, fractional-translation and Bloch phases.
There is no sparsification tolerance, assumed operation id, or removal of tiny
nonzero elements. Dense matrices remain mathematically supported, though they
provide no sparse-kernel performance benefit. The dense GEMM public APIs remain
available as an independent differential oracle.

The contraction first forms only the locally requested columns of
$Q_r\overline M$, then the locally requested rows of $M^T$ times that temporary.
The distributed representative Q is gathered once per nontrivial star and spin.
Only one representative Q and one member output are live at a time. Exact
identity-only stars require no Q gather. Snapshot nonzero M entries are packed
and exchanged in bulk once, shared across spin channels. The pattern/values are
re-read from the actual current snapshot; this first implementation deliberately
avoids a persistent mutable sparsity cache that could outlive a supplied frame.

DMR accumulation uses the production `build_kphase` convention:
$\exp(+2\pi i k\cdot R)$ multiplied by the supplied hybrid-gauge phase map.
Q already includes normalized occupation/k weights; the stream does **not** add
$1/N_k$. It divides by the star size once, in restoration. Output atom-pair blocks
retain the native row-major DMR convention and real/complex scalar handling.

## Ownership and failure behavior

`DensityMatrix(..., DmkAllocation::None)` is an explicit DMR-only owner; existing
constructors retain their allocation semantics. `UnitaryDmrWorkspace::refresh_stream`
reuses shape/layout allocations and stores no full-grid DMK. It invalidates on a
producer failure and marks DMR ready only after every unique member was received.
The solver imports the completed DMR before advancing its trial source version.
No result from an incomplete stream is imported into the solver's live density.

Layout, source/frame, point/channel consensus and finite phase validation happen
before restoration collectives. Frozen source weights retain dimensions,
nonnegative/finite and cross-rank equality checks. Sewing snapshot stale A/step/
generation/layout checks remain in force. Snapshot matrices are validated before
exchange. Empty/rectangular local blocks participate in the same collectives and
supply an empty local output when appropriate. Variable-size exchanges use
`Parallel_Reduce` wrappers with count/displacement overflow guards.

`RestorationWorkCounts` reports executed identity, block and dense members,
representative Q gathers, snapshot nonzero entries and peak density scratch
complex elements (Q + local-column temporary + member output). Sparse M metadata
and the pre-existing dense snapshot storage are separate from that scratch count.
Streamed members issue no dense restoration GEMMs. Timing phase
`restore_dm_dmr_stream` includes restoration, exchange and DMR accumulation;
it must not be compared to restore-only timing as if the workloads were equal.

## Focused verification

The `MODULE_CELL_SYMMETRY_rotation_k` differential tests compare the stream with
the unchanged GEMM oracle, including complex spin channels, exact identities,
rank-local malformed matrices/routes and real p/d basis matrices constructed by
production geometry/angular rotation code. The p/d quarter-turn case includes a
non-self-inverse operation and atom permutation. Existing Cartesian hopping and
finite-A glide independent coefficient/force/current checks remain enabled.

`MODULE_ESTATE_dm_cal_DMR_test` compares the entire finite-A streamed workspace
against the owning dense DMK → native DMR chain for real and complex DMR and two
spin channels across repeated changing A/source frames. It verifies empty DMK
storage and allocation reuse, with negative tests for missing/duplicate members,
nonfinite points, cross-rank point count/channel differences and frozen-weight
mismatch. The finite-A glide coefficients supply an independent analytic oracle;
matching two implementations alone is not the acceptance argument.

At first validation, both full focused suites passed with 1 and 2 MPI ranks
(21 symmetry tests and 48 DMR-chain tests). Native solver translation unit also
compiled from the same changed headers. Tests used `OMP_NUM_THREADS=1` and
`OPENBLAS_NUM_THREADS=1`. The legacy `check_workspace` fixture fails/hangs with
3 ranks in both the baseline binary and this build; its exception was reproduced
with the baseline and was not hidden by altering references. The 3-rank symmetry
suite passes and exercises zero local columns for the two-AO fixture. Larger-rank
empty-block tests should select supported fixtures or use the production-shaped
integration suite.

## Performance scope

The opt-in `DISABLED_SyntheticIdentityKernelBenchmark` now includes an explicit
DM-only sparse stream/GEMM comparison with alternating complex 3/5-wide unitary
supports, 436 AOs, 112 bands, 84 representatives and 140 full members (84 exact
identity, 56 nonidentity). Correctness is checked before timing. Initial runs:

| MPI ranks | Dense DM seconds | Block stream seconds | Kernel ratio |
| --- | --- | --- | --- |
| 1 | 2.39437 | 0.352491 | 6.79 |
| 2 | 1.28004 | 0.133430 | 9.59 |

Counts were 56 Q gathers and 103376 sewing nonzeros per call; density scratch was
570288 complex elements at rank 1 and 380192 at rank 2. Timing includes source
validation, sparse extraction/exchange and restored member delivery. This is a
synthetic restore-only comparison; it does not establish a material wall-time or
SCF/RT speedup. Full stream-DMR timing and a published production binary require
separate validation. No SCF, RT or server job was launched for this change.
