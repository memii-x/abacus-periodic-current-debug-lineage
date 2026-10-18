# Fixed-sewing propagation timing breakdown

`td_sewing_timing true` enables the existing read-only TSV profiler. This change
adds detail rows, not a new INPUT setting, numerical backend or default. It does
not change propagation formulas, occupations, repair frequency, SVD or EVD calls.

## Measurement contract

- Every k-loop boundary reads only the local steady clock. There are no new
  per-k messages, barriers, reductions or output records.
- The existing end-of-iteration AO-communicator reduction includes the complete
  fixed-length detail array. Ranks with no local sample contribute zero, including
  equal-occupation branches that never perform weighted SVD.
- The writer is explicitly provided; it need not be world or BLACS rank zero.
- `elapsed_ms` remains wall milliseconds. The 15-column TSV schema and all old
  row names are retained. New dotted names describe inclusive subphases: a parent
  already contains its children. Do not sum both levels.
- Rows report componentwise MPI maxima. Different rows can have different slow
  ranks, so even disjoint row maxima need not sum to the total.
- Disabled profiling performs no clock reads. Destructor-based scope completion
  does not communicate or write. The profiler does not cache numerical results.

## Existing outer stages

The existing `hamilt2rho`, `update_pot`, trial-density and accepted-state scopes
continue to distinguish setup, propagation, density construction, mixing,
potential/output, restoration and endpoint publication. Their separate `total`
rows are not an additive program-wide timeline. Regular ABACUS function timers
remain the source for whole-program force, current and Berry consumer costs.

## Propagation detail rows

All names below start with `propagation.`.

| Parent / row | New detail | Meaning |
| --- | --- | --- |
| `validation` | `fixed_frame` | Frame compatibility, phase checks and existing rank-consistency reductions |
| `buffers` | none | Main H/S/energy-H and propagator vector setup, copies and zeroing; not every temporary allocation |
| `frame_transform` | `setup` | Local phase indexing, vectors and historical H/S copies |
| `frame_transform` | `current_operators` | Current H/S diagonal-phase and connection transformation |
| `frame_transform` | `history_operators` | Historical H/S transformation |
| `frame_transform` | `endpoint_operators` | Endpoint H/S copies, phase indexing and transformation |
| `frame_transform` | `to_fixed` | Previous-coefficient copy and physical-to-fixed row-phase transformation |
| `frame_transform` | `to_physical` | Endpoint-coefficient temporary copies and fixed-to-physical transformation |
| `eigensystem` | `workspace_agreement` | Existing collective agreement on missing EVD/SVD workspace queries |
| `eigensystem` | `workspace` | EVD workspace preparation, including queries only on a miss |
| `eigensystem` | `decomposition` | Actual PZHEEVD call, excluding workspace query |
| `eigensystem` | `checks` | Existing EVD status/eigenvalue checks and their reductions |
| `eigensystem` | `inverse_half` | Eigenvector scaling and construction of the Gram inverse square root |
| `weighted_svd` | `build` | Gram square-root GEMM and occupation-column weighting |
| `weighted_svd` | `workspace` | SVD buffer setup and workspace query only on a miss |
| `weighted_svd` | `decomposition` | Actual PZGESVD call, excluding workspace query |
| `weighted_svd` | `checks` | Existing SVD INFO consistency reduction |
| `weighted_svd` | `rotation` | Two GEMMs constructing the polar rotation and final correction |

The existing `history_fold`, `endpoint_phase_table`, `endpoint_fold`,
`hamiltonian_fold`, `selected_transfer`, `solve`, `gram`, `orthogonalize` and
`band_energy` rows retain their meanings. `solve` includes midpoint assembly and
the existing propagation solver; it is not a new factorization or eigenproblem.
Scope destruction, small gaps and uninstrumented code remain in outer totals.

## Comparing old and new paths

Old ordinary full-k propagation already constructs the Gram matrix, diagonalizes
it and applies a Loewdin transform. The later unequal-occupation repair adds one
SVD and three occupied-space GEMMs; this is not an intrinsic requirement of
fixed-frame sewing. Full-BZ identity maps bypass general star-restoration GEMMs.

The historical `2693557` ordinary path prepares historical endpoint matrices
before the printed GE iteration timer starts. The current fixed-frame path does
that work within `hamilt2rho`. Compare matched total cycles and retain the
`history_fold` row instead of interpreting the GE difference alone as added work.

## Verification scope

Focused tests cover nested inclusive scopes, rank-local samples, a non-root
writer, complete zero rows, disabled profiling and distributed write failure.
The occupied-kernel and fixed-frame CN fixtures compare profiling on/off WFC and
energies, including reversed BLACS grids and empty selected local blocks.
Material short gates and long trajectories require their own source/binary/input
identities; unit tests do not certify material accuracy or end-to-end speedup.
