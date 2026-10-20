# RT compatible integration grids

## Automatic selection and pre-submission check

With `td_kpoint_symmetry=true`, automatic LCAO density/integration grids now
use the actual field-preserving subgroup before FFT, charge or operator caches
are initialized. There is no new INPUT switch. Ordinary full-BZ calculations
retain their grid behavior. Propagation/sewing formulas and the selected spatial
operations are unchanged; neither operation pruning nor full-BZ fallback is used.

The cutoff-driven backend first determines the actual base mesh. An already
compatible base is retained. Otherwise candidates may differ by at most eight
indices per axis, each axis may shrink by at most 5%, and total point count
must remain between 85% and 125% of the base. Only backend-realizable meshes
are considered, including the planned pool size and explicit `bx/by/bz`.
Rank by sum of absolute axis-index changes, then maximum absolute axis change,
then lexicographic dimensions for deterministic ties. This is nearest-mesh
selection, not a preference for the cheapest or densest candidate.

Examples with unit blocks and a 25-cube base: a quarter translation along x
alone selects 24x25x25; quarter translations on all three axes select24-cube.
Rotations exchanging axes may require coordinated changes. Backend block
constraints can change these examples; the initialized result is rechecked.

Explicit `nx/ny/nz` take precedence: all three must be supplied together.
Existing backend rounding to block multiples still applies and is not bypassed.
An incompatible explicit mesh is retained with a short warning. Automatic
selection with no candidate, invalid operation data, or a backend mismatch
exits nonzero before SCF with one short console/log message. It never expands
the search indefinitely or creates a dedicated error file.

Before queue submission, run the same binary under the planned MPI layout:

```sh
OMP_NUM_THREADS=1 mpirun -np 4 /path/to/abacus --check-rt-grid
```

Run in the case directory with the final INPUT/STRU and accessible orbitals.
Use the planned MPI rank count (KPAR=1); OMP count does not determine grid blocks.
The check reuses INPUT/STRU parsing, symmetry selection and the actual grid
backend but does not create OUT/log files, read pseudopotential matrices,
initialize FFT plans, construct an electronic solver, or perform SCF/RT.
It prints the predicted final mesh; a successful check is geometric engineering
evidence, not quadrature/observable convergence. Legacy parser errors may still
use the program's existing error handling. `--check-input` remains syntax-only;
do not combine the two check flags.

Runtime repeats the policy against the initialized base before allocating
dependent objects. After auto adjustment, explicit-grid reciprocal support and
`gridecut_lat` can differ from the cutoff-driven base: the nominal INPUT
`ecutwfc` alone does not certify unchanged integration accuracy. For matched
full/reduced comparisons, copy the selected explicit dimensions into BOTH
inputs so the ordinary full reference does not retain a different base mesh.

## Existing read-only diagnostic recommendations (retained)

Under existing opt-in `td_sewing_diagnostics=1`, the fixed-frame RT solver
reports nearby explicit-grid candidates as TSV comments. Propagation, the
chosen grid, permitted operations, and defaults remain unchanged.

The search uses the actual initialized global LCAO grid, zero origin and the
configured field-preserving spatial operations. For row coordinates it checks
$D^{-1}RD$ and $(x_0R+t-x_0)D$ against integer grid indices. Both coefficient
residuals and the accumulated node residual bound must be within $10^{-10}$.
This is geometry screening, not an AO quadrature or physical-accuracy certificate.

The advisory policy searches nondecreasing dimensions at most eight points
above each base axis, with point-count ratio at most 1.25. These bounds constrain
the report, not the scientific calculation. No automatic second search or
grid mutation occurs when the budget is insufficient. Empty candidates and
invalid metadata are reported as unavailable.

The runtime adapter reuses `PW_Basis_Big::autoset_big_cell_size` with the actual
pool process count and configured `bx/by/bz`. Only candidates divisible by the
resulting block sizes are retained, so the explicit-grid path does not round
them further. Automatic blocks can differ from the base grid. User-specified
blocks are honored. The report includes the resulting blocks. This predicts
the explicit nx/ny/nz path, not the cutoff-driven automatic FFT-size path;
it does not impose the latter's factorization restrictions on explicit grids.

Candidates are ordered by grid point count, total axis increment, then
lexicographic dimensions; the first three are reported. Volumes beyond the
backend's signed-int `nxyz` capacity are rejected. Applying any recommendation
still requires confirming initialized dimensions, effective cutoff, H/S
covariance and observable convergence. Changing grid dimensions changes
reciprocal support and the explicit path's computed `gridecut_lat`, even with
an unchanged INPUT `ecutwfc`.

The search kernel accepts a supplied backend block policy and never accesses
global input state or MPI. Runtime invocation is root-only and touches no live
mesh or cache. New header dependencies `<vector>` and `<functional>` provide
the returned candidate container and explicitly supplied backend callback.
The diagnostic itself adds no INPUT key. The existing `td_kpoint_symmetry`
description and generated parameter documentation now describe automatic
selection and the lightweight check entry above.

Backend contract regression (`PWTEST.ExplicitGridRecommendationContract`)
executes real `PW_Basis_Big::initgrids` for automatic45/47/48 cubes,
mixed explicit/automatic blocks, and40x40x480/482. It independently confirms
47 rounds to48 while the selected48 and anisotropic candidates initialize
unchanged; explicitly forcing bx5 makes requested48 become50 in that axis.
The recommender rejects such a requested48 before recommending it because
48 is not divisible by the actual selected5 block. This invariant follows
from the explicit path's sole final-size operation (rounding to block multiples)
after the same block policy. Cutoff/physical convergence remains separate.
