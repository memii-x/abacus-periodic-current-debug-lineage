# Read-only RT compatible-grid recommendations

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
No INPUT registration/default/type changes are made, so generated parameter
metadata need not change.

Backend contract regression (`PWTEST.ExplicitGridRecommendationContract`)
executes real `PW_Basis_Big::initgrids` for automatic45/47/48 cubes,
mixed explicit/automatic blocks, and40x40x480/482. It independently confirms
47 rounds to48 while the selected48 and anisotropic candidates initialize
unchanged; explicitly forcing bx5 makes requested48 become50 in that axis.
The recommender rejects such a requested48 before recommending it because
48 is not divisible by the actual selected5 block. This invariant follows
from the explicit path's sole final-size operation (rounding to block multiples)
after the same block policy. Cutoff/physical convergence remains separate.
