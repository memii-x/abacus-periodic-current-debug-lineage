# RT sewing: uniform-grid geometric diagnostic

This experimental develop-line diagnostic does not modify grids, subgroups,
weights, Hamiltonians, forces, propagation, or production defaults. It is not
an automatic grid optimizer and does not certify material accuracy.

## Convention and contract

For fractional row vectors $x'=xR+t$ and uniform nodes
$x_n=x_0+nN^{-1}$, $N=\mathrm{diag}(N_x,N_y,N_z)$,

$$
n'=nN^{-1}RN+(x_0R+t-x_0)N.
$$

`check_uniform_grid_operation` checks integer proximity of both terms, for
an integer unimodular lattice operation. The result distinguishes invalid
metadata, rotation incompatibility, and translation incompatibility, and
retains the maximum residual of each in grid-index units. It also reports a
per-axis node-index bound
$|\Delta b_j|+\sum_i(N_i-1)|\Delta A_{ij}|$ and its maximum. This bound is
an affine node-coordinate bound, not a physical observable or a time-accumulated
error estimate. Caller geometry
is not modified or silently rounded. Tolerance is explicit, finite, positive,
and less than half a grid index. Its finite tolerance is numerical screening,
not a proof of exact compatibility for approximate structures.

The determinant check uses rounded lattice entries only to validate the
lattice automorphism; actual residuals use the supplied rotation. Entries
larger than $2^{16}$ are rejected so determinant products and sums remain
exactly representable in double precision. No physical crystallographic
rotation is expected to approach this representational limit.

## Verification boundaries

Tests cover quarter translations with 24/25/28/32 dimensions; unequal axes
that distinguish $N^{-1}RN$ from the incorrect $NRN^{-1}$ convention;
non-self-inverse hexagonal C3 and inversion; shifted grid origins; coordinate
origin relabeling; wrapped translations; structural roundoff; and invalid
dimensions, tolerances, nonfinite values and non-unimodular operations.
An independent exhaustive finite-node oracle checks that transformed nodes
form a permutation, not merely that another matrix formula agrees.

These synthetic tests are not Si, MoS2, or GaP runs. A quarter-translation
example does not establish which operations a real material uses. Passing
this geometric test does not certify retained Fourier-mode closure, effective
cutoff, AO/interpolation/neighbor-shell covariance, force derivatives, physical
grid convergence, full/reduced trajectory agreement, or speedup.

## Safe subsequent integration

Use actual initialized global grid dimensions and origin, not INPUT requests
or MPI-local slabs. Current LCAO Gint constructs its mesh from
`pw_rho->nx/ny/nz` in `esolver_ks_lcao.cpp`, then uses row-vector coordinates
in `UnitCellInfo`, `BigGridInfo`, and `MeshGridInfo`; the global mesh origin
is zero. MPI big-grid offsets select ownership, not a different physical
grid origin.

Integration adds comment-prefixed records to
`td_sewing_operator_diagnostics.tsv` under the existing explicit
`td_sewing_diagnostics` opt-in only. Existing data columns are unchanged;
readers that skip `#` comments remain compatible. Records contain actual
global dimensions, zero origin, explicit $10^{-10}$ grid-index tolerance,
and original operation IDs with input/rotation/translation status and
maximum residuals. Failure to select operations reports
`grid_audit_unavailable`, never a passing certificate. Operation records also
include the three node-index bounds and their maximum. Preserve original operation IDs. Audit
all selected field-preserving operations, even in the full-BZ fixed-frame
reference whose restoration map uses identity only. Never use this report
to prune an already constructed star map.

If filtering is implemented later, do it before k reduction and prove affine
group closure before rebuilding representatives, stabilizers, stars, weights,
and routing. Recommendations must not decrease the requested resolution or
effective reciprocal coverage merely because a smaller grid is compatible.
Consistent group-invariant quadrature remains a separate research direction;
post-hoc projection of H alone is not a substitute.

No INPUT parameter, parser, default, or availability changes. This adds
advisory comments to an existing opt-in diagnostic; generated parameter
metadata is unchanged. This document specifies the output extension.

Header dependency rationale: `<array>` is required to declare the fixed
three-axis dimension argument; project Matrix3/Vector3 types are forward
declared rather than importing their implementation dependencies.
