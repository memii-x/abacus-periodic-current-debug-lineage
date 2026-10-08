# Const unitary stored-density measurements

These measurement APIs add no INPUT switch or runtime caller and never average,
repair, or overwrite density, sewing matrices, little groups, or accepted state.
They reuse the existing `rotate_unitary_stored_dm` production implementation.
For stored density $Q=\operatorname{conj}(C) f C^T$, its action is

$$T_g(Q)=M_g^T Q\operatorname{conj}(M_g).$$

The input has representative occupation weights. An explicit positive star size
$s$ converts both residual and reference to the same per-member weight:

$$R_h=[T_h(Q)-Q]/s,\qquad R_{a,b}=[T_a(Q)-T_b(Q)]/s,\qquad Q_{\rm ref}=Q/s.$$

`measure_unitary_stabilizer_residual` verifies $h$ is in the cached representative
little group. `measure_unitary_operation_difference` requires both operations
to be cached, but has no k-star mapping and **cannot certify same-member/coset
legality**. A caller must establish that separately. The operation cache contains
chosen star operations and little-group operations; a missing alternative is an
error, never a zero residual or permission to construct a new matrix silently.

The returned coefficient-space measurements are `max_abs`, `frobenius`,
`reference_frobenius`, and `relative_frobenius` (residual divided by the input
reference Frobenius norm). Changing $s$ scales all absolute norms by $1/s$ and
leaves the relative norm unchanged. Exactly zero reference and residual return
relative zero. Zero reference with nonzero residual, nonfinite arithmetic, and
norm overflow are rejected collectively; no epsilon denominator is introduced.

These magnitudes depend on the AO basis. They are not physical density-operator
norms, cross-material tolerances, symmetry acceptance criteria, or proof of an
SCF instability cause. The representation matrices need not be Euclidean unitary
in a nonorthogonal AO basis. A physical metric norm would require separate
same-endpoint overlap information and the stored-density transpose convention.

Before distributed GEMM, validation checks the supplied matrix, local layout,
descriptors, cached matrices, little group, finite values, operation controls and
cache generation. Rank-common controls and routing are compared exactly. When a
production operation-cache key exists, its creation layout, auxiliary-basis
selection and spherical-rotation version must still match the current object.
This cannot verify present external geometry without receiving that geometry;
the caller retains geometry/cache lifecycle responsibility. The existing test
injection seam deliberately has no geometry key.

All reductions use the participating `pv.comm()`, never world or pool globals.
Only the validated locally owned row/column entries contribute; empty blocks
remain legal and use the existing rotation kernel's safe dummy buffers. The
communicator must be valid at entry. Its BLACS integer context handle is checked
locally against the descriptor and cache key, not required equal across ranks:
[ScaLAPACK DESCINIT](https://www.netlib.org/scalapack/explore-html/dd/d22/descinit_8f_source.html)
explicitly permits different local integer handles for the same global context.

Collective numerical/configuration failures are distinct from MPI exception
recovery. Existing distributed rotation and validation allocate local buffers;
a rank-local allocation exception is not made recoverable by a later reduction.

`SymmetryDensityCovariance.*` uses independent dense products, genuinely complex
and nonorthogonal matrices, zero/nonzero covariance, weighted scaling, explicit
synthetic $M_{\rm alt}=M_hM_g$, spin-separated calls, unchanged input/cache checks,
malformed rank-local inputs, absent operations, overflow, empty blocks at n=1,
and split-communicator norm reductions. Synthetic alternate-operation agreement
tests discrimination algebra only. They do not prove a real material's legal
cosets, group representation, runtime density covariance, or scientific validity.
Fresh build and MPI1/2/4 execution remain separate verification records.
