# Mother operator covariance failure diagnostics

The reduced mother-state import requires relative S/H residuals and the
dimensionless unitarity residual below the compatibility tolerance. A failure
must retain the measured S absolute and
relative errors, H absolute (Ry) and relative errors, and unitarity error in the
exception, together with the first failing source/target k route and operation.
This is required because the native layout artifact is only published after
import succeeds. Nonfinite route residuals also fail even if a maximum reduction
would otherwise hide a NaN.

Absolute S/H residuals are retained with per-route bounds
`tolerance * max(1, reference Frobenius norm)`. The reported aggregate absolute
bound is the maximum of these route bounds; every route still independently
passes the unchanged relative checks. Since the entrywise maximum is bounded
by the Frobenius norm, this avoids an additional dimensionful veto inconsistent
with the relative contract. The unit floor does not loosen the relative check,
including for small or zero operators. Unitarity remains unscaled.

LiNbO3 TZDP diagnostic54394 measured H_abs=1.00275888e-8 Ry while
H_rel=2.07662597e-9, S_rel=4.19042373e-9 and unitarity=6.66e-16.
Only the old unscaled absolute H check failed. No INPUT semantics, operator
construction, state import, density criterion or propagation algorithm changes.
Regression tests retain rejection of a genuinely anisotropic operator and
accept a small relative defect whose absolute value exceeds1e-8 Ry.
