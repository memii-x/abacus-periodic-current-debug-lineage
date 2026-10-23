# Mother operator covariance failure diagnostics

The reduced mother-state import currently requires five operator residuals below
the compatibility tolerance. A failure must retain the measured S absolute and
relative errors, H absolute (Ry) and relative errors, and unitarity error in the
exception, together with the first failing source/target k route and operation.
This is required because the native layout artifact is only published after
import succeeds. Nonfinite route residuals also fail even if a maximum reduction
would otherwise hide a NaN.

This change does not relax the numerical bound or change INPUT semantics. It
enables diagnosis of LiNbO3 TZDP job 54380 without interpreting its former generic
error as evidence that the tolerance or the sewing implementation was at fault.
