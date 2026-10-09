# Arithmetic endpoint/common-phase stage coefficient

2026-10-09. Exploratory fixed-ion/global-dense algebra bridge, no runtime caller.
Source audit: `rt-coupled-compensation-shg-stage-audit.md` and inspected
`middle_hamilt.cpp`, `td_field_manager.cpp`, `td_pot_hybrid.cpp`. Stable main
is unchanged. Mathematical and synthetic checks are not SCF/material acceptance.

## Separate the two variables

Let $t_m$ denote the true midpoint. Define $B(\alpha,t)$ as the saved time-labelled
real-space Hamiltonian blocks at $t$, refolded at the independent phase
$\alpha$. B is in Hartree, including the existing sHG field/connection terms.
Here $\alpha$ changes ONLY the refolding phase; all physical A, density, EXX and
field dependence already inside the saved blocks belongs to their t dependence.
Treating $\alpha$ as all physical A dependence would double-count terms.

For fixed ions and unchanged S blocks, inspected production averaging is

$$A_s=\frac{A(t_m-h/2)+A(t_m+h/2)}2,
\quad S_s=S(A_s),$$

$$B_s=\frac{B(A_s,t_m-h/2)+B(A_s,t_m+h/2)}2,
\quad L_s=-iS_s^{-1}B_s.$$

This is NOT averaging the two instantaneous coefficient generators at their
own A endpoints. Smooth analytic-field endpoints with $\dot A=-E$ give

$$A_s=A_m-\frac{h^2}{8}\dot E_m+O(h^4).$$

Define directional matrices
$\Delta S=\sum_j\dot E_j S_{\alpha_j}$,
$\Delta B=\sum_j\dot E_j B_{\alpha_j}$, and
$B_{tt}^{freeze}=\partial_t^2B(\alpha,t)|_{\alpha=A_m,t=t_m}$.
Then

$$S_s=S-\frac{h^2}{8}\Delta S+O(h^4),$$

$$B_s=B+\frac{h^2}{8}(B_{tt}^{freeze}-\Delta B)+O(h^4),$$

$$L_s=L_0+h^2L_2+O(h^4),\qquad L_0=-iS^{-1}B,$$

$$\boxed{L_2=-\frac{i}{8}S^{-1}(B_{tt}^{freeze}-\Delta B)
+\frac18S^{-1}\Delta S L_0.}$$

The last term has a PLUS sign from differentiating the inverse S. Equivalently
$L_2=-iS^{-1}B_{tt}^{freeze}/8-\sum_j\dot E_j\partial_{\alpha_j}L_0/8$.
This coefficient is supplied to actual-map defect extraction together with
the endpoint root/time jets. It is not itself the final compensation K, and
no universal scalar `+Edot/24` follows without reducing that full map.

## What the curvature means

$B_{tt}^{freeze}$ is the second derivative of saved blocks at frozen phase.
For a fixed field-linear connection, it includes $\ddot E_j B_{E_j}$; for
Hartree/XC/EXX it also includes the accepted-density response and applicable
functional derivatives. Existing HR already contains the field term: do not
append another connection contribution. The fully time-dependent folded B''
also contains phase derivatives and mixed terms, so substituting it for
$B_{tt}^{freeze}$ is wrong. The module cannot detect such provenance errors
from matrix values alone.

Smoothness, fixed topology/lattice, compatible frame/time units and accurately
accepted physical endpoints are assumptions. Stage-only external A samples,
field activation discontinuities, moving ions and noisy/unclosed SCF snapshots
need separate gates. Simpson interval integration has local O(h^5) error for
smooth fields; its accumulated endpoint error is a separate history issue,
not justification for replacing endpoints by arbitrary stage A data.

## Pure implementation and evidence

`common_phase_stage_jet` receives S, its inverse, B, the two directional shifts
and the frozen-phase B curvature explicitly. It checks size/finite data,
Hermitian positive S and Hermitian shift/inverse, and independent inverse
consistency. BLAS products and one LAPACK Cholesky check are used. It does not
symmetrize non-Hermitian B/L0 or modify input, global state or history.
Full-size products/checks are reference costs, not a runtime speed claim.

Independent NumPy evaluates both endpoint snapshots at their actual common
phase and solves the stage directly. For h=.16,.08,.04,.02,.01, the measured
$(L_s-L_0)/h^2$ approaches the formula with residual ratios near4. Last L2
error is 8.024e-9; omitting inverse-metric variation leaves error1.777e-3.
The model has noncommuting Fourier S/B blocks, explicit time curvature and a
field-linear block with nonzero Eddot. It does NOT supply physical SCF jets.
Frozen inputs/outputs are cross-checked by C++ tests; a zero-result scaffold
first failed the expected assertions. Fixed-metric block curvature and invalid
contracts/rejection immutability are also tested.

External evidence: `analysis/quasistatic-defect-theory/common-phase-stage-coefficient-20261009.json`
and `cpp-common-phase-stage-20261009/`. Native CMake test registration exists;
full ABACUS build/MPI/runtime/material, actual density/XC/EXX response and
accepted chronological derivative provider remain unverified. No INPUT changed.
Vector/complex header includes are required for complete owned value types.
