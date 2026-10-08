# Actual-map cubic matrix-jet reference

2026-10-09. Exploratory CPU/global-dense pure function, not a runtime INPUT.

## Explicit input contract

`actual_map_defect_jet` receives R and its first three true-midpoint time
derivatives, inverse R, F and its first two time derivatives, L0 and L2.
All matrices are column-major; one coordinate frame and time unit must apply.
The stage expansion is $L_s(h)=L_0+h^2L_2+O(h^4)$.
L2 is a quadratic **coefficient**, not a second derivative or an endpoint value.
The provider does not infer physical derivative provenance from timestamps.

Root jets must be Hermitian, R positive definite, inverse R consistent, and
physical F jets anti-Hermitian. K itself need not be anti-Hermitian. Invalid
shape/nonfinite data or inconsistent leading coefficients throw; inputs are
const and no accepted history exists inside this function.

Let $R_j$ denote true time derivatives. Polynomial coefficients are

$$R_+=\left[R_0,R_1/2,R_2/8,R_3/48\right],\qquad
R_-=\left[R_0,-R_1/2,R_2/8,-R_3/48\right].$$

Generate the inverse polynomial with $B_0=R_0^{-1}$ and

$$B_j=-R_0^{-1}\sum_{i=1}^{j}(R_-)_i B_{j-i}.$$

The coefficient Cayley polynomial is
$[I,L_0,L_0^2/2,L_0^3/4+L_2]$. Ordered, noncommuting polynomial products give
$M_0$ through $M_3$ of $R_+\operatorname{Cayley}(hL_s)R_-^{-1}$.
Require $M_0=I$, $M_1=F$, and $M_2=F^2/2$ under explicit relative/mixed tolerance.
The extracted physical defect is

$$K=M_3-\left(F^3/6+\ddot F/24-[F,\dot F]/12\right).$$

No symmetrization repairs K, L0 or incompatible F. Checks of M0/M1/M2 cannot
prove L2 or higher derivatives are physically correct; an incorrect L2 still
changes K. Such provenance remains a required caller audit and omission control.

## Verification

Fresh focused C++11 CMake/CTest passes 31 actual GTests: previous25 plus6 here.
The six cover scalar exponential-metric cubic, noncommuting moving-frame BCH
coefficient, noncommuting time dependence in an identity frame, arbitrary
noncommuting polynomial root jets approaching an independently evaluated CN
local limit, extracted K feeding the low-rank actual-map adapter with global
density order4, and invalid/inconsistent jet rejection. Existing raw/control,
multioccupied, connection and solver tests remain green.

Evidence outside source Git:
`analysis/quasistatic-defect-theory/cpp-kernel-20261009-general-jet/verification.json`.
Actual RUN/OK counts, source before/after hashes, build HEAD, commands/logs and
four unit binary identities are frozen. This is not a complete ABACUS build,
native full-project AddTest configuration, MPI, actual operator-response,
history-noise, fractional occupation, material or performance acceptance.
Header array/vector/complex includes are needed by owned complete value members;
no user-visible INPUT metadata changes occurred.

This extractor deliberately constructs full matrix polynomials using many
GEMMs and owns full-size temporary matrices. It is a correctness reference,
not an acceptable-cost production promise. A future K-on-occupied-columns
action implementation must be checked against this full oracle before replacing
it; caching field-only metric jets across physical SCF iterations requires
exact geometry/A/time identity, not approximate timestamp matching.

## Next: actual overlap/physical operator jets

Read-only source inspection confirms `TD_info::set_A_prop` constructs
`phase_hybrid=exp(i A dot R_cart)`, where $R_{cart}$ includes lattice scale.
`folding_HR_td` multiplies each real-space block by that phase and the k phase.
At fixed ions, for $x=E\cdot R_{cart}$ and $\dot A=-E$, the phase derivatives are

$$\dot\phi=-ix\phi,\quad
\ddot\phi=(-i\dot x-x^2)\phi,$$

$$\phi^{(3)}=(-i\ddot x-3x\dot x+ix^3)\phi.$$

These are exact for the inspected fixed-ion phase expression; varying geometry
or real-space operator blocks add other product-rule terms.
`folding_partial_HR_td` is an A derivative with multiplier $+iR_{cart}$.
`folding_partial_dot` instead appears in `force_rt_overlap.cpp` and multiplies
by $E\cdot\mathrm{dtau}\,lat0$ without the $-i$ time-derivative factor.
For the matching lattice-only displacement this resembles $i\dot S$, not
$\dot S$; do not reuse its name as a time-derivative contract or modify this
force path based only on this observation.

An exact root-jet provider from S time jets must solve successive Sylvester
equations with the same R:

$$R\dot R+\dot R R=\dot S,$$

$$R\ddot R+\ddot R R=\ddot S-2\dot R^2,$$

$$R R^{(3)}+R^{(3)}R=S^{(3)}-3(\dot R\ddot R+\ddot R\dot R).$$

Next implement and test this root-jet chain, then a fixed-ion folding derivative
provider with explicit endpoint/stage A and smooth field jets. Do not conflate
the force derivative helper or arbitrary stage-only A file with these jets.
Physical Hartree/XC/EXX response and accepted-state derivative history still
need separate source-level contracts; no production caller has been wired.
