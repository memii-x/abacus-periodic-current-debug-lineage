# Exploratory root/connection provider and actual-map defect jet

2026-10-09. CPU/global-dense reference only. No new INPUT, runtime caller,
history state, MPI implementation, production whitening, or scientific release.

## Root derivative contract

`module_rt::metric_connection` takes explicit column-major $S$, $\dot S$,
$L_C$ and safety settings. All derivatives and generators must use the same
time unit and coordinate frame. It computes

$$R=S^{1/2},\qquad R\dot R+\dot R R=\dot S,$$

$$F=R L_C R^{-1}+\dot R R^{-1}.$$

In the eigenbasis of $S$, with $r_i=\sqrt{s_i}$,
$\dot R_{ij}=\dot S_{ij}/(r_i+r_j)$. This includes noncommuting roots;
$\dot S/(2R)$ is not the general formula. LAPACK `zheev` and existing
BLAS matrix products are used. Full-size diagonalization is a reference cost,
not a performance-approved production design.

The provider rejects invalid shapes/settings, nonfinite inputs/intermediates,
non-Hermitian $S$ or $\dot S$, nonpositive eigenvalues, failed root/Sylvester
reconstruction, and either of the following independent compatibility failures:

$$L_C^\dagger S+S L_C+\dot S=0,\qquad F^\dagger+F=0.$$

Residual norms are explicit mixed absolute/relative gates: denominator
$\max(1,\|\text{reference}\|_F)$; compatibility uses the sum of its term norms.
These engineering tolerances do not determine a material SCF threshold.
The provider does not symmetrize/anti-Hermitize the result to repair failures.
It owns only returned values and never mutates caller inputs/history.
The header's complex/vector includes are necessary because returned matrices
are owned value members; forward-declaring standard-library templates is not
a substitute. No INPUT metadata changes are needed because there is no runtime
parameter or caller.

Focused fresh C++11 CMake/CTest verification passed all 7 new tests and all
11 prior coupled-kernel tests. New tests cover analytic diagonal roots,
noncommuting complex derivatives, unitary coordinate covariance, rotating
variable-eigenvalue roots with an independent finite-difference check, bad
inputs, incompatible/missing connection, and successful/failed input immutability.
Only unitary coordinate covariance is tested here, not arbitrary moving GL
coordinate equivalence. Tests are serial, not distributed matrix verification.

## Non-exponential actual-map synthetic oracle

An independent NumPy experiment preserves the coefficient CN path and endpoint
Lowdin retraction, with $R(A)$ having rotating eigenvectors and variable
eigenvalues. It assumes a prescribed physical $F(t)$ and exact smooth field
jets, **not** density-dependent SCF or actual ABACUS folded operator matrices.

For this model,

$$\widehat L(A;F,E)=R(A)^{-1}F R(A)+E R(A)^{-1}R_A(A),\qquad\dot A=-E.$$

Its stage is
$L_s=\widehat L(A_s;\bar F,\bar E)$, with arithmetic endpoint averages for all
three stage inputs and $A_s=(A_-+A_+)/2$. Let the true midpoint values be
$A,F,E$, and put $U=R^{-1}R_A$, $L_p=R^{-1}FR$. Then

$$\widehat L_A=[L_p,U]+E(R^{-1}R_{AA}-U^2),$$

$$L_s=L_0+h^2 L_2+O(h^4),\quad
L_2=\frac{-\dot E\widehat L_A+R^{-1}\ddot F R+\ddot E U}{8}.$$

The $-\dot E\widehat L_A/8$ term comes from $A_s=A+h^2\ddot A/8$.
It cannot be removed by identifying arithmetic endpoint A with true midpoint A.
This is a term in this model's stage jet, not a universal ABACUS field coefficient.

Build endpoint jets at the true midpoint:

$$R_\pm=R\pm\frac h2\dot R+\frac{h^2}{8}\ddot R
\pm\frac{h^3}{48}R^{(3)}+O(h^4),$$

$$\dot R=-E R_A,\quad\ddot R=E^2R_{AA}-\dot E R_A,$$

$$R^{(3)}=-E^3R_{AAA}+3E\dot E R_{AA}-\ddot E R_A.$$

Polynomial multiplication and an independent inverse-series recurrence give
the coefficients $M_j$ of

$$R_+\operatorname{Cayley}(h L_s)R_-^{-1}
=\sum_{j=0}^3h^jM_j+O(h^4).$$

Verify $M_0=I$, $M_1=F$, and $M_2=F^2/2$ rather than assuming stage consistency.
For prescribed time-dependent F, the local leading defect is

$$K=M_3-\left(\frac{F^3}{6}+\frac{\ddot F}{24}
-\frac{[F,\dot F]}{12}\right).$$

K need not be anti-Hermitian. The leading endpoint-retracted projector defect is
$(I-P)KP+PK^\dagger(I-P)$, for $P=QQ^\dagger$ with equal occupations.
Construct the correction using the candidate-dependent normalized midpoint
$Q_s$, $Y=-(I-Q_sQ_s^\dagger)KQ_s$, and
$X=YQ_s^\dagger-Q_sY^\dagger$. Inject $h^3R_s^{-1}XR_s$ inside the **same**
coefficient Cayley solve. Recompute X until the corrected endpoint closes,
then independently recompute/repropagate before accepting it.

The exact prescribed rotating-F solution is
$Q(T)=e^{TG}e^{T(F_0-G)}Q(0)$.
The 16 non-exponential-metric trajectories give raw density order near 2 and
complete compensation near 4; omitting the A-stage shift or using only the
orthonormal reference defect gives order near 2. A separate local projector
defect test approaches the derived cubic coefficient under refinement.
Neither these results nor endpoint Gram preservation prove large-step stability,
physical SCF closure, noisy-history robustness, fractional occupation correctness,
or practical speed.

## Verification and next implementation

Workspace receipts (outside source Git) are
`analysis/quasistatic-defect-theory/cpp-kernel-20261009-metric-connection/verification.json`
and `analysis/quasistatic-defect-theory/general-metric-actual-map-20261009.json`.
They bind inspected source/model hashes, actual commands/logs and unit binary identity.

Next implement a pure general matrix-jet defect extractor and an actual-map
coupled adapter, keeping the present anti-Hermitian orthonormal kernel as an
independent reference. Do not weaken that kernel's contract to hide the frame
difference. Production stage derivatives still require audited physical
H/S/connection jets and density-dependent response; corrected endpoint/X closure
is not by itself physical-H SCF closure. No runtime wiring is authorized by a
passing isolated model, and no scientific run occurred in this development gate.
