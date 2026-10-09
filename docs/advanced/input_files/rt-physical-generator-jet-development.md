# Physical generator time-jet bridge

2026-10-09. Exploratory pure CPU/global-dense reference. No production caller,
INPUT, accepted history or physical operator response is added. Stable main
and existing dirty prototypes are unchanged.

## Explicit quantities and units

$R=S^{1/2}$ is the positive Hermitian overlap root, $I=R^{-1}$, $C$ the NAO
coefficient matrix and $Q=RC$ the orthonormal-coordinate orbitals. The existing
coefficient generator is $L_C=-iS^{-1}B$ where B is the propagation Hamiltonian
in Hartree INCLUDING its already present sHG connection. B need not be Hermitian.
The coordinate change gives

$$F=R L_C I+\dot R I=-i I B I+\dot R I.$$

The last term transforms coordinates; it is not a second copy of the original
connection in B. The bridge takes true-time root jets R[0..3], explicit I and
TOTAL folded B[0..2] at one true-midpoint frame/time unit. These are derivatives,
not Taylor coefficients. In contrast, the common-phase L2 bridge requires
frozen-refolding-phase B curvature. Those quantities are not interchangeable.

## Inverse and physical time derivatives

Noncommuting product order must be retained:

$$\dot I=-I\dot R I,\qquad
\ddot I=-I(2\dot R\dot I+\ddot R I).$$

$$\dot F=-i(\dot I B I+I\dot B I+I B\dot I)
+\ddot R I+\dot R\dot I,$$

$$\ddot F=-i(\ddot I B I+2\dot I\dot B I+2\dot I B\dot I
+I\ddot B I+2I\dot B\dot I+I B\ddot I)
+R^{(3)}I+2\ddot R\dot I+\dot R\ddot I.$$

C++ uses ordered product-rule convolutions with binomial/multinomial weights.
Inverse jets are reconstructed independently from derivatives of RI=identity.
BLAS computes products; one LAPACK Cholesky checks positive R. This is a full
dense reference with many products/temporary buffers, not cost-approved runtime
code or a distributed root/response provider.

## Independent compatibility gates

Continuous metric compatibility is equivalent to

$$i(B^\dagger-B)+\dot S=0.$$

The first two differentiated identities must also hold:

$$i(\dot B^\dagger-\dot B)+\ddot S=0,\qquad
i(\ddot B^\dagger-\ddot B)+S^{(3)}=0.$$

S derivatives are reconstructed from R jets using derivatives of R^2. Each
identity is checked independently; so are anti-Hermitian F, Fdot and Fddot.
Missing connection, wrong units or mismatched time-layer data can fail these
gates and must not be hidden by projecting F to its anti-Hermitian part.
The bridge also rejects malformed/nonfinite data, non-Hermitian root jets or
inverse, nonpositive R, inverse inconsistency, invalid tolerance and intermediate
overflow. Inputs are unchanged on success/rejection.

These tests only enforce mathematical compatibility within the selected
tolerance. A wrong but compatible Hermitian physical response can still pass;
no matrix-only gate proves derivative provenance or SCF convergence. History
derivative truncation/noise and tolerances remain separate integration issues.

## Fresh evidence and next interfaces

Four C++11 GTests recover specified complex noncommuting physical time jets
from the independent forward identity $B=iRFR-iR\dot R$. Zeroth F agrees with
the existing metric_connection provider and feeds actual_map_defect_jet with
an explicitly frozen-L0 reference stage. The other tests use analytic diagonal
exponential roots/time-dependent frequencies, constant unitary coordinate
covariance, and rejection controls for missing connection, wrong Ry/Ha scaling,
mistimed Bdot/Bddot/Rdot, inverse, shapes and nonfinite data. A zero scaffold
failed the expected recovery assertions before implementation.

Fresh focused CMake/CTest: 45 actual GTests (41 previous +4 new), eight targets
pass; source/driver hashes and build HEAD are frozen in
`analysis/quasistatic-defect-theory/cpp-physical-generator-20261009/final/verification.json`.
Native CMake registration exists; native full-project configure/build, MPI,
real Hartree/XC/EXX, history/startup/noise, material and cost gates are open.
The test supplies exact synthetic B jets, not actual accepted ABACUS derivatives.
No INPUT changed. Header includes supply complete owned array/vector/complex types.

Next: combine time-dependent HContainer block jets with phase jets via the full
product rule, producing both total B jets and the separately identified frozen
phase curvature/directional shifts. Then validate compatible physical data
through common-phase L2, physical F jets, actual-map K and corrected endpoint
without using a true-midpoint L2=0 surrogate. Accepted chronological derivative
ownership, startup, physical SCF closure and noise cannot be inferred from
this synthetic algebra chain and still need explicit implementation/validation.
