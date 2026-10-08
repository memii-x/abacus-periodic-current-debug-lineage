# Fixed-ion phase and higher root derivative references

2026-10-09. Exploratory pure CPU/global-dense utilities. No production caller,
HContainer/distributed folding adapter, INPUT, MPI path, material run or runtime
cache has been added.

## metric_root_jet

Input is $S,\dot S,\ddot S,S^{(3)}$ in a common coordinate/time frame and explicit
settings. All are true time derivatives, not Taylor coefficients. The output
is $R,\dot R,\ddot R,R^{(3)}$, $R^{-1}$, four reconstruction residuals, inverse
residual, and eigensolve count. One LAPACK zheev supplies the R eigenspace for
all three Sylvester solves. Existing BLAS does matrix products.

$$R=S^{1/2},\qquad R\dot R+\dot R R=\dot S,$$

$$R\ddot R+\ddot R R=\ddot S-2\dot R^2,$$

$$R R^{(3)}+R^{(3)}R=S^{(3)}-3(\dot R\ddot R+\ddot R\dot R).$$

Each Sylvester RHS is rotated to the same root eigenbasis and divided by
$r_i+r_j$; no commuting approximation is made. Independent reconstruction of
each derivative of $R^2$ is required, as is Hermitian symmetry and inverse
consistency. Invalid shapes/settings, nonfinite data/intermediates, non-Hermitian
input, nonpositive eigenvalues, failed eigensolve/reconstruction throw. Nothing
is silently repaired. Inputs remain unchanged on success or rejection.

These gates check the algebra of supplied S derivatives; they cannot prove
that the caller supplied actual derivatives rather than stale/mistimed values.
An omission-control test demonstrates that changing Sdot while retaining the
higher S derivatives changes the inferred higher root derivatives, even though
the new arbitrary S jet is itself algebraically valid.

The implementation is a full-size reference, not a speed-approved distributed
root computation. One eigensolve rather than three is an operation-count fact,
not measured material acceleration. No across-step/SCF reuse is implemented.

## fixed_ion_phase_jet

Explicit inputs: kR argument, Cartesian lattice displacement including lattice
scale, A, E, Edot and Eddot in consistent units. It returns the phase and its
first three time derivatives under $\dot A=-E$:

$$\phi=e^{i(kR+A\cdot R_{cart})},\qquad x=E\cdot R_{cart},$$

$$\dot\phi=-ix\phi,\qquad
\ddot\phi=(-i\dot x-x^2)\phi,$$

$$\phi^{(3)}=(-i\ddot x-3x\dot x+ix^3)\phi.$$

This matches the inspected fixed-ion phase definition in TD_info/folding_HR_td,
but uses a standalone scalar primitive. It is not a replacement for the existing
folding function or force derivative helper. It rejects nonfinite contractions
and derivative overflow. Moving ions or time-dependent real-space blocks need
additional product-rule terms and are not supported by this primitive.

## Fresh evidence

Focused C++11 CMake/CTest passes 38 actual GTests (previous31 + root4 + phase3).
New tests cover noncommuting complex polynomial root jets at all four orders,
3-dimensional diagonal roots with overlap condition400, derivative cross-term
omission control, invalid inputs and rejection immutability, constant-field
phase/conjugate translations, independent polynomial-time scalar finite
differences, and input/overflow rejection.

The pipeline test constructs the Hermitian fixed-ion-like overlap
$S=S_0+T\phi+T^\dagger\phi^*$ and its time derivatives, evaluates root jets,
and supplies them to actual_map_defect_jet with an explicitly specified L0/L2
stage. R derivatives are compared against independently differenced exact
2x2 principal roots $(S+\sqrt{\det S}I)/\sqrt{\mathrm{tr}S+2\sqrt{\det S}}$.
This stage is a test contract, not the production arithmetic-endpoint L2.
The pipeline does not invoke a real HContainer or distributed matrix folding.

Workspace receipt outside source Git:
`analysis/quasistatic-defect-theory/cpp-kernel-20261009-root-phase/verification.json`.
Source/driver hashes before/after, actual RUN/OK cases, commands/raw logs, build
HEAD and six unit binary identities are frozen; compile flags explicitly C++11.
No full ABACUS build, native full-project AddTest configure, MPI, real operator
response, history-noise or material/cost acceptance is claimed.
Array/complex/vector header includes are needed by owned complete value types.
No INPUT behavior changed, so no INPUT documentation regeneration is needed.

## Next integration gate

Implement a read-only fixed-ion HContainer folding-jet adapter and compare its
zeroth output directly to production folding_HR_td under the same A/k/lattice
and local matrix descriptor. Validate first/second/third derivatives, source
immutability, layout and MPI behavior before connecting it to a runtime caller.
Do not identify the existing folding_partial_dot force helper with Sdot.
Smooth field/time provenance, endpoint-versus-stage identity, actual Hartree/XC/
EXX response, accepted history/startup/noise, fractional occupations, tangent
stability, and practical cost remain separate open gates.
