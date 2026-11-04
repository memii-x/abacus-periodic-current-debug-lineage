# Exploratory PT affine projection contracts

This internal API is part of the isolated compensation develop branch. It does
not establish material accuracy or authorize scientific runs. No INPUT option
selects this leaf policy; a runtime must choose its contract explicitly before
evaluation and agree on it across ranks.

Let $Q$ have full column rank, $G=Q^\dagger Q$, and let $A(t,Q)$ be a smooth
ambient action. Define

$$f=A-QG^{-1}Q^\dagger A.$$

Then $Q^\dagger f=0$ for every full-rank $Q$, including nonidentity $G$ and
non-anti-Hermitian ambient actions. Along $Q(s)=Q+sV$, the ordered Gram solves
give the true derivatives and preserve

$$Q^\dagger f_1+V^\dagger f_0=0,\qquad
Q^\dagger f_2+2V^\dagger f_1=0.$$

`StrictRawCompatible` remains the default and additionally rejects the raw
moment derivatives when $M_j+M_j^\dagger$ exceeds the existing action tolerance.
`GeneralAmbient` computes and reports exactly the same finite raw residuals but
does not reject on that extra physical-action contract. Both modes retain the
unchanged finite, SPD/reciprocal-condition, small-solve and full complex
horizontal checks. Invalid policies reject. Stage metadata includes the policy.
There is no failed-Strict retry or automatic switch to General.

The distinction is exact, rather than a tolerance adjustment: for real
$\alpha$, $A=\alpha Q$ has zero projected field and zero projected derivatives
for every full-rank $Q$, while its raw moment is $\alpha G$. General also leaves
all projected derivatives unchanged under $A\mapsto A+\alpha Q$.

For $a=f_t+f_Qf$, $b=f_{tt}+2f_{tQ}f+f_{QQ}[f,f]$, and $Ja=f_Qa$, differentiating
the horizontal identities gives

$$Q^\dagger Ja=-a^\dagger f,\qquad Q^\dagger b=-2f^\dagger a,$$

and therefore

$$D=Ja/12-b/24,\qquad Q^\dagger D=(f^\dagger a-a^\dagger f)/12.$$

Thus $D$ is Gram tangent and generally not horizontal. It must not be projected
again. The conditional modified-midpoint fourth-order argument requires true
derivatives of the same smooth field, a stable full-rank solution branch, and
sufficiently accurate nonlinear solves. This leaf extension does not prove any
of those source or stability assumptions by itself.

In particular General does not repair the native B/S connection or Hamiltonian,
and it does not relax the separate physical-generator compatibility checks.
Independent source/jet checks remain necessary: a wrong Hermitian response jet
can also pass Strict. Comparison with the old CN plus Lowdin density continuum
additionally requires a physical initial Gram of identity, equal occupied
weights, the same density/normalization/frame, and occupied-unitary covariance.
Nonidentity-Gram numerical tests alone do not establish that physical mapping.

## Analytic implementation control

The all-k midpoint test additionally propagates the geometric field with
$F=\operatorname{diag}(0.7,-0.5,0.2)$ and
$q_0=(0.7,0.5i,0.4+0.1i)^T$. Its independent exact solution is

$$q(t)=\exp(tF)q_0\,\|q_0\|/\|\exp(tF)q_0\|.$$

This is a deliberately non-Hamiltonian test: Strict rejects the raw action,
while General is a well-defined projected flow. At $T=1.28$ and
$h=0.16,0.08,0.04$ in model atomic time, the existing actual Cayley/midpoint
backend gives raw orders 2.0021/2.0005 and full-defect orders 4.0010/4.0003.
Every matching node is compared with the exponential, without normalizing the
computed trajectory. Nonidentity initial Gram, both BLACS row/column layouts,
native and two-rank execution are checked. These are geometry/order controls,
not physical-field, PBE-source or material-accuracy validation.

## Native overlap support with nonlocal pseudopotentials

The candidate B/S assembler must not require identical H(R) and S(R) sparsity.
An overlap integral vanishes for disjoint orbital supports, while a nonlocal
projector can couple those orbitals through
$\langle\phi_i|\beta\rangle d\langle\beta|\phi_j\rangle$.
Thus the actual H container can contain additional translations. The producer
already stores the field-connection and Hxc response blocks on the H topology.

The assembler checks that every native S block belongs to H with the same
layout owner and local row/column extent, then folds S on its own support.
H, D and Hxc still require exact matching topology; no H term is dropped, no
missing S value is fabricated, and physical compatibility gates are unchanged.
The regression compares a native S subset to an explicitly zero-padded S
control, and independently checks the H-only tail's phase derivatives through
second order, for real/complex blocks and both dense layouts. S outside the H
support remains rejected. This source regression is separate from material
propagation and accuracy acceptance.

## Controlled midpoint exhaustion diagnostics

Maximum-iteration and bounded-backtracking failures retain work counts, initial
and best checked map residuals, and the actual map/equation/Gram residuals at a
named failed point. They use the provider value already returned for that point;
there is no extra provider evaluation, fresh certificate, endpoint return or
change to equations/tolerances. The maxima and joint minima in the trend are
separate statistics and need not occur at the same iteration.

An independent constant-rotation test checks the reported residuals and confirms
exactly two provider calls, unchanged left input and unchanged caller endpoint
on failure, on both BLACS layouts. These diagnostics distinguish a loose map,
an equation or Gram rejection, and expensive repeated work without treating a
failure observation as an accepted/fresh endpoint.

## Repeated-provider check

`td_pt_inner_nmax` binds the existing inner iteration limit, with default 200
and supported range 1 through 100000. `td_pt_repeat_check` enables a second
evaluation at the identical initial candidate of each inner solve. Its default
is False. A bounded initial-stage diagnostic uses an inner limit of 1 and an
enabled repeat check.

For each k the repeat check measures the difference between the two returned
Cayley endpoints, divided by `max(1, norm(left)+norm(first_mapped))`. It also
measures h times the velocity difference, divided by
`max(1, norm(left)+norm(first_mapped)+h*norm(first_velocity))`. Joint values use
the concatenated Frobenius norms. Both the per-k maxima and joint values must
pass the existing map and equation tolerances. An observed mismatch produces
an initial-probe failure with shared counters and residuals.

Successful checks retain the first provider value for iteration and account for
the extra evaluation in the work report. The deterministic test checks the
converged joint endpoint and the extra work count. The changing-provider test
uses an independent constant-rotation formula to check the measured discrepancy
and failure before iteration, with both BLACS layouts and two-rank execution.

## Frozen physical-gap residual preconditioner

Each PT runtime inner solve constructs a fixed approximate inverse from the
captured physical source at the actual midpoint time and the accepted left Q.
The native B0 and true S0..3 are folded and gathered collectively. With the
existing metric root, form F0=-i U0 B0 U0+R1 U0 and the Hermitian approximation
Hstar=i(F0-F0^dag)/2 for this solver operator.

Let G=Qleft^dag Qleft, Z=Qleft G^-1/2 and A=Z^dag Hstar Z. Diagonalize
Hstar=V diag(e) V^dag and A=W diag(a) W^dag. For an endpoint residual R, transform
V^dag R G^-1/2 W and divide entry (b,j) by
1+i h (e_b-a_j) [1+h^2(e_b-a_j)^2/12]/2. Transform back with V, W^dag and
G^1/2. The input energies are physical frozen energies. The cubic correction
is inserted once by the preconditioner.

This is the local inverse suggested by linearizing f-h^2 D at a stationary
point, where its Jacobian is J-h^2 J^3/12. It approximates the full nonlinear
Jacobian. Actual PBE density response, time dependence and the full projected
generator are evaluated by the stage provider on every candidate.

The optional driver callback is a fixed linear, MPI-free owner operation.
Its enabled state is agreed before the first provider evaluation. Known
callback failures and invalid output shapes/values fail collectively.
The original endpoint-equation update residual r=left+h*V-Y defines the real
Anderson least squares and proposal merit in this preconditioned overload.
With secant matrices S and Y and coefficients gamma, the proposal
is x-S gamma+beta P(r-Y gamma); damped fallback uses x+beta P r.
It is important not to substitute the Cayley map residual here. At the same
candidate midpoint M=(left+Y)/2, the constructed skew generator satisfies
X*M=V, and the map E=Phi(Y) obeys
(I-h*X/2)*(E-Y)=-(Y-left-h*V). Thus the two residuals have the same root, but
their Jacobians differ by a nontrivial left factor even at a converged root.
The frozen physical-gap inverse approximates the original equation Jacobian.
For finite constant real rotation, applying that inverse to the map residual
can make the otherwise exactly solvable linear iteration arbitrarily slow.
The original equation and endpoint Gram remain explicit acceptance criteria.
Fresh verification and return use the same preconditioned iterate Y. They
measure Phi(Y)-Y, Y-left-h*Vfresh and its Gram with a new provider evaluation.
A final undamped Picard update has derivative h*J_h/2 near a stationary point
and can amplify a small residual when the corrected spectrum is stiff.
The original driver overload retains its mapped-endpoint acceptance rule.

An additional explicit-guess overload accepts a non-authoritative right-endpoint
initial iterate. The accepted left remains fixed. Guess shape, finite values,
enabled-state agreement and exact all-rank values are checked before calling
the provider. Every result, including an already converged guess, requires
the same fresh map, original equation and Gram verification. A changed provider
is resolved from its current values; the old candidate is never a ticket.
The existing overloads still start from the accepted left. The new leaf does
not cache guesses or choose cross-step/history policy; that belongs to an
explicitly scoped caller.

The runtime retains the solved physical right Q from a nonaccepted outer
iteration only for the immediately following outer iteration of the same
electronic step. Before reuse it checks the field owner, interval, A endpoints,
physical midpoint, selected columns, full occupations and accepted-source
version. The next captured density/H source and the full provider remain fresh.
It moves owning Q storage into the new trial bundle, discards the old producer
bundle, and clears the guess after solving. Commit clears reusable Q storage,
so the next electronic step starts from its accepted left and no candidate
crosses an MD block. Native reports record initial_guess_used and its source
iteration. The separate accepted-only version ticket is unchanged by a guess.

The runtime builds one owning operator per k for each captured outer SCF
source, uses it within that solve, and destroys it on return or failure.
It borrows no grid, HContainer, field, density or wavefunction owner.
Reports count preconditioner applications and the largest dimensionless
corrected gap phase. The existing driver overload supplies the identity
proposal rule.

Regression coverage includes analytic diagonal gaps, an independent complex
Kronecker/LU solve with nonunit non-diagonal occupied Gram, energy shifts and
occupied rotations. Joint-driver tests include a stiff-spectrum control,
ragged occupied blocks with coupled feedback and endpoint metric conversion,
fresh original-equation acceptance, reversed BLACS owners and collective
invalid/mismatched callbacks. Material response accuracy is a separate gate.

## Inner residual tolerance calibration

`td_pt_inner_thr` supplies the map and original endpoint-equation tolerances
to the joint midpoint owner. The historical default is 2e-14. Every captured
iteration reports the actual configured map, equation and Gram limits, including
the GS seed. Per-k and concatenated all-k residuals must satisfy their limits
after fresh evaluation. Density SCF, occupied Gram and output-H closure have
independent criteria. Material P/J comparisons at explicitly chosen inner
tolerances determine the useful precision and cost.
