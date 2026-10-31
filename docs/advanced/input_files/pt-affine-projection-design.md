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
