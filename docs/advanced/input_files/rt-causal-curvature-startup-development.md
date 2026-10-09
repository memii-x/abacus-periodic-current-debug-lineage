# Causal accepted-history curvature: startup and noise gates

2026-10-09. Exploratory design/evidence; no runtime code or scientific run.
This supplements the algebra interfaces, not a claim of physical SCF closure.

## Authoritative source ownership

`esolver_ks_lcao_tddft.cpp::iter_finish` captures real-space H/S only when
conv_esolver, with electronic step and next source version. The existing
`RealSpaceHSHistory` owns values but replaces the previous single snapshot
at capture; it does not retain a multi-point derivative history. Tagged
captures require the same layout owner and store a layout key. The propagation
history checks the immediately preceding electronic step. Its capture accepts
equal or increasing steps (not a strictly consecutive append operation).
It must not be repurposed as a multi-sample accepted-history queue implicitly.
`force_save=conv_esolver || iter==maxniter` remains distinct from acceptance.

A derivative provider therefore needs separate ownership: consecutive accepted
snapshots, coordinate/layout/topology identity and units, plus one current
trial endpoint used only provisionally. Do not append each SCF trial. Promote
the endpoint exactly once only after physical closure/acceptance; rejected or
maximum-iteration candidates must leave prior accepted samples untouched.
Restart, timestep/layout/topology changes need explicit reset/bootstrap rather
than mixing incompatible samples. This document does not implement that owner.

## One causal four-node stencil

For a step with midpoint tm and interval h, use current candidate at tm+h/2
and accepted endpoints at tm-h/2, tm-3h/2, tm-5h/2. Saved HR values are all
refolded at the SAME independent alpha when differentiating them. Equal h and
unchanged identities are prerequisites. Nodes in units of h are
(.5,-.5,-1.5,-2.5), with cubic-interpolation value and curvature weights

$$w_0=(5,15,-5,1)/16,\qquad w_2=(3,-7,5,-1)/2.$$

$$B(tm)\approx\sum_j(w_0)_j B_j,\qquad
B_{tt}^{freeze}(tm)\approx h^{-2}\sum_j(w_2)_j B_j.$$

The moment identities are exact through degree3. Smooth value truncation is
O(h^4), curvature O(h^2). A curvature error O(h^2), multiplied by h^3 in the
defect correction, is locally O(h^5); it need not be an exact second derivative
to retain formal fourth-order global correction under other required bounds.
The current endpoint is part of the corrected physical SCF iteration, not a
future trajectory. Derivatives must be rebuilt from its latest physical H;
mathematical X closure alone cannot substitute for physical H closure.

## Startup is not free

The stencil needs three accepted endpoints plus the trial. At startup from a
single ground-state snapshot, the first two intervals lack full history.
Skipping compensation for these intervals creates O(h^3) endpoint errors.
Even a fixed count of such steps generically dominates a fourth-order global
trajectory; their errors do not acquire another factor h merely because only
two steps are uncorrected. Ordinary O(h^2)-global reasoning and startup error
must be separated.

Options remain open: actual analytic/response startup jets; a sufficiently
accurate bounded startup integrator; or a stated lower-order startup mode.
Uncontrolled extrapolation/back-filled fake accepted snapshots are not an
acceptable replacement. Raw-CN substepping with r subdivisions gives local
error O(h^3/r^2); attaining O(h^5) suggests r=O(1/h) in the asymptotic limit,
so even a short bootstrap has a nontrivial cost. No new propagator/startup
choice is made here. Initial field E=0 does not generally remove its derivative
curvature or all physical evolution errors.

## Sharp differentiation-noise bound

If each input snapshot matrix error is bounded by epsilon in a compatible
norm, the curvature stencil error is bounded by

$$\|\delta B_{tt}\|\le 8\epsilon/h^2.$$

Thus its h^3 correction contribution is O(h epsilon) per step and can be
O(epsilon) over fixed total duration without cancellation. Reducing h alone
does not eliminate this noise contribution. A uniform fourth-order guarantee
requires an appropriate epsilon=O(h^4) bound (with operator/metric/response
constants), or a different rigorously controlled derivative construction.
Do not translate density scf_thr directly into an H matrix epsilon: that needs
physical response conditioning and an independent H-closure diagnostic.
Compatibility/anti-Hermitian gates can reject some inconsistent noise but do
not reject every compatible Hermitian physical-H error. Filtering/noise
projection would change the method and needs separate validation.

## Fresh bounded experiment

`verify_causal_curvature_startup_20261009.py` uses commuting two-level
relative-phase/off-diagonal density with smooth omega(t)=1+.4sin(t)+.1cos(2t)
and exact integrated reference. Endpoint-average scalar CN is corrected with
delta omega=h^2(omega_mid^3-omega_second_mid)/12. Pure model only; no ABACUS,
Hartree/XC/EXX, MPI or material acceptance.

At 32/64/128/256 intervals, raw global observed orders tend to2, exact jets to4,
causal stencil with exact first-two-step bootstrap to4 (3.823/3.920/3.962), and
causal stencil with raw first-two steps to3 (3.022/3.011/3.006).
The first 16/32/64/128 attempt failed the stipulated four-order window because
the causal exact-bootstrap coarse order was3.552; it was not claimed as passing.
Refining the grid tests the asymptotic hypothesis rather than relaxing its
required order. The first result is retained here as non-asymptotic evidence.

The script separately saturates the sharp per-stencil noise bound at epsilon
1e-8 and h=.08/.04/.02/.01. This is an independent adversarial stencil bound,
NOT a consistent noisy trajectory or a measured physical noise floor. The
unit-duration upper bound for its scalar correction contribution stays
6.667e-9 as h decreases. Evidence:
`analysis/quasistatic-defect-theory/causal-curvature-startup-20261009.json`.

## Next implementation boundary

Before production wiring, implement an independently owned, transactional,
accepted-only chronological provider with explicit current-trial derivatives,
reset/startup state and immutable failure behavior; test cross-MD/restart and
layout/topology changes. Select an accurate bootstrap and quantify accepted-H
noise from SCF closure before claiming single-trajectory fourth-order accuracy.
The full HContainer/L2/F/K/endpoint compatible chain, MPI/full-build, physical
response, long-time stability and useful-step cost remain unverified.
