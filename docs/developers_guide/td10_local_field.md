# Local effective potential in a moving scalar interval

The CPU NVE solver can use an accepted local-potential matrix to propose
a first charge at a later geometry. The existing time-density seed must
have been selected for this step. Require the ordinary scalar PBE path,
a single full k pool and band group, frozen Gaussian occupations, a full
charge grid of at least 262144 points and an effective propagation threshold
above 1e-7 and at most 1e-6. Preserve user grid overrides. Smaller grids
and tighter tolerances keep their previous algorithms.

## Data flow

The solver owns up to three exact local-potential contributions. A short
scope on its current grid lends the integration routine a single trial.
Subtract the initial contents of the real operator bank after the local
integral. This excludes any kinetic, overlap and nonlocal matrices in
that bank. Only publish the contribution if that full map was accepted.
A missing contribution or an abandoned step breaks the sequence.

Every force endpoint starts a new sequence. A restart recalculates the
same contribution from the saved input density. No new checkpoint member
is required. The first substep always performs full integration. If it
needed exactly two SCF iterations and the last residual was below one
eighth of the threshold, allow a first proposal on subsequent interior
steps. Two stored matrices give a linear extrapolate. Three give

```
V* = V0 + 2 cos(2 pi f dt) (V0 - V1) - (V1 - V2).
```

The newest matrix is V0. This recurrence reproduces a constant plus a
sinusoid at the carrier frequency. Actual matrix elements also depend on
the moving orbitals and nonlinear response. Every use therefore requires
an independent full-resolution SCF iteration from the same left wave.
No sampled real grid is used for this proposal. It cannot be accepted or
provide a secant connecting different operators. A separate trial update
leaves the progress history of the full map untouched. If the residual is
nonpositive, nonfinite or above eight times the threshold, restore the
input before mixing. An interior step with
a different iteration count or a final residual of at least half the
target closes the window. The fractions are empirical cost controls.
They never change the user's convergence test.

All ranks agree on capture, continuity and margin before saving a matrix.
They vote again before skipping integration. Check the image order, local
block shapes, linear storage, finite values and the step number. A changed
layout, unavailable workspace, or a failed estimate causes full integration.
An image crossing disables the local history for that geometry. The
solver keeps the physical arrival metric and moving connection on every
substep. Only the overlap derivative that is used exclusively by the
force observer can wait for the force frame. A plain scalar substep can
also omit an initial DMR rebuild when the first calculation overwrites it
before any consumer. Onsite U and density-matrix outputs keep their input.

## Checks

Use the policy test for the timeline, graph change, analytic continuation
and failed-step reset. Check the actual RT_LOCAL_FIELD records in
running_md.log. The first substep and each force frame must have none.
RT_SCF_SUMMARY must show convergence at the user's threshold with a full
last map. Compare force, current, dipole and accepted history against
both the previous implementation and a tighter reference. Use the same
initial wave, pulse, atom motion, physical outputs and checkpoint cadence.
A comparison with prediction disabled checks the physical path separately.
This is an optional numerical proposal. It does not imply identical
trajectories at finite SCF tolerance.
