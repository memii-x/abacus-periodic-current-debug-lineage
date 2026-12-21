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

When there are two or more consecutive compatible accepted inputs, use
the predictor on the first SCF iteration of every eligible electronic
step, including the arrival force frame. After full acceptance, that
frame starts the next drift as its only history entry. This keeps the
change of ionic velocity out of the recurrence. Replay reconstructs the
same entry from the stored input. Continuous execution and replay use
the same pulse window and configured charge order to admit an anchor,
even if no prediction was made on that endpoint. A checkpoint before
the pulse cannot add a history entry on replay. The first new substep
after an eligible force frame supplies
the second matrix by integration. Neither output cadence nor prior SCF
effort controls the window.

Two stored matrices give a linear extrapolate. Three give

```
V* = V0 + 2 cos(2 pi f dt) (V0 - V1) - (V1 - V2).
```

The newest matrix is V0. This recurrence reproduces a constant plus a
sinusoid at the carrier frequency. Actual matrix elements also depend on
the moving orbitals and nonlinear response. Every use therefore requires
an independent full-resolution SCF iteration from the same left wave.
No sampled real grid is used for this proposal. It cannot be accepted or
provide a secant connecting different operators. An isolated initial-guess update cannot authorize acceptance, even
at zero residual. It cannot change Broyden history or the contraction
statistics of full iterations. Every finite nonnegative residual is
eligible. A nonfinite or negative residual restores the input before
mixing. The final physical map still has to pass the configured SCF test.

All ranks agree on capture and continuity before saving a matrix.
They vote again before skipping integration. Check the image order, local
block shapes, linear storage, finite values and the step number. A changed
layout, unavailable workspace, or a failed estimate causes full integration.
An image crossing drops the old labels before capturing the new geometry. The
solver keeps the physical arrival metric and moving connection on every
substep. Only the overlap derivative that is used exclusively by the
force observer can wait for the force frame. A plain scalar substep can
also omit an initial DMR rebuild when the first calculation overwrites it
before any consumer. Onsite U and density-matrix outputs keep their input.

## Checks

Use the policy test for drift boundaries, graph changes, history loss
and numerical validity. RT_LOCAL_FIELD reports actual applications,
including end_drift=1 at a force endpoint with sufficient history.
RT_SCF_SUMMARY must show a full last map meeting the original threshold.
Check a continuous run against a restart at the same force endpoint.
Different initial guesses can yield different forces at finite tolerance.
