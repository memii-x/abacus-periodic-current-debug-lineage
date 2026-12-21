# Intermediate density and potential updates after a time extrapolate

## Scope and cost

An automatically eligible scalar trajectory already has a three-level
time extrapolate when the occupation check confirms a frozen Gaussian
population and the single Gaussian pulse is active. When several electronic
steps share an ionic interval, the mapped real fields can dominate an SCF
trial. Try the existing paired incremental grid operator during intermediate
iterations only. The proposal uses a single geometry, field, and accepted
left wave. It never extrapolates atom-centred integrals across geometries.

The provisional crossover is one real field of at least 2 MiB and an
effective threshold from 1e-9 through 1e-8. This is a performance choice.
No material names, filenames or exact grid shapes select this behavior.
An explicit choice of the grid, slab, response, SCF, fit, history, check or
sampling policy retains its existing implementation. Disabling prediction
also preserves the existing reference path. The force definition, charge
mixing setting, step length, output and checkpoint frequencies are unchanged.

## Temporal and spatial eligibility

The three stored charge differences already span complete fields. A
time predictor alone imposes no mesh parity condition. For a grid that
was previously excluded, enable it only at 1e-8 or tighter. At 1e-6 a
28-atom control needed fewer iterations but its maximum force error
against a 1e-10 run grew from 0.00197 to 0.00427 eV/Å. Preserve the host
sequence there. This change leaves the previously eligible loose grids
unchanged. It does not assert a universal force tolerance.

For an intermediate spatial correction, thin each even in-plane axis
independently. Retain all sites of an odd axis. Interpolate in reverse
order for the transpose acting on potential increments. Both odd axes
leave the complete trial in place. The interlaced three-dimensional
filter and explicit host paths still require their original stencils.
An unrepartitioned FFT slab can run the same operation only after every
rank matches its grid dimensions, origin, local plane count, in-plane
coverage and storage extent. A redistributed grid checks the original
FFT box used by the import and export against the same metadata. A local
veto suppresses the proposal on every rank, including restored layouts.
A new projection clears the previous fields and never accepts an old
reference, even if the new dimensions have the same volume.

The time predictor selects the existing within-step contracting density
fit as well. Separate those choices when measuring the effect of the seed.
The fit may supply a correction for a small sampled residual but the usual
full map must still validate it. If a compact kernel lacks scratch, its
local contribution to the trial falls back to zero change from the full
reference. The original grid operator must never integrate a restricted
potential as if it were an absolute field. All ranks discard the incomplete
result before fitting or mixing. The next iteration recomputes a full map
from the same SCF input. This consumes a trial slot, and no further partial
proposals are made at that electronic step.

## Numerical contract

1. Compute the first map in full precision. Its input and output give the
   expansion point of the potential and density increments. End immediately
   if this full map passes the original convergence test.
2. Only try the sampled second map if the current residual exceeds 80 times
   the threshold, the grid pairing is complete on all processes and there is
   room for another full evaluation. Only the differences use reduced precision.
3. Reserve a third trial if the first residual exceeded 1000 times the goal,
   the second still exceeds 20 times the goal, and a fourth map is possible.
   This third proposal uses the full extent for the residual products. It
   remains ineligible for acceptance. Collective votes decide both budgets.
4. Otherwise, or on a rejected trial optimization, return to the ordinary
   full map. Rebase the density-channel fit on re-entry so the change of
   quadrature is never appended as a physical response column. The sampled
   increment shares its origin with the full anchor. The history used on a
   subsequent geometry still comes from the accepted step alone.

Neither intermediate result can end SCF. The original maximum iteration
limit is retained. A first residual near threshold may still converge on
the second map. There is no requirement that a converged iteration be odd.
See `RT_TIME_SEED`, `RT_PANEL_RESPONSE`, `RT_SCF_FIT` and `RT_SCF_SUMMARY`
for what actually ran. The mixed-precision operation can change the number
of trials and the final residual. Compare force components to a tighter
reference as well as a direct full-precision trajectory.

## Regressions

Run the policy checks and the density-secant tests, including the transition
back to a full map. For release, compare large and small grids, explicit
controls, dense and fractional occupation patterns, several thresholds,
different MPI layouts and a restart within a driven trajectory. Record
both the number of full trials and total electronic time. Leave systems
with no measured benefit on their prior path until further evidence.

## Returning from a sampled map

The single-substep interlaced path can use a sampled second iteration
even when the multi-substep interior budget is zero. It has two histories.
The full-only history supplies the next step. The working fit supplies
the next input at this geometry. Filtering the former still leaves the
working fit exposed to a change of quadrature.

Each channel or block fit records the grid of its last observed pair.
The first sampled increment uses the full anchor as its origin. When a
full map follows a sampled observation, replace the input/output reference
and retain earlier directions without fitting the jump. The next two
consecutive full observations can form a direction as usual. Discarded
trials never reach the fit. Starting a step clears the grid marker.
An increment evaluated on all points at reduced precision still counts
as a sampled proposal until the independent full check.

The regression feeds the same vectors to a full-only control and a
full/sample/full sequence. The control must retain two directions and
the working fit one, even when the third iteration needs another update.
Also check the first subsequent full pair, consecutive samples, and
recycling of the independent full history. The physical acceptance test
and iteration budget are unchanged.
