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
