# beta7 insulator-stable rt-TDDFT variant

This branch is an interim rt-TDDFT source variant for insulating-system
applications.  It is based on the beta7 occupied-band orthogonalization and
exact sHG midpoint-phase implementation.

## Included changes

- Occupied-band propagation uses `td_occupation_threshold`, with a default of
  `1.0e-3`.  A band is active only when the absolute occupation is strictly
  greater than the threshold.  The propagated subspace remains the prefix
  ending at the highest active band.
- Distributed PZHEEVD workspace sizes are maximized across the active MPI
  communicator before allocation, avoiding rank-local workspace-size
  mismatches in imbalanced block-cyclic layouts.
- Runtime current and orthogonalization diagnostic instrumentation added after
  the legacy baseline has been removed.

## Experimental control identity

This branch intentionally reverts the generated-vector-potential time-layer
fix.  It retains the legacy convention that advances the generated A interval
one endpoint ahead.  It exists only as the `dt=0.1 fs` control requested to
isolate the effect of that fix; it is not the delivery variant for downstream
insulator applications.

## Intended scope and known limits

- The intended initial scope is insulating systems.  The default occupation
  threshold is not a validated metallic or finite-temperature prescription;
  such calculations must set and validate the threshold explicitly.
- No HSE/hybrid-functional density-matrix frame repair is included.  This
  variant must not be presented as resolving hybrid-functional sHG phase-frame
  consistency.
- The generated A time layer is intentionally legacy/wrong in this control.
- Legacy checkpoints produced with the old generated-field time-layer
  convention are not a scientific restart reference for this variant.  Fresh
  initial-state calculations should be used for comparisons.

## Relevant input

```text
td_occupation_threshold  1.0e-3
```

Omitting the item uses the same default.  No additional runtime diagnostic
output is enabled by this variant.
