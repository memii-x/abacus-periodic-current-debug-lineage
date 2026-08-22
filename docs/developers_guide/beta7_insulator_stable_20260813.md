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
- Generated vector potentials are advanced on the arriving endpoint interval:
  endpoint zero performs no integration, and endpoint `q >= 1` integrates
  `[(q-1) dt, q dt]`.  The public electric field is the arriving endpoint
  value `E_q`.
- Runtime current and orthogonalization diagnostic instrumentation added after
  the legacy baseline has been removed.

## Intended scope and known limits

- The intended initial scope is insulating systems.  The default occupation
  threshold is not a validated metallic or finite-temperature prescription;
  such calculations must set and validate the threshold explicitly.
- The HSE/hybrid-functional sHG input-density frame repair from commit
  `a6f77e4` is included. It applies the required input phase
  `exp(-i A.Delta)` before the LibRI Fock build, consistently with the
  existing output phase `exp(+i A.R)`.
- This inclusion does not by itself validate every hybrid-functional
  real-time observable. HSE current-operator consistency and frozen-vector-
  potential ground-subspace projection remain separate verification items.
- The generated-field fix corrects the vector-potential interval and endpoint
  contract.  It does not yet implement separate left/right Hamiltonian caches
  for a discontinuous Heaviside field or a forced hard switch-off event.
- Legacy checkpoints produced with the old generated-field time-layer
  convention are not a scientific restart reference for this variant.  Fresh
  initial-state calculations should be used for comparisons.

## Relevant input

```text
td_occupation_threshold  1.0e-3
```

Omitting the item uses the same default.  No additional runtime diagnostic
output is enabled by this variant.
