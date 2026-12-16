# Recovery of an invalid full-zone k point

The CPU interval path can use plane FFTs for H(k) and a short series for the
occupied inverse square root. An arriving energy or a propagated occupied
coefficient that is not finite invalidates the local candidate. Validate each
candidate in its private worker before copying columns or reusing a plane slot
for density. This moves the existing finite checks from the end of the sweep.
The density channel check and the rank-wide failure vote remain in place.

For a returned invalid candidate on either accelerated interval route, retry
only that point once. Rebuild both Hamiltonians from the current H(R), using
the cached stage and arrival phases for its local k index. The original dense
stage matrix was consumed by LU and neighbouring slots may already contain
density. Use a fresh workspace, the same transported left endpoint and
interval overlaps, the ordinary dense CN solve, and the spectral occupied
Löwdin transform. Never bind the interval twice. Only the replacement may
contribute coefficients, band energies and density. A retry contributes its
own pre-orthogonalization Gram norm and no series hit. The existing RT_ZONE
record includes recovered_k when at least one rank recovered a point.

A second invalid result or a solver exception fails the trial before density
distribution. Singular solves, invalid input, failed MPI processes and
finite-but-inaccurate results are outside this retry. Trial probes have a
separate evaluation path. Neither the convergence criterion nor the requested
observables change. There is no new INPUT or environment switch.

The ZoneMath.RepairOneSlotBeforeFormingDensity test perturbs a disposable
stage and poisons one arrival. It checks coefficients, band energies, density,
the pre-orthogonalization diagnostic and failure on a damaged source. The
four-rank integration experiment uses a separate instrumented build. Fault
injection is absent from the application sources.
