# Frozen Gaussian occupations in mobile RT propagation

TD10 0.5.4 uses the existing host-mixer trial sequence for eligible scalar Gaussian
calculations after the first accepted state. The source of that state can be a
ground-state calculation, a wavefunction file or a supported RT restart.
FixedOccupiedSet captures the actual weights for all k points and bands.
Every propagation checks them before using a trial density. Fractional weights
are preserved. No occupation threshold or band truncation is introduced.

This change applies to ordinary full-zone mobile PBE hybrid-gauge calculations
with occupied orthogonalization and either one or several electronic steps per
ionic step. The existing CPU, grid, Broyden, precision and output checks still
apply. Gaussian trials retain the host mixer even for a tight residual target.
Proposals use the same geometry and can never be accepted as a final solution.
The final calculation uses the complete grid and the requested SCF threshold.
The initial ground state, file-only density matrix export, force policy, field
clock and checkpoint format are unchanged.

Use the standard launcher with --moving. Compare a separate --no-predict run
at the same input and seed. Check RT_SCF_SUMMARY for mixer=host_trials,
proposals, last_proposal=0 and converged=1. A step near convergence can
skip every proposal. Verify force, dipole and restart continuity separately.
