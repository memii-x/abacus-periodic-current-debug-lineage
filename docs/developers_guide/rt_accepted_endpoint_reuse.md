# Accepted endpoint density and wavefunctions

The restricted RT solver promotes the final streamed trial DMR on a converged
propagation step. SCF consumes the same complete real density as before.
Promotion requires the same propagated coefficients and frozen occupations.
The DMR owner checks the trial source number, endpoint, SCF iteration, sewing
generation, full-grid order, spin count, distributed and sparse layouts, and
hybrid phases. A collective mismatch keeps the accepted refold path. The
trial and accepted workspaces exchange buffers. The force consumer reads
the accepted DMR directly. Standard current retains its complex DMR fold.

For reduced fixed-frame RT, the accepted snapshot initially stores DMK and
weights. Berry, force and wavefunction-based current consumers restore
full-grid coefficients from the preserved accepted representative
coefficients on first use. The result lives only for the current accepted
endpoint. Full-grid binary diagnostics keep their eager coefficients, while
native restart continues to use the representative wavefunctions. The
identity full-BZ and static sewing paths retain their existing wavefunction
ownership.

The opt-in sewing timing records the accepted DMR promotion and any fallback
refold. The `accepted_wfc/restore_on_demand` phase records actual lazy
materializations even for short runs below the aggregate timer print threshold.
No INPUT change is required.
