# Collinear real-time density replay

The optional input-density companion now supports the ordinary mobile
collinear full grid with fixed occupations, PBE, and a single pool.
The spatial eligibility rules still apply. The Gaussian seed metadata
continues to apply only to the scalar companion. The RTHSEND4 Hubbard
endpoint has a separate format and ownership contract.

At a paired checkpoint write the last full input charge for both spins.
Store the differences needed by the next charge prediction before
`after_scf` shifts them. RTD4 uses the RTD2 header and cell identity,
sets the magic to 0x52544434 and has two spin channels. For each age,
store spin 0 followed by spin 1 in global FFT order. Age 0 holds the
input charge. The following zero, one or two ages hold the previous
differences as determined by the charge extrapolation order.
The shared ionic displacement history is stored once. RTD2 and RTD3
retain their binary layouts. Old checkpoints without the optional
companion can still take the earlier reconstruction path.

The wave is fixed at the replayed step. The regular eigensolver sweep
that populates both spin banks does not run there. Immediately after
restoring the input potential, assemble the first k point of the first
channel and the last k point of the second channel. Otherwise a consumer
may build the second bank after the converged potential update, mixing
two time levels in the energy-weighted overlap force. The replay still
checks the full charge residual. Its wave coefficients and weights come
from the original WFC records.

Verify the time, field, both spins' WFCs, force components, velocity,
total and individual k currents, and total moment across the checkpoint.
Repeat once with a different process distribution. Compare the overlap
force before subtracting the mean. The Python restart test checks
channel count, occupancy compatibility and missing history. The cluster
comparison is against an uninterrupted trajectory, with and without
the complete first-frame Hamiltonian sweep.
