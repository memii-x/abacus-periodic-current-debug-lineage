# Current direction product reuse

`cal_velocity_basis_k_with_phase` builds H(k), S(k) and S(k)^-1 for the
current k and spin before calculating the three velocity directions. The
product H(k) S(k)^-1 is independent of direction and its consumers are
read-only. It is now calculated once immediately before the direction loop,
instead of three times. The zeroing, ScaLAPACK descriptors and GEMM beta remain
unchanged. No matrix is cached across k points, calls, accepted endpoints,
spins, changing field phases or geometry.

This optimization applies to the shared current kernel, not only subgroup
runs. No INPUT, units, weights or propagation formula changes. The remaining
direction-dependent position and H/S derivative matrices are still rebuilt.

The production-linked `MODULE_IO_td_current_io_comm_test` includes an analytic
inverse/dense-reference test for noncommuting H/S, three distinct nonzero
position directions, two different spin Hamiltonians and weighted current.
This R=0 fixture isolates the commutator; the separate accepted-phase fixture
exercises nonzero R and derivative terms. They are not an all-material or
long-trajectory validation.

Verification on the uncommitted candidate based on 40b89cdd passed one CTest
target with 11 GTests, plus all three `CurrentCommutator.*` cases at MPI2 and
MPI4 with OMP1. Rerun and record source/binary identity after publication.
Removing two of fifteen matrix products per k does not establish a wall-time
speedup. End-to-end speed and the loose-SCF long subgroup discrepancy remain
separate verification requirements.
