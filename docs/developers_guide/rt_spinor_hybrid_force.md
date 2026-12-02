# Spinor forces in the hybrid gauge

For `nspin=4`, `td_stype=2`, the electric dipole force and endpoint overlap
force follow the same spinor ordering as the Hamiltonian. An atom-local orbital
index is `2 * orbital + spin`. The scalar electric dipole integral acts only
between equal spins; its contraction uses the real part of the charge trace
of the **full spin block**, not the four real Pauli components in the usual DMR.
The implementation selects equal global atom-local spin indices, so it does not
assume that both spins are owned consecutively by each matrix process.

## Density and phase

The full complex density used by the nonlocal SOC and electric dipole terms is

$$D_{\mu s,\nu s'}(R)=\sum_k e^{i2\pi k\cdot R}
 e^{i A_{\rm Ha}\cdot R_{\rm Cartesian}} Q_{\mu s,\nu s'}(k).$$

Here Q is the existing column-major DMK convention; `cal_dmr_full` transposes
storage into row-major atom pairs without conjugating matrix entries. Its
explicit-phase overload applies the supplied lattice phase during accumulation.
The original overload retains its static, phase-free behavior. The force caller
uses `TD_info::get_phase_hybrid()`, the same endpoint phase as the Pauli DMR and
Hamiltonian folding. Neither the dipole contraction nor the nonlocal force
adds another phase. Kinetic and local potential forces retain their existing
phase-dressed Pauli DMR input.

## Overlap force

The hybrid branch skips the static energy-weighted overlap force and calls the
endpoint overlap kernel instead. That kernel consumes full spinor H, S and Q.
The real-space overlap derivatives contain the scalar orbital derivative on
both spin diagonals. Matrix products retain spin coherences of H and Q; the
final trace sums all global spinor diagonal entries belonging to each atom.
No Pauli transform or extra factor of two belongs in that trace. The existing
factor of two in the basis-derivative expression is unrelated to spin degeneracy.
The electric field entering both force terms is converted from Hartree to
Rydberg once.

## Verification boundaries

`MODULE_ESTATE_dm_cal_DMR_test` checks the explicit-phase full-spin density
(including spin coherences), static overload, and endpoint overlap contractions
at finite phase on one, two and four MPI processes. Spinor tests use a single
spin multiplicity with `nspin=4`; four spin channels would be a different layout.

`MODULE_LCAO_td_pot_hybrid_force_test` links the production operator and numerical
position integrals. It compares each atom and Cartesian force component with
central differences of the electric dipole energy at fixed AO coefficients,
using two Si atoms, two radial s orbitals and complex spinor coefficients. It
also checks that spin off-diagonal density changes leave this force unchanged
and that zero electric field gives zero dipole force. The spin charge trace
also reproduces the scalar operator force to 1e-14 Ry/Bohr.

This fixed-coefficient dipole test is **not** a total-force derivative of a
normalized evolving state. Static total-force finite differences, zero-field
RT/static agreement and finite-field trajectory checks must be reported
separately. This change does not implement hybrid stress or certify CoF2 TD+MD.
No INPUT defaults or parameter parsing are changed.

## Observed checks (2026-12-03)

Exploratory GNU/OpenMPI, LP64 OpenBLAS/ScaLAPACK, Release, LibRI/Libxc build:
full `abacus_std_para` linked. The binary SHA-256 was
`3f01ef567d77ab6f8419035f62f097ee87e2e17e557fc63055be8ba0f1a10a30`.
This is a build from base `f43a9d2dacb016f68f87bbb7806a1c83e5531375`
plus the recorded source patch, not a formal production binary.

- DMR/overlap selection: 11 tests passed on each of 1, 2 and 4 MPI ranks.
- Production dipole test: 2 atoms x 3 directions x 2 central-difference steps
  (0.002 and 0.001 Bohr), absolute tolerance 2e-6 Ry/Bohr; passed. Zero field,
  off-diagonal spin coherence independence and scalar charge-trace equality passed.
- Distorted Si2, PBE, norm-conserving scalar Dojo, DZP 8 Bohr/60 Ry orbitals,
  2x2x2 Gamma mesh, 32x32x32 real-space grid, SCF threshold 1e-11:
  12 displaced nspin=4 ground states, displacement 0.002 Bohr, all converged.
  Maximum total-force versus energy-difference discrepancy: 6.91153e-5 eV/Angstrom.
  Center nspin=1/nspin=4 force difference: 5.13e-8 eV/Angstrom.
- Same fixed-ion geometry, nspin=4, td_stype=2, 0.05 fs electronic time step,
  three force frames (0--0.10 fs): zero-field force differs from the static
  center by at most 2.0e-10 eV/Angstrom. The finite-field run completed with
  nonzero endpoint vector potential (last Ax = -9.3206467393600225e-5 Ha a.u.).

The static energy differences re-converge the ground state; they do not hold a
nonstationary propagated state fixed. The finite-field run only verifies the
actual call path and finite outputs. A matched full-force finite-difference
oracle must preserve the same normalized spinor state and gauge across displaced
geometries; that check is not present here. It remains an acceptance gap, as do
moving-ion TD+MD, magnetic-material tests and CoF2 production validation.

### SOC initial-state limitation

The corresponding fully relativistic Dojo Si test did not meet the same 1e-11
SCF threshold within 100 iterations. Its attempted zero-field propagation then
stopped at electronic step 2 with `Missing or changed frozen RT occupation layout`;
that result is a failed initialization, not an accepted zero-field regression.
A bounded retry kept the threshold fixed, changed only magnetic mixing beta
from 1.6 to 0.4 and raised the iteration limit to 200. It still reported
`SCF IS NOT CONVERGED` (last density residual 8.4759e-8). The retry driver rejected
the static state and did not launch the dependent zero/finite-field branches.
The root cause of that SOC initial-state convergence floor was not isolated;
no tolerance was relaxed, no force-kernel conclusion is inferred from this
failure, and no SOC material-level acceptance is claimed.

Raw local verification evidence is under the owning project's
`data/rt-spinor-hybrid-force/`: `builds/build-6` (MPI density/overlap tests),
`builds/build-9` (final dipole/scalar test), `verification-1` (16 scalar-PP
spinor/static/RT calculations), `verification-soc` and
`verification-soc-mix04` (failed SOC initialization and bounded retry).
The build scripts retain their original paths through a junction from
`tmp/rt-spinor-hybrid-force` to `data/rt-spinor-hybrid-force/builds`.
