# Prescribed-motion nonlocal current diagnostic

This research branch compares the traveling nonlocal pseudopotential with its
stationary-projector form in the same scalar LCAO space. The default diagnostic
does not change the orbitals; the separately enabled full-basis path is described
in [traveling_orbital_diagnostic.md](traveling_orbital_diagnostic.md).
For the projector-only path, the initial coefficients, occupations, ionic path and
electromagnetic gauge are unchanged. The physical initial state is therefore
identical, including at a nonzero-velocity restart.

The nonlocal projector on center K carries exp(i v_K . (r-R_K)) in Hartree atomic
units. Numerical quadrature computes the difference from the unphased overlap;
the native two-center integral supplies the unperturbed overlap. The correction
to the Hamiltonian includes both cross terms and the quadratic product of the
overlap differences. The independent direct-velocity correction is i[delta V,r],
using matching projector moments. The exponent is not truncated in velocity.

The scalar Zone propagator receives the correction at both old and new endpoints.
The existing moving-basis connection is retained. The usual self-consistency loop
updates charge, Hartree and PBE exchange-correlation potentials. Current 2 uses the
corrected physical H with its original k derivatives, overlap and position matrix.
The optional direct-velocity observer uses the same accepted wavefunction.

This diagnostic requires a prescribed ionic trajectory because it does not modify
the force or total-energy accounting. Its force and energy outputs are not
corrected-model observables. It is restricted to scalar hybrid-gauge LCAO and to
the tested no-boundary-crossing short window. Do not reuse its checkpoint as a
production continuation of a corrected Hamiltonian without validating history.

Environment options, all off by default:

- ABACUS_MD_TRAJECTORY: text file with header ABACUS_MD_TRAJECTORY_V1, atom count,
  frame count; each frame has an absolute MD index and atom rows with zero-based
  species/local identity, unwrapped fractional position, drift velocity and
  endpoint velocity. Both velocities are Hartree atomic units. The replayed
  initial state must match the first frame.
- ABACUS_RT_TRAVELING_NL=1: apply the projector correction. Requires the trajectory.
- ABACUS_RT_TRAVELING_QUADRATURE=refined: use 280 radial and 302 angular points
  instead of 140 and 110. This changes quadrature accuracy, not the phase order.
- ABACUS_RT_COMPARE_VELOCITY=1: also write current_tot.txt on the accepted states
  observed by out_current=2. The original output remains current_tot_comm.txt.

Disable ABACUS_RT_ENDPOINT_BANKS, ABACUS_RT_PREDICT and interval reuse for these
initial diagnostic runs. Validate the unmodified-baseline replay, propagation
markers, exact shared initial occupations, nuclear path and quadrature convergence
before quoting a physical current difference. A nonlocal-only result does not
quantify the additional finite-space change from velocity-boosted orbitals.
