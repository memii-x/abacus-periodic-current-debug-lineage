# Prescribed-motion traveling-orbital diagnostic

The optional `ABACUS_RT_TRAVELING_AO=1` path supplements the existing traveling
projector diagnostic with atom-centered AO phases exp(i v_I dot (r-R_I)). It
requires scalar CPU PBE, hybrid gauge, prescribed nuclei, explicit endpoint and
midpoint rates, one electronic step per ionic frame, native FFT slabs, and the
reference current reader (`ABACUS_RT_CURRENT=off`). Defaults remain unchanged.

The full exponent is evaluated pointwise. Grid quadrature integrates differences
from the same unphased AO samples; the native analytic zero-phase two-center
matrices remain the reference. Corrections cover overlap, kinetic energy,
position, canonical momentum, the midpoint connection, local potential and
complex-density contraction. The nonlocal quadrature uses both projector and AO
phases. The phase time derivative includes acceleration and the moving center
exactly once. Matrix energies/connections use Ry; velocity and input rates use
Hartree atomic units.

`ABACUS_RT_TRAVELING_RATES` names a file with header
`RT_VELOCITY_FRAMES_V1 nat nframes`. Each frame starts with the absolute electronic
step; atom rows contain the zero-based atom index and six Cartesian triples:
endpoint position, velocity, acceleration, midpoint position, velocity,
acceleration. Positions are Bohr. The parser checks the actual endpoint geometry.
The MD replay file separately supplies the matching drift velocities and nuclear
positions. Initial zero nuclear velocity and acceleration make the three basis
representations identical, so the same WFC bytes and occupations can be used.

The Zone propagator receives corrections at both Hamiltonian/overlap endpoints
and at the midpoint connection. Every trial returns occupied wavefunction columns
to form the full complex density matrix. The charge is normalized only after the
phase contribution has been added. Current 2 retains its existing k-derivative
expression but receives complex corrected H/S/position matrices. The direct
velocity receives the matching momentum and nonlocal-commutator increments.
Current 2's pre-existing electric propagation connection is retained for a
controlled readout comparison; it is not reinterpreted as the physical velocity.

`ABACUS_RT_TRAVELING_AUDIT=1` reports the unnormalized phase density increment
integrated over the native grid and the independent DMR/overlap-increment
contraction. Each MPI rank prints the same reduced result. The slab layout is
checked before sampling. Exactly zero velocity and acceleration bypass sampling
with zero correction banks; this does not approximate a small nonzero phase.
The geometric slab check is independent of automatic scalar planning, which is
disabled in this diagnostic. A planner eligibility predicate is not a layout
predicate.

The phase-density increment uses two complex matrix products and a pointwise
contraction. Its three bilinear terms are retained separately, including the
quadratic increment; no Hermiticity or small-phase approximation is used.
Rectangular complex-block tests compare against a long-double scalar contraction.

Force and total-energy reporting are not corrected-model observables; nuclei
must remain prescribed. Do not resume a production calculation from this
diagnostic's checkpoint without validating the changed representation and history.
Velocity phases do not establish basis completeness or numerical convergence.

Focused tests check the zero-phase limit, spatial and time derivatives against
finite differences of moving Gaussian orbitals, and the common-boost pair phase.
Headers retain only value-type dependencies or forward declarations; the new
sampling/rate types own vector and complex values. Complete periodic acceptance
also requires zero-speed agreement, charge/metric checks, a time-step check and
the same-state current comparison. A compiled implementation alone is not that
acceptance.
