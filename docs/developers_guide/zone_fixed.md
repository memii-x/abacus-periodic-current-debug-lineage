# Scalar full-grid propagation in the fixed sewing frame

For a frozen, nonmagnetic system with a full identity map, the CPU owner of
a k point can do the fixed-frame change of basis locally. This path retains
the host's accepted state, density distribution, observable and force code.
Use symmetry 1, td_fixed_sewing_frame 1 and td_kpoint_symmetry 0 for the
identity grid. The ordinary zone eligibility rules still apply. This path
is limited to nspin 1 without onsite U or exact exchange.

The optional ABACUS_RT_ZONE=feedback path takes an immutable copy of the
step's frame in the first iteration. The copy lives with the zone sweep for
this interval. The existing interval reuse and FFT plan are disabled for
this case because their cache stores physical operators. ABACUS_RT_ZONE=check
retains the native reference on supported layouts. With the zone switch off
the default propagation is unchanged. The reduced grid still uses the native
restoration path. No new input parameter is required.

For each privately folded operator, with D the diagonal unitary phase matrix,
the two generators in the CN midpoint use the propagation frame. For each
of the current and historical operands, form

    S' = D_stage† S D_stage
    H' = D_stage† H D_stage − S' V

where V is that operand's own diagonal electric connection in Ry. The
incoming occupied columns use D_left†. Use D_right† S_right D_right for
orthonormalization and D_right† H_right D_right for the physical band
energy. The endpoint energy has no connection term. Rotate the columns
back with D_right before emitting the occupied density or returning columns
to the host. The occupations already contain spin degeneracy and k weights.

ZoneMath.ScalarFixedFrameReturnsPhysicalColumnsEnergyAndDensity independently
solves a two-AO example with a nonzero k, translated atom pairs, distinct
historical and current connections, and different endpoint phases. It checks
the physical coefficients, band energy and real-space density. The short
integration test compares a complete 14³ grid with its 504 representative
points at a finite z-directed probe. These checks do not establish long-time
convergence, transfer to another spin channel, or acceleration of an arbitrary
mesh.
