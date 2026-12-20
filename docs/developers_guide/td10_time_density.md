# Mobile RT density initialization and overlap gradients

The ordinary scalar CPU PBE calculation can use a temporal extrapolate for
its initial SCF density. This is an automatic preference on the existing
mobile path. It does not parallelize propagation in time.

## Density and field clock

For a fixed cell of volume V let d(j) be V times the difference between the
accepted density and the spherical atomic density at frame j. The existing
ionic predictor adds

    [d1 + alpha (d1 - d2) + beta (d2 - d3)] / V

to the current atomic density. Here d1 is the most recent accepted field.
Nearly collinear displacements do not in general determine the curvature of
the electronic response. For a sinusoidal drive with frequency f in cycles
per fs, set theta = 2 pi f dt. For a constant plus a cosine and sine of this
frequency, the exact three-frame recurrence is

    d(j) = d3 + (1 + 2 cos(theta)) (d1 - d2).

It follows by applying the characteristic polynomial
(z-1)(z-exp(i theta))(z-exp(-i theta)) to the three modes. The small-angle
limit gives the quadratic time extrapolate. A finite pulse, transients and
nonlinear response contain other frequencies, so this is only a guess.

The solver corrects the already normalized ionic guess by replacing the
two difference coefficients with 2 cos(theta) and -1. It normalizes again,
updates the potential and then enters the usual first iteration. This can
differ slightly from replacing the coefficients before normalization.
No previous matrix factorization, occupied band truncation or approximate
residual is used. The same-geometry direct density update and its existing
secant fit supply subsequent inputs. A failed contraction returns to host
mixing. The accepted state always has a full double precision grid evaluation
and the original convergence checks. Timing improvements can come from both
the change of initial density and the change of mixer.

## Selection and restart

All ranks must accept the ordinary host trial path, frozen Gaussian
occupations and split mobile propagation. The temporal seed additionally
requires three stored charge differences, the original second-order charge
history, a single active Gaussian pulse, a carrier below the sampling
limit, and a propagation threshold at most 1e-6. Initial charge/potential
diagnostics and non-normalizing density inputs retain their original
behavior. Explicit predictor or mixer overrides take priority. Fixed
occupations, spin-polarized and reduced-zone runs retain their prior density
policy. A log entry named RT_TIME_SEED records the electronic step and
coefficient. The setting does not change the field clock or the time step.

The join frame uses the original stored input with the wavefunction held
fixed. The two prior differences restored by the scalar restart reader
and the accepted join density provide the next three-frame history.
The predictor does not retain any independent history across restarts.

## Overlap gradients

Build an immutable list of image blocks for each new geometry after the
derivative containers have been allocated. Resolve their addresses before
entering OpenMP. Each block owns disjoint output elements. Retain the
unwrapped midpoint, local spin-pair checks and orbital indexing. Request
only derivatives from the two-center integrator. Worker exceptions are
re-thrown in block order after synchronization.

## Verification

Run MODULE_LCAO_zone_policy_test, then compare equal restart frames,
ion intervals and field histories. Pair against a tighter propagation
reference as well as the regular solver. Compare force components, dipole
or current, magnetization when applicable, and a restarted continuation.
The number of SCF iterations and the wall time must be recorded separately.
