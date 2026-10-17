# HSE phase-fix continuation: read-only Berry observer

This is an isolated validation branch based on restart-repair commit
`e823bbf33bbca470099c03e3233ef94c894e280d`, itself based on HSE phase candidate
`5477d6c4b16b22604fe33ff7902356fcf02c6cf4` plus physical shifted-erf support.
It deliberately keeps the original midpoint-overlap normalization and does not
add occupied-space orthonormalization. None of this observer/restart code belongs
to the input-phase upstream PR.

`berry_phase true`, `gdir 0` enables `OUT.<suffix>/berry_pol.csv` in fixed-ion,
full-grid LCAO TDDFT with `nspin=1`, `symmetry=-1`, and `kpar=1`. Only the
integer-occupied insulating MoS2 validation case is being exercised. The first
sample includes the replayed saved endpoint; subsequent samples use the same
zero-based electronic counter as current and vector-potential output. An
unconverged electronic state is not observed.

The implementation reuses the official first-order orbital-link integrals and
Berry string averaging. It adds the endpoint spatial-gauge factor
$\exp(i\mathbf A_q\cdot\mathbf R)$, as in private baseline
`06e679f01ca1727939663c2da08d580c960c60b4`, without importing its higher-order
moments, symmetry reconstruction, normalization or propagation changes.
It also retains that donor's one-point-string closure by a reciprocal lattice
vector, necessary for observing the slab's single k point along z.

For fractional electronic/ionic lattice phases $p_i$, the observer writes raw
$P_i=p_i|\mathbf a_i|$ in e bohr and Cartesian polarization
$\mathbf P=(e/\Omega)\sum_i p_i\mathbf a_i$. The SI conversion matches historical
ABACUS output. Printed phases retain their polarization branches; analysis must
unwrap each lattice phase with its spin-degenerate quantum before projection.
Absolute branches and initial offsets must not be equated across different runs.

Orbital integrals are initialized once for the fixed geometry. Observation takes
const wavefunctions and does not reconstruct density, modify occupations, or
write to propagation H/S. ESolver only constructs the observer and requests a
sample. Header includes are required for the owned stream/vector types; no
global dependencies are introduced below the solver assembly point.

Focused checks: `MODULE_IO_rt_berry_math` covers finite-A phase sign, oblique
lattice projection, and constant polarization-quantum shifts. Full executable
compilation and a 14 to 15 fs restart are separate runtime gates. Historical
MoS2 K8 x-field curves provide drift context, not a controlled comparison with
the present K12 y-field trajectory.
