# Native full-state to representative-K import

The response worker may prepare a field-selected native K mesh with
`td_kpoint_symmetry=1`. The producer remains a full-BZ, accepted zero-field SCF
state. This adapter does not run another SCF, read a restart file, or change the
fixed-sewing propagation equations. It retains the CPU/double, frozen-ion,
semilocal, nspin1 exact-insulator and KPAR=BNDPAR=1 support restrictions.

## Import and identity contract

Snapshots include `kmesh.points` (real64 N by 3), `kmesh.weights` (real64 N), and
`kmesh.spins` / `kmesh.global_indices` (int64 N). A preliminary shared-memory read
only checks common backend, material and process identity. It cannot authorize
an import.

The native adapter first checks the source's ordered metadata against its own
full consumer grid: absolute coordinate error at most 1e-12, relative K-weight
error at most 1e-12, and exact spin/global-index equality. It then constructs a
narrow K identity view from those checked source values. The ordinary native
identity calculation still uses the actual target AO, coefficient, FFT, sparse
topology, geometry and physics owners. Strict validation of the resulting
complete source identity must pass before deriving any target image. An opaque
source identity label is never copied into the expected target identity.

The first adapter requires identical reciprocal-coordinate conventions. In
particular, a Gamma mesh's original [0,1) point and a representative folded into
(-0.5,0.5] can differ by a reciprocal lattice vector. Such imports fail with an
explicit unsupported-convention error. Matching modulo a reciprocal vector and
copying coefficients would omit an AO gauge transformation and is not allowed.

## Numerical state and ownership

For representative r, the native map identifies the same-coordinate full point
j. Psi, previous Psi, band energies and previous H/S select row j without
scaling. Already weighted occupations and DMK multiply by wk(r)/wk(j), which is
the star size on the supported uniform mesh. Existing full-state restoration
divides weights and DMK by the star size once. Wave functions receive no
star-weight scaling.

The image retains full physical DMR/saved DMR, rho/rhog and saved/core values,
potentials, vnew, energies and live/accepted real-space H/S. Each worker restores
these into its own owners, rebinds history to its own AO layout, resets K cursors
and captures its own fixed occupied set. The normal accepted-state path then
sews full Psi/DM, builds full DMR and folds endpoint H/S. Berry, current and raw
force continue to consume that full accepted state. Common-phase history is
rebuilt at each branch's propagation phase.

## Compatibility evidence before the t=0 sample

Every field-subgroup import, including an identity-only subgroup, measures the
restored full DMK, full occupation weights and folded DMR against the mother.
It also checks overlap, generator and sewing-unitarity covariance through the
existing numerical kernel, with no diagnostic stream required. Local buffers,
map lookups and connections are prepared before entering the measurement
collectives. Local import failures are reduced before accepted publication.

Each recorded check contains `name`, `performed`, `measured` and `tolerance`.
The controller uses a fixed compatibility tolerance of 1e-8; the adapter rejects
larger tolerances. Density/weight checks report maximum absolute error and
maximum absolute error divided by the global maximum reference magnitude.
H/S checks retain the kernel's maximum absolute and relative Frobenius metrics;
Hamiltonian values use the native Ry convention. Passing these checks is an
engineering compatibility condition, not a bound on a material response error.

A full-BZ mother can have numerical or actual electronic symmetry breaking.
Compression is rejected when a measured residual exceeds its bound; the adapter
does not project rho or rebuild the potential to hide the mismatch. Full-BZ
imports keep their original exact-layout path and do not claim a compression
check. `ResponseBranchLayout` records the requested subgroup flag separately
from the native identity-map predicate and actual full/representative counts.

The branch emits its t=0 observation once after validation and continues from
step1. Full coefficients may differ by occupied-space gauge rotations, and
Berry phases should be compared modulo the polarization quantum. No claim of
bitwise equality between independently gauged full and sewn coefficients is
made.
