# Native full-state to representative-K import

The response worker may prepare a field-selected native K mesh with
`td_kpoint_symmetry=1`. The producer remains a full-BZ, accepted zero-field SCF
state. This adapter does not run another SCF, read a restart file, or change the
fixed-sewing propagation equations. It retains the CPU/double, frozen-ion,
semilocal, nspin1 integer leading-band Berry manifold and KPAR=BNDPAR=1
support restrictions. Fractional density weights, including tiny smearing
tails, are retained. They are not rounded to integer occupations or zero.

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

The ordered mother/full-consumer coordinates keep the same convention, with no
modulo-G relaxation of their identity check. A propagation representative may
use the native reducer's folded convention. Its mother index is the unique
member of that representative's star whose native operation is the identity.
The adapter then proves, component by component, that
$k_{\mathrm{target}}=k_{\mathrm{source}}+G$, where every component of $G$ is a
representable signed int64 and the absolute residual is at most 1e-12. It rejects
noninteger offsets, ambiguous identity routes and meshes containing periodic
duplicate points. It does not search for a different mother point to make a
failed route pass.

`ResponseKBranchMapping.source_reciprocal_shifts` and
`ResponseBranchLayout.representative_reciprocal_shifts` contain these signed
triples in representative order. Full-BZ/identity-bypass evidence contains one
zero triple per representative. The compatibility check named
`representative_source_coordinates_max_abs` measures the residual after
subtracting the recorded $G$, rather than the raw coordinate difference.

## Numerical state and ownership

For representative r, the native identity route identifies full point j.
Psi, previous Psi, band energies and previous H/S select row j without
scaling. Already weighted occupations and DMK multiply by wk(r)/wk(j), which is
the star size on the supported uniform mesh. Existing full-state restoration
divides weights and DMK by the star size once. Wave functions receive no
star-weight scaling.

The image transformation validates finite nonnegative density weights, not a
second exact-zero/full-occupation rule. Native capture/restore uses the common
Berry occupation classifier; the post-import full-weight/DMK/DMR covariance
checks below remain required and unchanged. Passing a fractional weight through
the image transformation alone is not acceptance of its symmetry covariance.

This direct selection across integer $G$ uses the existing native LCAO
representation: `phi_operator.cpp` constructs AO Bloch sums with
$\exp(i2\pi k\cdot R)$ for integer image vectors $R$, with no $k\cdot\tau$
center phase. `td_folding.cpp` and HContainer folding use the same periodic
phase. The sewing matrix's Bloch phase is
$\exp(-i2\pi k\cdot L)$ for the native validated integer return lattice $L$;
the fixed-frame finite-A center phase is independent of k. These paths are
periodic under integer $G$, so no additional AO phase is applied by the adapter.

The image retains full physical DMR/saved DMR, rho/rhog and saved/core values,
potentials, vnew, energies and live/accepted real-space H/S. Each worker restores
these into its own owners, rebinds history to its own AO layout, resets K cursors
and captures its own fixed occupied set. The normal accepted-state path then
sews full Psi/DM, builds full DMR and folds endpoint H/S. Berry, current and raw
force continue to consume that full accepted state. Common-phase history is
rebuilt at each branch's propagation phase.

In particular, the ordered full grid remains the original mother grid for
Berry links, including its original $dk$ and center/link factors. The modulo-G
proof authorizes representative import only; it does not authorize independent
coordinate relabeling of full-grid Berry points. Focused Gamma3 native-owner
tests exercise 27-to-18 reduction with nonzero recorded $G$, selected numerical
state, restored full Psi/DMK/DMR, and accepted endpoint H/S plus the usual
compatibility gates. They perform no SCF, eigensolve or material propagation.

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
