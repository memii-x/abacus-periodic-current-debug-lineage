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

## Representative propagation

For a scalar nonmagnetic fixed-frame run with symmetry reduction, feedback
assigns whole representative k points to ranks. Their weights include spin
degeneracy and star multiplicity. Each iteration returns occupied columns in
the physical endpoint frame and updates the band energies. The host forms
the weighted density matrix and restores every star before building the
grid density. No direct Fourier sum over representatives is used. Rejected
trials always start again from the accepted left endpoint. The diagnostic
density=sewn indicates this route. Its elapsed time includes restoration.
Check mode compares returned columns and band energies against the native
propagator. The restored density is computed by the same host in both modes.

## Optional force experiments

ABACUS_RT_FORCE=diagonal selects the distributed hybrid-gauge overlap
contraction. Given the weighted stored density D and physical H, solve

    S^T X = conj(H) D

so X is the transpose of D^T H† S^(-1). For each local column i belonging
to an atom, sum the real parts of 2 X_ji G_ji - D_ji P_ji over owned rows j.
G and P retain the original overlap-gradient and field-dependent folding.
Reduce the per-atom values. This eliminates the inverse and six square
products used solely for their diagonals. No Hermiticity of H is assumed.

ABACUS_RT_SKIP_EDM=1 skips unused energy-density construction for ordinary
hybrid-gauge TD force evaluation. Fixed-frame diagnostic snapshots keep
their full energy density. The force still uses the physical density and
the original field clock. Both options default to the original behavior.

## Trial density restoration and endpoint lifetime

With ABACUS_RT_SEW=batch, the fixed-frame restoration streams members of
a small group of stars in host order. Each rank assembles its part of the
weighted representative densities before one group reduction. Local
rotations can then run in parallel. Consumers still see every physical k
point in order and run outside the worker region.

ABACUS_RT_ENDPOINT=defer keeps the accepted real-space Hamiltonian and
overlap history. On interior electronic steps of a compatible scalar PBE
MD interval, the standard total current reads accepted density matrices
and the arrival phase. It does not need a second copy of every physical
H(k) and S(k). Retire the old provider on that step and skip the unused
fold. The full endpoint is formed for the last step before the force,
for replay, and whenever a consumer such as a diagnostic or the
commutator current requires the matrices. Both options default to off.

## Whole-point scalar overlap force

With ABACUS_RT_FORCE=occupied the ordinary scalar or collinear CPU
calculation assigns complete k points to ranks. Each spin uses its own
Hamiltonian, occupied extent and exact band weights. Scalar dimensions
are explicit and may be odd. The overlap gradients and the field
derivative use the same physical arrival phase as the reference.

ABACUS_RT_FORCE=endpoint is for the nonmagnetic fixed sewing frame.
The force call borrows full-grid weights from the accepted state. A
collective exchange moves existing physical endpoint H and S blocks
to the same owners as the wavefunction columns. Never use a
representative-only weight table on the physical grid. Solve the
conjugate-transposed metric system for the occupied columns, contract
the three derivatives locally and reduce per-atom contributions in
physical k order. The endpoint itself remains read-only except for
the ordinary k cursor. Requests for original overlap diagnostics
retain the reference route.

## Batched real density and accepted full-grid blocks

ABACUS_RT_DMR=batch groups streamed local density matrices for the real
scalar or collinear density. Build the pair and translation plan for the
current trial only. Each worker owns distinct output images. Within each
image, sum in the original callback order, including the final short batch.
An invalid callback latches the failure until the producer has finished its
collectives. Require complete coverage before publishing the result.

ABACUS_RT_RETAIN=dmk keeps one trial of restored physical density matrices
for scalar reduced feedback. On acceptance, compare the trial generation,
representative values, weights, map, layout and phases across the group.
Move matching blocks and the real-space density together. Rebuild both
on a miss. Replay and diagnostics use the original restoration route.
The optional retained buffers have a memory cost proportional to the
local AO tile times the number of physical k points.


## Representative densities, real-space history and current files

For a fixed scalar sewing frame with zone feedback, set ABACUS_RT_DMK=zone
to share the accepted trial's physical occupied columns once among BLACS
owners. Each rank computes its AO tile of the representative density at
the full star weight. The existing restoration then distributes the star
weight. ABACUS_RT_DMK=check preserves the distributed result and measures
the maximum element difference on every trial. Batched rejection of an
invalid member must never let the retention buffer index it.

ABACUS_RT_HISTORY=real stores the wavefunctions and versioned real-space
H and S in eligible converged scalar fixed-frame steps. Keep the final k
cursor and matrix views. Initialization, replay, response, output of
checkpoint matrices and diagnostics retain the dense history.

ABACUS_RT_IO=threads parallelizes appends of separate k files on the
writer with at most eight workers. Spin labels and the total retain their
original order. A failed append suppresses the total and propagates the
error to every rank. A set of individual files can have different tails
after failure, as with an interrupted serial write.

## Optional next-density selection

ABACUS_RT_SCF=direct tries the full output as the next input in a scalar
PBE propagation step. Only an observed residual ratio at most 0.1 keeps
this choice active after the first update. Otherwise the original
Broyden mixer receives the actual pair from that iteration and handles
the rest of the step. The unmixed output is saved before normalization
for the energy correction. The solver still evaluates the original
residual and checks convergence on every trial. No trial can skip the
acceptance check. Replay and ground state keep the original mixer.
Changing the iteration path can change observables at finite tolerance.
Record it separately from equal-iteration optimizations.


## Scalar checkpoint geometry

A binary LCAO wavefunction uses AO rows in species, atom and orbital
order. Gathering positions in domain order can silently exchange rows
of like atoms. For scalar hybrid-gauge TD restarts or binary checkpoint
output, serialize the synchronized backing cell on rank zero in its
original order. Keep direct positions, velocities after the second
Verlet kick and lattice entries at round-trip precision. For a Direct
restart use the image specified by that input instead of a domain
boundary snap. All ranks see an output failure before the MD marker.

This does not repair earlier files which already lost their ordering or
precision. A fixed-ion checkpoint within an electronic interval needs the
matching electronic marker, wave generation and MD geometry. A mobile
checkpoint also needs matching half-step and velocity state. Compare the
shared frame before joining segments, then verify a real propagated step.


## Scalar grid and physical endpoint

ABACUS_RT_GRID=scalar caches the real orbital values, image-pair
ranges and relative matrix offsets owned by a scalar FP64 CPU geometry.
Only the ordinary symmetric density uses this route. Every call supplies
its current potential or density matrix. For the local potential, each
worker has a private accumulation buffer. The existing upper-triangle
completion and distribution still run. A new ionic geometry constructs
its own plan. No density or force interpolation is frozen. Per-rank
storage scales with the number of locally supported orbitals times
mesh points. The plan reports its payload separately.

ABACUS_RT_ENDPOINT_FOLD=k schedules physical endpoint matrices over k
when nested parallelism is disabled. Each matrix uses the original
real-space order. All ranks check errors before accepting a bank.

## Scalar density response

ABACUS_RT_SCF=secant learns a short inverse response from differences
of two actual trials at the same electronic step. For residual r=y-x,
orthogonalize v=r_old-r_new while transforming w=y_new-y_old by the
same operations. The next input is y plus the sum of (v dot r) w.
Use distributed dot products, discard dependent directions and reject
a correction as large as the residual. The contraction fallback still
applies. Keep the raw output for the energy correction, normalize the
new input, and accept only the original full electronic residual.

History in this mode lives inside one ionic interval. Only a fixed
geometry can carry directions across consecutive electronic steps.
Neither the history nor a difference between unrelated fields enters
the wavefunction or the checkpoint. A restart learns new directions.


## Additional scalar CPU options

For uniformly 13 orbitals per atom and tiles of 27, 36, 60, 64, 75 or 125 points,
ABACUS_RT_GRID=scalar13 packs the private density and potential blocks
with leading dimension 16. Each tile keeps its physical row count, including
empty local tiles used to determine the stride. Padding stays private. Kernels
can use the configured LIBXSMM dispatch or ordinary BLAS. Other geometries
fall back to the scalar plan. ABACUS_RT_ATOMS=threads discovers image
hits in parallel within species, then attaches them in original atom order.

ABACUS_RT_FVL=dense contracts each active force tile against both
directions of the actual density blocks. Reuse the support graph, not
the orbital values. The native force interpolation can differ from the
interpolation used for density. Preserve the native derivatives and the
factor of two. ABACUS_RT_FVL=check computes both local contributions and
keeps the native one. The dense route is scalar, force only, without
stress. Packed matrices cost quadratic space in the local tile width.

ABACUS_RT_POSITION=threads computes disjoint bra rows of the real-space
position operator in parallel and reuses the three block lookups for
each image. Positions and integrals are rebuilt on ion changes.
ABACUS_RT_IO=team is for one scalar k pool on a shared filesystem with
identical global k order. The already reduced k samples are divided among
ranks. Each file has one writer and is flushed and closed on each call.
A collective failure suppresses the total. Rank zero adds all samples
in the original order and writes the total only after the k files succeed.

ABACUS_RT_SCF=spectral extends the short secant fit on the unrepresented
component of the residual. Use the most recent measured v dot w as its
scalar response. Keep the fitted component unchanged. The correction
size check, contraction fallback, full residual and convergence test all
remain in force. Discard fit history at ionic boundaries and on restart.
These environment options are independent engineering controls. No
combination is implicitly selected by the number of atoms or ranks.

ABACUS_RT_SCF=channels uses the same eligibility, first-fit rule and
fallback as spectral_start. At the first trial of each moving-ion step,
partition real grid points by the binary exponent of the output density.
Fit an independent scalar inverse-response slope per range using all
orthonormal secants from this step. Apply it only to the residual outside
the measured subspace. Use the original scalar slope for unresolved or
noncontractive ranges. The added component is charge neutral. Check
the full trial residual, forces, current and restart before accepting
results from a new material.

ABACUS_RT_SCF=recycle and recycle_channels opt into one-step response
reuse on the ordinary mobile scalar PBE path with one propagation per
NVE step. They retain the spectral and channels policies respectively.
A converged step may supply pairs measured before any mixer fallback.
For residual r, fit the current secants first, with a = V^T r. Project
the remainder on the previous step with b = V_old^T (r - V a). Use
W a + W_old b plus the local model of r - V a - V_old b as the correction
to the next input. The first trial has no local model. No pair spans
two fields or geometries. These vectors live on the fixed real-space
charge mesh, with no transfer of orbital coefficients or density matrices.
The next step consumes the fit once, subject to source, mesh, mode and
step checks. Cold starts and native restarts have no fit. Check force,
current and restart tolerances because the iteration sequence may change.

ABACUS_RT_SCF=spectral_start is an opt-in experiment for ordinary mobile
scalar steps that already qualify for spectral fitting. The first plain
trial supplies a direction. If the second residual decreases and a bounded
correction is available, try that correction once even when the residual
has decreased by less than a factor of ten. In that case the next residual
must be at most one percent of the first to stay on this path. A miss sends
the current input and output pair to the original mixer for the rest of
the step. The convergence threshold is unchanged. The sequence of trial
densities can change, so check the resulting forces for the target system.

ABACUS_RT_GRID=scalar_mixed packs 13- and 27-orbital species together
for scalar CPU integration. Each atom supplies the true left width and
a padded right stride of 16 or 32. The private block starting at native
offset p begins at p + floor(p/4), leaving space for the padded rows
because both stride ratios are below 5/4. Only the physical columns
enter H and the density contraction. Other species widths or tiles
above 125 points use the ordinary scalar plan.

ABACUS_RT_SLAB=pair can redistribute local quadrature for a four-rank
CPU scalar PBE trajectory. It leaves the FFT grid unchanged. Use ranks
0 and 1 on one socket and 2 and 3 on the other. An outer rank with no
orbital support can take an adjacent segment of the inner rank's planes.
The full-grid support counts are checked at every geometry change before
publishing the new integration boxes. The potential travels to the helper
and its density increment returns to the FFT owner. Local force terms
retain their usual reduction. Other grid consumers must use the original
layout until they implement the same mapping.

### Optional CPU force kernels for mobile runs

* `ABACUS_RT_2C=ylm` reuses the last solid harmonics on each CPU thread.
  All three Cartesian displacement components must match byte for byte.
  The cached degree must cover the requested degree. Value and gradient
  recurrences have separate entries. Hessian requests are evaluated afresh.
  No radial integral or matrix element is carried over between geometries.
* `ABACUS_RT_FVL=shell` uses the existing scalar force panel eligibility
  and shares radial-orbital evaluations between the magnetic components of a
  shell. `shell_check` also evaluates the conventional reference. Stress
  and spinor calculations retain their original path.
* `ABACUS_RT_CC=atoms` assigns independent CPU nonlinear core correction
  rows to OpenMP threads while preserving reciprocal-vector order per atom.

These switches are independent. Validate force components against the same
initial state and SCF algorithm before measuring the effect of a changed
iteration history.

### Real scalar operator exchange

`ABACUS_RT_BANK=real` keeps distributed real scalar H(R), S(R) and
derivative values in FP64 during rank exchange. The receiver applies the
original permutation and sets every imaginary component to zero. All
participating ranks must agree on the real format. Spinor and complex
operators retain the complex exchange.

Only the most recent permutation and its full rank-ordered description are
retained per thread and element type. Reuse requires the same global
dimension, rank, atom pairs, local orbital order and translations. Fresh
values are packed and exchanged every time. Changing a coordinate or a
field cannot reuse an earlier matrix element.

### Scalar force windows and hybrid history

`ABACUS_RT_FVL=window` applies the existing scalar13 or scalar_mixed
mesh support to each directed atom-image block instead of assembling a
dense square matrix per grid tile. Scratch space holds one output panel
and the force-specific radial values and gradients. The reverse block is
read from its own offset. Never reuse the density interpolation for a
force derivative. The smaller multiplies can be slower on compact tiles.
`window_check` evaluates the standard force too and keeps that reference.

`ABACUS_RT_HISTORY=scalar` selects real-space history on eligible ordinary
scalar hybrid steps. This retains the accepted H(R), S(R), source version,
every exported wavefunction column and the live first and last k updates.
The next step folds the history at its own phase. Explicit H/S outputs,
periodic checkpoint steps and the response worker retain dense history.
No field, occupation or coordinate is kept fixed between steps.

### Optional density construction at convergence and on the grid

* `ABACUS_RT_DMK=zone` also permits an ordinary unsewn, single-spin
  fixed-occupation feedback endpoint. At acceptance the k owners assemble
  the occupied columns before releasing the current trial. Each BLACS rank
  constructs its own weighted density rectangles. The host wavefunction
  export still runs. In this mode `check` uses a temporary preview to
  compare the rectangles and keeps the native result. Trials that do not
  have the required layout retain the original density reconstruction.
* `ABACUS_RT_RHO=cluster` groups consecutive full-row products for a single
  target atom image. A LIBXSMM offset reduction writes into that target.
  Short groups, partial row windows and unavailable kernel shapes continue
  through the existing scalar products. The potential integration order
  and force kernels are independent of this choice.

### Per-species radial integrals on a fixed reciprocal grid

`ABACUS_RT_RADIAL=species` keeps a separate CPU double-precision table
for each of the valence density, numeric core density, nonlinear core
force and charge correction force. Each table compares the ordered
reciprocal shells, lattice scale, volume, radial mesh, integration
weights, density values and numeric convention. Any changed input
recomputes that entry. The original zero mode, normalization and
integration order stay local to each path. Atomic phases, coordinates,
structure factors and real-space densities remain live. Set
`ABACUS_RT_RADIAL_TRACE=1` to measure hits per process on stderr.

### Scalar scratch reuse and fixed-width force gradients

With `ABACUS_RT_WORK=arena`, scalar commutator current and overlap
force borrow storage in turn on the calling thread. The live extent is
cleared before every fold. Nested calls have distinct buffers. A scalar
density sweep owns a separate accumulation slot until the interval ends.
Only storage survives a change of operators. The inputs and all matrix
elements are evaluated again. The retained scratch may raise resident
memory between calls. Scalar current needs only the live k tile and
writes the three moment products directly into it.

`ABACUS_RT_DPHI=direct` specializes the shell and window force paths
for the 2s2p1d and 4s2p2d1f non-spline layouts. Use the original radial
stencil and spherical-harmonic gradient with fixed-size local arrays.
Other shell layouts and the spline branch retain the general evaluator.

### Sharing position integrals and XC transforms

`ABACUS_RT_POSITION=shared` stores the three bare position components
already evaluated by the scalar hybrid Hamiltonian. An ordinary
commutator current may take them once on the same step, after checking
the TD object, overlap, rank layout and image graph. The consumer
retains its own field phases. A miss uses the threaded position path.

`ABACUS_RT_XC=grid` allows the scalar PBE CPU path to use the existing
valence transform from Hartree for the gradient and the first transformed
real core density until the next initialization. Reuse of the converged
XC potential for the nonlinear core force additionally requires the same
real and reciprocal densities across all ranks. The force call owns the
storage. `ABACUS_RT_XC_TRACE=1` reports the reuse counts per rank on
stderr. All Fourier grids, output intervals and stopping criteria stay
unchanged.

### Optional file ownership and compact potential panels

`ABACUS_RT_IO=streams` preserves the single-pool, one-channel team
distribution of per-k files and opens an append stream on its owning
rank for the duration of the MD loop. Every electronic step still writes
and flushes its complete record. The total file is handled as before.
This requires one open descriptor per local k point. A new MD loop has
no inherited handles. Outside that scope use the existing writer.

`ABACUS_RT_VL=panel` uses per-thread compact upper blocks on supported
scalar panels with LIBXSMM. Adjacent tiles with the same destination
can contribute through an address-based GEMM reduction. A partial
window keeps its original shape. After all workers finish, sum their
contributions and restore each reverse image with the original transpose.
Neither the support radii nor the set of image pairs changes.

### Cumulative progress for scalar trial densities

`ABACUS_RT_SCF=cumulative` uses the within-step channel model on eligible
mobile scalar trials. It has no fitted state across steps. It tracks a
reference residual sequence starting at the first trial, with a factor
of ten per update. After the first secant opportunity, keep the proposal
only if the measured residual decreases and is within that cumulative
budget. Otherwise return to the configured host mixer. The host checks
the real input and output densities against its original SCF threshold
before selecting any next trial. This rule changes the iteration path.

### Position integral angular work

`ABACUS_RT_DIPOLE=angular` reuses the real solid harmonics of the two
most recent displacements per degree, per thread and per recurrence in
the two-center position integral. All three Cartesian coordinates must
match byte for byte. The value and gradient entries are independent.
The radial integral, electric field and charge contraction are recomputed.
For the dipole gradient, omit only terms whose field component or
overlap multiplier is exactly zero. The full three-axis position matrix
for the current is still produced. No tolerance or field cutoff applies.

## Scalar trial density on the real-space grid

The optional CPU MPI route ABACUS_RT_GRID_D=direct is for a single scalar
full-zone feedback channel. During weight_dm_rho the solver keeps a scoped
view of the reduced trial D(R). The native import still populates the host
DMR before dm2rho, including the data used by force and restart consumers.
The grid matches global orbital starts, signed images and full tile dimensions
against the actual target. Each rank must cover every element before any
direct copy. A mismatch falls back to the original collective on all ranks.
One view can supply one gather. No grid addresses or trial values survive
the conversion. The spinor transfer and two-channel path remain separate.

ABACUS_RT_GRID_D=check leaves the original gather in place and reports
the largest absolute difference across all local grid elements and ranks.
Only check=1 carries a measured error. With the option unset the native
scalar gather remains in use. This optimization changes neither SCF acceptance
nor the number of real-space quadratures.

## Spatial lanes for mixed scalar panels

With ABACUS_RT_GRID=scalar_mixed, ABACUS_RT_PANEL=points selects a
mesh-contiguous orbital table for uniform 64- and 125-point tiles. Each
13- or 27-orbital block of D is packed in column-major form once per image.
The same GEMM shapes then act on each pair's original contiguous mesh range.
The scalar density retains the lower self triangle and doubles cross terms.
The local potential keeps the original padded output and uses a transposed
view of the mesh panel. The window force builds fresh orbitals and derivatives
with its own interpolation and uses both directed, unscaled D blocks.
The alternative cluster and VL batch layouts require the original storage
and are bypassed with spatial lanes. The option is off by default.

On the Cu06 engineering samples the 64-point MoS2 panels improved density
time. The 125-point BaTiO3 timing did not justify a switch. These comparisons
include actual density, force and current outputs, including every k point.

## Nonlocal projectors on real-space scalar banks

ABACUS_RT_PROJECTORS=batch opts in when the native bank is real, has one
polarization and is not gamma-only. For each projector center form the
right image table W(p,j) = sum_q D(p,q) P(q,j) using the existing sparse
couplings. Local row and column AO indices are independent. Each center
evaluates the union of its local orbitals once, preserving native image
selection and cutoffs. Atom-row writers then scatter W^T P into H in center
order. Storage consists of these tables plus per-worker row panels, all
discarded before the next geometry.

Force-only calls use freshly evaluated gradients and their actual filtered
neighbors. For each left image, gather the directed density blocks for
R_right minus R_left. Contract W with these blocks before the three
derivatives, then add equal and opposite atom and center forces. For an
image of the center itself the two updates cancel. The existing reduction
and factor two still apply. Stress requests follow the original force and
stress implementation. Spinor matrices and gamma-only storage are unchanged.
The three moving-ion 32-core trials exercise periodic images, local matrix
shapes, force, density, band and k-resolved current comparisons.

## Within-step screened predictors

ABACUS_RT_RESPONSE=pair uses the full first and third trial as references
for a predicted second and fourth trial, respectively. The optional wide
variant also refreshes after each prediction. Only the scalar
mixed panels in a mobile PBE step can supply both references. The same
subset of orbital products acts on changes in D and changes in the local
potential. References are differences of output arrays before and after
the quadrature, so nonzero caller buffers remain additive. The mask uses
the ratio of the product of the two orbital panel norms to the squared
largest panel norm on the tile, with no change to the support of a full
trial. Ratios are 0.001 for pair and 0.02 for wide.

A proposal forces rejection by the charge mixer even if its raw residual
passes the physical threshold. The next complete trial sees all orbitals
and the original threshold. There are no proposals on the final allowed
iteration or after fallback. Force and current consumers have no access to
the trial scope. The approximations can change the SCF trajectory, so
compare every accepted output to a full-grid control. Default is off.
PanelResponseTest covers lifetime, nonzero caller buffers, mask symmetry
and non-acceptance.

## Exact angular support and blocked inverse-response fits

ABACUS_RT_2C=sparse includes the harmonic reuse of ylm and uses an ordered
list of nonzero real Gaunt terms for s through f pairs. The list holds
only angular indices and signed coefficients and is rebuilt on a change
of the table extent. Radial values and derivatives always use the actual
geometry. Higher shells and Hessians keep the original loop. The mixed
S and T test uses every magnetic pair through f against the full Hessian
path at a non-axial displacement, in addition to repeated-position tests.

For the mobile channels and cumulative density updates,
ABACUS_RT_FIT=blocks applies the same two-pass orthogonalization in
2048-point blocks. Each normalized direction keeps its local moments
for each charge range. The solver sums partial results in block order.
Only the next trial needs a new response direction. At convergence no
new column is assembled. The reciprocal option also applies the term
V (W - D V)^T u to the unmeasured residual u, where V and W are the
orthonormal residual differences and corresponding output changes,
and D is the diagonal response fitted by charge range. This is a model
for the next trial only. It imposes no physical symmetry. Every iteration
still uses the original grid and stopping criterion unless a separate
panel predictor is explicitly requested.

DensitySecantsTest compares the blocked and serial updates across history
eviction and a partial last block. It also checks measured directions and
the lifetime of the reciprocal correction.

## Paired PBE transforms

ABACUS_RT_XC=grid and ABACUS_RT_FFT=pair allow the CPU scalar PBE
path to carry independent real fields in a complex FFT. At each grid
initialization, reduce the endpoints and sizes of the distributed z
sticks. Require the inversion partner of every occupied interval, with
no holes and no Nyquist plane. The original common path remains available
without this option and on grids failing these conditions.

Pack the x and y gradients as (-Gy + i Gx) rho(G). Once the core has
been transformed in the current geometry, combine the inverse of VH
with the z derivative by passing VH(G) - Gz rho(G). Only the real part
of that inverse is used for the Hartree potential. Its imaginary part
is consumed by the gradient of the same effective-potential evaluation.
The scale 2 pi / a is applied when the gradients are unpacked.
For divergence, transform hx + i hy and hz separately, then invert
(Gy + i Gx) FFT(hx + i hy) + i Gz FFT(hz) and keep the scaled real part.
The curl contribution remains imaginary for inversion-closed support.

ABACUS_RT_FFT=check retains the original fields and compares every local
Hartree, gradient and divergence value. Only records with check=1
represent measured differences. PairedFieldsTest covers missing partners,
holes and Nyquist planes. The engineering trials include a full-grid
field comparison on Si and end-to-end force and current comparisons.

## Declining-residual proposal policy and small traces

For supported mobile scalar steps ABACUS_RT_SCF=contracting continues
the measured inverse update while it supplies a usable correction and
the unmodified charge residual decreases. The first step still supplies
the raw iterate. A stalled or invalid update retires to the existing
mixer for that step. This changes the iteration path, never the physical
stopping test. ContractingInverseUsesRawDecreaseAndRetiresOnStall checks
the original saved charge and the one-way fallback.

ABACUS_RT_FIT_SAMPLE=mesh is an optional diagnostic for the full blocked
path only. It samples the raw input and output of every electronic
iteration into fit_STEP_RANK.bin in the output directory. Each file
contains six native ints (nx, ny, nz, first z, local z extent, stride)
then interleaved double pairs at the sampled global mesh indices in xyz
order, z varying fastest. Decimation is diagnostic only. Timings of a run
using this option include its extra I/O.

## Spatial model of the unresolved residual

ABACUS_RT_FIT=spatial extends the mobile scalar blocked update with
a short filter on the density grid. The matrix V contains orthonormal
residual differences, and W the corresponding output changes. The solver
preserves W times the projection coefficients. It fits the response to
the remaining component in each density band using I, A and A squared,
where A averages the six periodic neighbors at a three-point offset.
Only observations within the current step enter the normal equations.
A singular band keeps its diagonal coefficient. The original raw
residual, charge normalization and convergence threshold remain in force.

The grid must have rank-ordered z slabs wide enough for the offset.
Otherwise the existing blocked response is used. Each stencil pass
exchanges only the two boundary bands of each rank using the pool
communicator. ResponseStencilTest covers wraparound, inconsistent extent
and singular normal equations. The option changes the SCF path and
is off by default. A smaller offline error for an individual proposal
does not guarantee fewer complete electronic iterations.

### Scalar quadrature boxes on four ranks

The optional `ABACUS_RT_SLAB=boxes` shares the eligibility of the paired scalar CPU layout. All ranks agree on one mode before planning. The Fourier layout stays unchanged. Each geometry first measures orbital width on the original big grids, including periodic images. A summed volume table of squared widths scores axis-aligned cuts. For each first cut, bisect both children to minimize the larger load, then choose a permutation maximizing retained FFT volume among equally good candidates. Drop only empty exterior z layers. Keep the original layout without an improvement. This is a work estimate, with no guarantee for elapsed time or matrix locality.

Rebuild the existing local geometry and matrix ownership using the accepted boxes. Check support against the original width map before publishing. Every intersection is packed in global xyz order with z fastest. Three matching rounds pair ranks by XOR mask, with independent counts in each direction. Potential imports overwrite the compact field and density exports add increments to original storage. Vacuum points outside the active bounds keep their prior values. The original FFT, orbitals, gradient interpolation, SCF stopping rule and observables are unchanged. The order of floating-point additions may differ.

For boxes, `RT_SLAB` prints x/y offsets and lengths in big grids and z bounds in mesh points. Peer -1 indicates multiple possible peers. The legacy moved-plane counter is zero. `RT_SLAB_TIME bytes_each` is the number of bytes this FFT owner sends during one potential import or receives per density export. Message times include waiting. The layout has no persistent restart state. The existing pair mode and the default remain available.

### Periodic mesh increments in scalar trial iterations

`ABACUS_RT_RESPONSE=mesh` is an opt-in experiment under the existing scalar trial and redistributed-grid conditions. It uses even in-plane mesh dimensions and samples even x and even y in **global** coordinates. The integration boxes change only the representation. FFT slabs still provide entire x,y planes. The first and third evaluations store complete results in the current geometry. The second and fourth may only propose a new input. A trial cannot accept convergence, extend past the iteration budget, or provide a force or output snapshot.

Let S select sampled rows, P interpolate them by periodic real cardinal functions, and B map the spatial density matrix to the fine grid. For changes since the most recent full evaluation, use P S B on the density side and B^T S^T P^T on the potential side. The transpose reverses the two axis passes and retains the original fine-grid volume factor. Only the increments use the reduced set. This approximation may alter convergence, particularly for aliased high-frequency density changes. No screening threshold is combined with it. No restart state is added.

The compact quadrature plan keeps the original pair orientation, remaps each active interval to selected rows and packs both input layouts into atom-major panels. The test exercises additive density increments, mode interpolation, the transpose identity and both source memory orders. Full-grid residuals and end-to-end time determine usefulness. A local operation count alone cannot qualify this mode.

### Sharing atomic phases across reciprocal force terms

On the scalar CPU RT route, `ABACUS_RT_CC=phases` asks the LCAO force driver to borrow the three current structure-factor tables. Each contains exp(-2 pi i h u), where u is one component of the reciprocal matrix times the Cartesian atomic position. Use signed Miller indices shifted by the respective FFT lengths, multiply the three entries, and negate the imaginary component to recover the positive sine. The local, Ewald, core correction and self-consistency correction sums retain their individual signs, radial tables, zero-vector rules and reductions. The core correction keeps the atom split.

Check row dimensions, current unit harmonics and the Miller-to-Cartesian mapping before using the view. On a mismatch use direct trigonometry. No field or per-atom phase matrix is saved across calls. This uses three integers per local G vector plus views into existing storage. The original entry points still call the direct implementation. The GPU path and checkpoint format stay unchanged.

`RT_PW_PHASE` records local wall times including the reductions. With force tracing on, `RT_FVL_SPLIT` separately records setup before the worker loop and mean worker seconds spent preparing weighted orbitals and derivatives or contracting directed density blocks and accumulating forces. The means exclude waiting between tiles. Do not add them to the enclosing force timer.

### Density-weighted spatial response for scalar RT proposals

`ABACUS_RT_FIT=weighted` keeps the current-step secant subspace intact. For a measured orthonormal residual-change column v and the associated output change w, fit w to three fields: A v, s A v, and s A² v. Here s is the square root of the nonnegative part of this step's first output density. A is a normalized, separable, periodic tent of radius four mesh intervals. Transverse passes run locally before the z face exchange. The two scales include every intervening point, unlike fixed-offset neighbors.

Accumulate the three-by-three moments over all retained columns and ranks. Use a diagonal shift of 1e-8 times their trace to regularize the small fit. Apply the learned map only to the unmeasured residual component and keep the established charge correction, size check, direct-update fallback and true residual stopping rule. Unsuitable slab shapes use the block fit. No training file is read at runtime and no coefficients cross an ionic step. The optional trial mesh approximation is independent.

Tests compare a periodic impulse to the analytic tensor-product response across unequal rank slabs, check constant preservation and exercise the correction and acceptance branches.

### Scalar 2 by 2 k planes

For a locally complete, x-fast scalar plane with two points on each side, replace the generic batched Fourier call with a pair of length-two sum/difference passes. The same real signs apply in either transform direction. The transform is unnormalized. Only the in-plane residual Fourier factors are signs. Individual images still carry their own full phase, including the plane origin, out-of-plane component and the appropriate time-dependent field. Images that collide modulo two must be weighted separately before summation.

The eligibility test first uses the existing rectangular-plane check. Other plane sizes and spinors retain the prior implementation. Direct folding is still available through the series interval mode. The scalar zone log separates gathering H, local propagation and density formation (including validity synchronization), and the reduction and extraction of real density blocks. These timers include waiting. The unit test compares two shifted planes and two successive trials against direct summation, including opposite image pairs and distinct midpoint and endpoint phases.

### Assign mixed-gauge position integrals by ordered pair

With shared position output on the single-polarization CPU path, `ABACUS_RT_POS_PAIRS=dynamic` groups the existing filtered neighbors by ordered bra and ket atom indices. One job owns every periodic image of one directed pair in the original order. It owns the corresponding Hamiltonian and all three position blocks. The reverse pair has separate storage. Rank-local row and column sizes times the number of images provide a work estimate. Schedule the largest jobs first, with dynamic assignment to threads. No geometry, phase or matrix is borrowed across steps. The original atom loop remains the default.

`RT_POS_PAIRS` reports rank-local setup and integration wall time, with the latter including the end-of-loop wait. The scalar zone startup log reports history copies, gathering the previous orbitals, H and density layouts, overlap layouts and history gathers, and the dense workspace setup. All timings are nested in existing stages. The grouping test covers interleaved neighbors, ordered reverse pairs, stable ties, relative cost, and an empty second extraction.

### Successive mesh proposals and return to full feedback

With the scalar mobile contracting policy and the existing mesh eligibility checks, `ABACUS_RT_RESPONSE=sequence` allows trial 2 through 4 to use the compact periodic increment. Each increment is measured from the same first full evaluation at the current geometry. Keep this reference unchanged and do not sum successive proposed outputs. Ordinary `mesh` still refreshes its reference on trial 3.

Only complete feedback permits convergence. The last allowed iteration is always a full evaluation, even with a short iteration budget. The sequence ends on a missing projection, a residual at or below the requested threshold or fallback to the host mixer. When returning to the full map, assess contraction relative to the last full residual for next-input selection. An approximate residual cannot certify the accepted state. The normal residual threshold and all physical outputs stay unchanged.

The solver may need extra full iterations if the interpolation error of the first increment exceeds the target residual. Compare cost through the accepted full iteration including any such extra work. No increment survives the current geometry or enters the checkpoint.

Do not fit a secant from the last approximate result to the first full result. The difference contains the change of integration rule and can pollute the inferred Jacobian. Record the current full pair without expanding the basis at that transition, then resume normal updates. The optional sequence is experimental. Alternating mesh updates retain their prior behavior.

### Vary the number of integration boxes independently of the FFT slabs

ABACUS_RT_SLAB=split enables two, four or eight MPI ranks on the scalar ordinary CPU path. Retain the FFT partition. For two and eight ranks, remove empty outer z planes and try root cuts along all axes. Within each half, bisect on the axis and plane minimizing the larger child cost, using the sum of squared orbital widths. Skip roots whose average already exceeds the current peak. Keep the original partition unless the estimated peak drops. The four-rank planner and tie order are unchanged.

For equal peak cost prefer the assignment retaining more FFT points on their origin rank. A subset table solves this assignment with at most 256 states for eight ranks. The transfer uses one intersection at a time, visiting peers in XOR order, with the same wire ordering for potential import and density return. The plan verifies support before publication. The pair-only option stays restricted to four ranks. No change to field sampling, convergence, forces or restart format.

### Keep trial interpolation on an unchanged slab

With split enabled, a full x and y slab can use the periodic mesh predictor even when a repartition would not improve the peak. In the absence of a remap, accumulate into the predictor's zeroed FFT increment and add its reconstructed density once. Do not move the existing density or send an identity transfer. Redistributed layouts retain their field import and density export. Force and convergence checks still use the full grid.

### Isolate accepted-iteration storage and write native density slices

With ABACUS_RT_FINAL_TRACE=1, each rank reports the duration before KS finalization, the section up to and including mixing, potential update, energy evaluation and final FP output. The latter includes the density FFT and restart write. RT_RHOG splits the synchronized header open and the remaining data path. RT_PUBLISH is outside the printed SCF timer. It measures accepted columns, refresh, wavefunction storage and state capture up to the explicit endpoint-output branch. These intervals are nested and local to each participant.

ABACUS_RT_RHOG=refresh uses the native single-writer format. If the previous file has the expected length, open it without truncation, write the current global header and verify both markers and every Miller index in rank order before skipping the index record. Otherwise rewrite the record. Always serialize every current spin component, including both markers. The check uses the file itself, so replacing a file or changing a layout requires no cached invalidation state. The original in-place overwrite semantics remain. Read only after the writer closes successfully.

### Share local and gradient work on the scalar PBE grid

ABACUS_RT_PBE=fused selects the regular built-in unpolarized PBE exchange and correlation pair inside the active RT grid scope. Retain the existing gradient preparation and divergence stages. Evaluate local terms and gradient corrections in a single pass, sharing the density cube root, PW correlation and gradient norm. Preserve the two density cutoffs, the squared-gradient cutoff, signs, valence and core factors, and energy units. The original exchange and correlation entry points call the same factored arithmetic. Stress, other functionals and spin-dependent evaluation retain their existing pipelines.

The calling thread retains the working vectors. Every entry read by the scalar path is filled on the current call, including zeroing all h vectors before masking. No field values are carried between geometries. On first use, compare the active point values and derivatives to the separate xc and gcxc evaluations. The verify setting repeats this check. RT_PBE reports local active counts, discrepancy and elapsed time by stage. The first comparison is outside the steady propagation window on a cold initialization.

### Construct the mixed scalar panels in their destination layout

ABACUS_RT_SUPPORT=direct avoids the intermediate mesh by total-orbitals
array on scalar_mixed grids. Evaluate each atom with the unmodified
set_phi interpolation and the same relative coordinates. For the
points layout transpose only that atom. Represent the support of
one image by two 64-bit words. For each pair, intersect the words
and use the first and last set bits, including interior holes in the
product as before. Diagonal density blocks still cover the whole
tile. Force reuses geometry and pair ranges and retains its independent
radial interpolation and both directions of the density matrix.
No support mask or orbital survives a geometry update.

### Electric field feature for the mobile scalar SCF predictor

ABACUS_RT_FIT=field starts with the three features of weighted.
For each normalized residual difference v, add rho A v and the
directional response d and A d. Here A is the existing tent and
rho is the nonnegative part of this step's first output.
d contracts a periodic centered derivative of rho with the gradient
of the inverse negative Laplacian applied to A v. In fractional
coordinates the multiplier is i GGT h / (h^T GGT h), up to one
common scale absorbed by the fit. Suppress the mean and Nyquist
planes and apply a Gaussian of width 0.8 bohr. Use the same
linear operator on the unmeasured part of the current residual.

The small FFT uses every fourth point along divisible axes or every
fifth where possible. Each rank contributes its own z planes and
interpolates only its local slab. If unavailable use weighted.
The auxiliary field only proposes an SCF input. It does not replace
the Hartree or external field. Propagation, force, current, checkpoint
and the complete-mesh acceptance condition are unchanged.

### Reuse the field prediction within one geometry

ABACUS_RT_FIT=field_reuse retains the previous four linear transforms
of the unexplained residual u. With a growing orthonormal basis,
u_old - u_new = (norm(Q_old (r_old-r_new)) + v^T r_new) v,
where v is the new unit direction and Q_old the old residual projector.
Recover the transforms of v by differencing only if this coefficient
is well resolved. Compute the current residual transforms directly,
so the differences are never chained. Recompute after basis eviction.
The reference density and its gradients stay fixed within the step.

ABACUS_RT_RESPONSE=interlaced selects the all-even and all-odd triples
on iterations two and four, refreshing the full reference on three.
Take the nearest image in normalized grid frequency, dividing among
ties. The real even Fourier multiplier includes the factor of four
for the sampling fraction. Apply it before sampling for potentials
and after zero insertion for charge. Preserve complete-grid acceptance.

### Overlap the interior scalar charge backup with observables and force

ABACUS_RT_RHOG=overlap retains the refresh format, including Miller
verification. Enable overlap only inside a backing-cell force call,
on a contracting mobile scalar step with a complete converging trial,
no intermediate SCF writes and no native TD endpoint at this step.
The root gathers the original integer and complex slices before
returning to the solver. The worker takes ownership of both streams
and both buffers, checks the previous index record and writes the
new density. It never uses MPI or reads the solver's storage.

The main thread joins after cal_force and broadcasts completion
before the ionic update. A deferred write failure is reported to all
participants. Destruction of the outstanding future also waits during
unwinding, with no collective in a destructor. Without an eligible
scope or on checkpoint steps, use synchronous refresh. Trace records
for writer 4 report gather time, root I/O and the join separately.

### Parallel line batches for CPU FFTs

ABACUS_RT_FFT_BATCH=lines divides in-place double complex x and z
line transforms among the existing OpenMP workers. Only the complex
x-first CPU layout opts in. Keep normal FFTW plans for other layouts,
external buffers, small batches, and unavailable plans. The y stage
and plane/stick redistribution are unchanged. Build plans before
entering parallel regions and destroy them with the other CPU plans.

For x, each independent transform starts one element later and has
stride ny times local planes. Use 256 transforms per batch when at
least 4096 lines are present and 64 otherwise. For z, the sticks
are contiguous and the batch size is 64. Both start offsets preserve
base alignment. Plan nonempty tails separately. Use one MKL thread
per transform team member and no nested OpenMP.

### Share the z-stick workspace on a single host

ABACUS_RT_FFT_EXCHANGE=shared is an opt-in for scalar CPU TD MD
with a single k pool and band group. On Linux, create a private
temporary file in /dev/shm and unlink after every participant has
mapped it. If reservation or mapping fails, keep the regular MPI
transpose. Every FFT reconstructs the rank offsets and preserves the
original z buffer alignment. Each rank writes disjoint z sections of
the distributed sticks. After a barrier each owner applies the z FFT
in place and extracts its own coefficients. In reverse, complete
all z transforms before reading the sections. The next collective
precedes any reuse of this scratch buffer. No contents are cached.

On the first use in each direction compare every transferred value
with the regular exchange. Revert to reference data and disable the
path if they disagree. The scope ends with the MD loop. No changes
to floating-point precision, frequency support or MPI ownership.

### Place the shared FFT storage by owner

ABACUS_RT_FFT_EXCHANGE=local reserves two page-rounded segments per
rank. Each rank backs its own part of the shared file before mapping.
Iterate owners in cyclic order starting at the current rank. A buffer
cannot be used again until the intervening transfer's barrier, which
all ranks enter after consuming the older buffer. Gather alignment
offsets at allocation only. If another basis needs different alignment,
stage that rank's contiguous sticks in its original FFT array.
Keep the first direct/reference comparison for both directions.
RT_STICK_PAGES shows the mapping resident on rank zero, when provided
by Linux. It does not count physical pages absent from that mapping.

### Dipole gradients by directed atom pair

For scalar orbitals, `ABACUS_RT_DIPOLE_PAIRS=1` divides the hybrid
force by directed atom pair and orders the jobs by local orbital count
times image count. Both endpoint gradients are evaluated at the original
origins, using the original translations. Thread-local force sums are
combined before the ordinary process reduction. With the angular cache,
the same displacement also supplies powers used by the normalized solid
harmonics. Moving an atom replaces those values on a cache miss. Radial
table values remain specific to each orbital pair. RT_FORCE_DIPOLE is
inside RT_FORCE_WINDOW and must not be added to it.

### Trial-only residual products

The scalar CPU option `ABACUS_RT_RESPONSE=residual` forms density
matrix and potential differences in double precision on one geometry.
Only unaccepted grid products use float. Iterations 2 and 4 use the
interlaced mesh. Iteration 3 uses every mesh point and refreshes the
temporary references with its correction. In particular it still
cannot accept convergence. Both the first and the accepting evaluations
use the ordinary full double precision map. Forces and outputs retain
their existing paths. The method can change the SCF trajectory.

### One adjacency pass per geometry

For a non-Gamma scalar orbital layout, `ABACUS_RT_ADJ=once` computes
the local row and column counts separately. Each thread scans the list
of one atom in native order and tests indirect connections only against
projector centers already reached by that atom. The two cutoff tests
keep strict inequalities. After concatenation the per-atom dimensions,
offsets and periodic records are checked against the old implementation
on first use. The old result is used on that call. Every call rebuilds
adjacency at the current geometry. No old neighbor graph is assumed.

### Reuse of the accepted scalar operators

With `ABACUS_RT_ENDPOINT_BANKS=exact`, one CPU hybrid-gauge MD
driver with one scalar spin, pool and band group may keep the latest
accepted H and S in the k owners' order. Positions, gradients, phases
and occupations are independent of this storage. Before lending either
matrix, each consumer compares its local AO indices, images, dimensions
and values exactly, including the imaginary part for complex current
operators. A miss on any rank takes the original gather. The current
and force return the borrowed buffers. Only the previous side of the
next interval can consume them. Native history and restart storage
remain authoritative. The driver releases both on exit.

### Align scalar panel products

For 13/27 orbital columns, keep the original 16/32 padded pitches and align
the start of every packed AO image to 16 elements. A tile of native length n
uses a multiple of 16 no greater than 5n/4. Flooring the expanded prefix to a
multiple of 16 is therefore safe for both the start and the end of each tile.
Select a 64-byte aligned base inside each owned allocation. Keep the unpadded
input orbital tables, image order, quadrature, and direct and reverse force
blocks. The mapping applies to the scalar potential reductions and to density
and local force products, including float trial increments. Test the full
offset period and all four shapes before measuring the complete RT steps.
### Share radial spline evaluations across magnetic channels

ABACUS_RT_2C=shells extends the sparse Gaunt path. For a fixed integrator
table, species pair, bra shell, and exact radius, the same radial sample
appears for multiple magnetic quantum numbers. Cache up to four ket zetas
for s through f and coupling degrees 0 through 6 in each thread. A new
tabulation invalidates the runs even at a reused address. Derivative and
value-only requests have distinct keys. Keep directional harmonics, gradients
and the summation order. Higher ket zetas use direct splines. Higher angular
momenta and Hessians retain their original path. Test S and kinetic integrals
against the Hessian path, including same-address retabulation and a change of
direction at fixed length.
### Optional scalar eigenvalue output stream

With `ABACUS_RT_EIG=stream`, CPU full-grid scalar hybrid-gauge LCAO TD-MD with one pool and band group can keep eig_occ.txt open between steps. This uses the scalar MD checkpoint path and excludes symmetry and fixed sewing. Only the original writer holds the file buffer. The first fresh step truncates, restarts append, and each step flushes after all k points. The output file must stay in place during the invocation. No asynchronous worker, change to record order or change to the numerical format. Unset the variable to restore per-call opens.

### Timing the first full check on the residual path

For scalar mobile TD with `ABACUS_RT_SCF=contracting` and `ABACUS_RT_RESPONSE=residual`, `ABACUS_RT_CHECK` may stop the increment sequence early. The controls 2, 3 and 4 select the first mandatory full evaluation after iteration one. The adaptive option `auto` uses contraction for the same iteration of the immediately preceding accepted step, falling back to within-step contraction. The experimental `cost` option increases willingness to check early when the corresponding trial was expensive relative to the full map. Timings can change the trajectory in this option. No past density or solver state is restored by this mechanism. It starts cold on restart.

All ranks must agree. An earlier full check permanently ends sampled and mixed-precision trials in that step. Existing convergence and fallback rules, including the full-map rebase, still apply. A prediction never passes the acceptance test. Unset the option for the original schedule. RT_CHECK reports the requested cutoff, not a guarantee of reaching it; an earlier fallback or convergence takes precedence.

### Moving spatial basis on electronic substeps (engineering mode)

For CPU full-k sHG CN NVE, ABACUS_RT_MOVING_GAUGE_PROBE=1 uses the existing physical endpoint force with a moving-basis term in the propagator. The 0 control traverses the same geometries with zero connection. Unset keeps the previous fixed-geometry-per-block behavior. For M > 1 the runner resolves the Verlet drift into M arrivals, transports a periodic image change only on the substep crossing it and rebuilds the geometry-dependent operators there. The midpoint overlap derivatives see one substep of displacement, and the endpoint uses MD's exact coordinates. Only the ionic boundary is a valid mobile restart. A zero connection is valid for stationary atoms.

The k owners gather the velocity-contracted imaginary part of P(R) on the current overlap layout. They fold at the common stage phase and add twice P to the private left slot before CN averaging. Physical energy, endpoint H and S, and field history do not contain P. No density predictor or fast handoff assuming constant substep geometry is carried across a moving interval. The existing force approximation is unchanged; no extra velocity-dependent force has been introduced. This is an opt-in engineering comparison, not a new default or a general variational force claim.

### Mixed scalar orbital blocks

The opt-in scalar_mixed CPU grid accepts complete spatial AO blocks of widths 7 through 40 and tiles with up to 125 points. It preserves the previous 13/27 map and uses a separate aligned map for other mixtures. Charge, potential, narrow residuals and force windows use the same pitch. Point-transposed, clustered density and batched potential kernels with a two-width dispatch table remain specific to 13/27. Other widths use row panels, generated GEMMs for common small blocks or BLAS with the actual dimensions. Unsupported grids retain the previous fallback. This does not enable scalar density prediction on spin matrices.

### Moving-basis SCF response

With the moving-gauge probe active, ABACUS_RT_PREDICT=motion requests a response within each electronic step. The existing 8 x 8 x 12 ordered k mesh, paired four-component grid and CPU full-zone sHG +U requirements apply. The full initial trial includes the moving connection and supplies the anchor on the current geometry. Trial updates sample 96 k points and a mixture of full and compact spatial blocks. Only the ordinary full-mesh SCF can accept a step. No D(R) polynomial or interval operator is passed across geometry changes.

TD_HANDOFF=fast is optional. It reuses accepted k columns for endpoint observables within this step. Geometry-indexed buffers, Hubbard projectors and grid maps are reset when the atoms move. The full density matrix remains available to the next geometry and to force and checkpoint clients. ABACUS_RT_PREDICT=motion_exact enables this readout without response trials. The moving prediction and readout are opt-in. No INPUT defaults change.

For an unconverged second full moving trial, one additional sampled response can prepare the third full iteration. There is no acceptance on the sampled mesh and no iteration cap added by this option. On the paired moving spinor path, ABACUS_RT_DMK=zone additionally builds the complete k-space density at acceptance from the k owners' physical spinor columns and their original occupations. It retains the global AO row and column mapping for both spin components. ABACUS_RT_DMK=check also evaluates the distributed reference and reports the maximum entrywise difference. Neither option defers the density across an ionic move.
