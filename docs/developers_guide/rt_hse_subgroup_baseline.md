# HSE subgroup prerequisite repairs

Base: private main `a40863a18748c7839926da826c8c574e5ffcb10b`.
Development: `codex/rt-hse-subgroup-20261105`.

This first slice ports the functional RI input/image corrections from upstream
PR #8170 (inspected head `502ff1ed94a96cc1a82d71a1d34a8541cab79648`),
including direct HSE/PBE0/HF kernel selection and two-spin HR growth handling.
It does not merge upstream's unrelated Parallel_Orbitals composition refactor.
Tests are registered under this lineage's `module_ri/test/` directory.
The existing source-tagged `ExxDensityFrame` and accepted-density owner remain
the source of the input phase; no field-manager lookup is added in RI.

Two additional prerequisite defects are addressed independently of k reduction:

- #8280: a fresh hybrid-gauge restart builds DMK/DMR/rho from saved WFC_q,
  updates the semilocal potential, and seeds the accepted EXX density with the
  saved endpoint q and A_q before the first EXX iteration. The joining solve
  remains a fixed-wavefunction replay, not a new ground-state eigensolve.
  A legacy nonhybrid history pointer is initialized and checked before use.
- #8285: ordinary commutator-current output passes all Hamiltonian spin blocks
  to the existing spin-aware contraction, choosing each k point's operator by
  its spin label. Fixed-sewing consumers retain their accepted history path.

Verification must include the existing RI phase/image and HContainer tests,
the upstream two-spin HR-growth fixture, the matched +/- spin-label current
control, and continuous versus fresh-process HSE and PBE0 restart seams at
nonzero A. Printed current, energy, field and endpoint times are compared;
successful process exit alone is insufficient.

The two imported RT integration fixtures need lineage-native golden files.
The inspected upstream field manager activates A integration using the left
endpoint of an interval; this main's ordinary RT path uses its arrival endpoint.
For td_tstart=1, identical text inputs therefore do not give identical A(t).
The original PR references fail the unchanged 1e-10 absolute current check on
both main and this repaired branch. The archived cross-clock failure is retained
in the R03 report. Native references are adapted without changing tolerances;
their agreement is not counted as independent acceptance. Independent Si
spin-exchange, image/phase unit tests and fresh-process restart seams provide
the correctness evidence. No field-clock or propagation formula is modified.

EXX can reset the inner SCF counter to zero when entering its next outer loop.
The restricted driver validates that transition collectively and continues the
existing EXX loop without accepting a physical endpoint or storing PBE-only
history. Ordinary nonconvergence still goes through the unchanged strict SCF
acceptance gate. No functional, mixing or propagation equation is changed.

HSE/EXX fixed-sewing and subgroup guards remain enabled in this slice.
RT hybrid forces still lack their EXX contribution, as in PR #8170; their
warning must remain visible. No supported physical-force claim follows from
these prerequisite repairs. No INPUT syntax or default changes are intended.

After this baseline passes, first connect restored full-order density to the
existing complex RI builder and establish fixed-full versus reduced H/S,
propagation and J/P equivalence. Then adapt RI's existing real-space symmetry
sector to the same field-preserving subgroup, checking actual images, auxiliary
basis rotations, thresholds and source-bound cache reuse. EXX contraction
savings are a separate measured objective from reducing propagated k points.

## Full-density reference adapter (development)

The next slice connects scalar complex HSE with fixed-sewing propagation.
`make_rt_unitary_density_restorer` restores weighted DMK on the original full
k order with the input density's own endpoint A and step. The existing RI
input phase, actual-image expansion, mixing and exchange contraction remain
unchanged. Accepted EXX snapshots still own representative DMK and their source
frame; restoration occurs when that snapshot is consumed, not at the currently
requested Hamiltonian frame. Identity maps retain the existing full weights.

The RI interface receives one immutable full-grid/restorer binding at setup.
Whole-crystal static IBZ/real-space symmetry is disabled for fixed-frame RT;
using it on a field-driven density would restore operations the RT planner did
not permit. This reference slice still contracts all real-space exchange
objects. It is not an EXX contraction speedup claim.

Initial support is CPU, fixed ions, scalar HSE, complex RI and kpar=1 under the
existing fixed-frame requirements. EXX forces, SOC, two-spin reduction, PBE0/HF
reduction remain rejected. Standard fixed-frame HSE disk checkpoint IO is described below. Native legacy
HSE restart support is unchanged. The source-frame, full/reduced observables
and exchange-Hamiltonian inclusion require fresh engineering validation.

The fixed-ion HSE adapter requires both cal_force=0 and dump_force=0. The MD
driver still asks the solver for a force buffer; only in that frozen-ion,
no-force-output case it receives a zero buffer and an explicit unavailable-force
message. That buffer is not a physical force result. A force request or an ion
with a mobility flag remains rejected.

The MD INPUT reset also preserves this explicitly disabled HSE force request.
All ordinary MD modes retain automatic force activation, as does a requested
force output. The runtime crystal check remains authoritative for frozen ions.

## Second-order charge extrapolation and native checkpoints

The shared fixed-frame native IO and response-input gates admit
chg_extrap=second-order alongside none/first-order. This reuses Charge_Extra's
existing safe startup: the available history determines the active order,
with its three density/displacement buffers initialized before use. In a fresh
process, pre-checkpoint predictor buffers are not present in the binary-WFC
checkpoint; they warm up again, as they already do for first-order. A restored
accepted wavefunction or H/S endpoint is never extrapolated or replaced by this
SCF guess. For fixed ions, the mature zero-displacement fit gives alpha=beta=0.

Acceptance therefore compares the fixed saved endpoint and subsequent converged
J/P/density against continuous trajectories, allowing SCF-roundoff differences;
it does not promise identical predictor guesses or SCF iteration counts. Test
both full/reduced maps, checkpoint after at least three MD histories, and carry
the restarted tail past its own three-step warmup. Mobile-ion/native HSE IO
restrictions are separate from charge-predictor order; mobile-ion IO remains unsupported.

The optional sewing snapshot audit does not request natural SCC increments
when cal_force=0. Such runs still export accepted WFC/DMK/H/S snapshots; no
missing force buffer is fabricated and the propagation is unchanged. Runtime
regression compares diagnostics on/off with the same HSE physical inputs.

## Field-preserving RI contraction sector

With the fixed-ion RT density binding, exx_symmetry_realspace=true now selects
only the planner's immutable unitary operation IDs. Identity bindings bypass
this reduction. False retains the full RI contraction reference. The finite
real-image domain uses hybrid_images_period (from retained C/V integrals), not
the smaller physical k mesh. Its sector is cached by that period within the
fixed-geometry binding; original symmetry indices and return lattices are kept.
The RI input remains a full density in its common ordinary-NAO frame. Existing
LibRI sector filtering and real-space H restoration are reused; the propagator
and exchange formula are unchanged. No antiunitary or field-changing operation
is admitted. This branch requires runtime full/reduced and sector-on/off matrix,
J/P, energy and timing tests before claiming an exchange speedup.

## Native fixed-frame HSE disk restart

The standard binary-WFC + Restart_td path admits fixed-ion scalar complex HSE
with cal_force=dump_force=0. It uses the same CPU/double, NC, field, geometry,
k mapping and solver restrictions as the semilocal path; none, first-order and
second-order charge prediction are accepted. A native restart does not import
an EXX owner from a ResponseMemoryImage. The in-memory response-image API and
its native-worker entry remain semilocal until their EXX state is serialized.

At the joining electronic endpoint q, Restart_td restores the integrated field
and binary WFC restores the saved representative/full coefficients and weights.
The solver reconstructs DMK/rho at fixed saved C, tags the EXX density with q
and accepted A(q), and rebuilds RI exchange before the first resumed iteration.
No initial eigensolve or propagation to q+1 is allowed during this reconstruction.
The existing source-tagged full-density RI binding and permitted real-space
sector are reused. This deliberately cold-starts mixing/predictor histories;
acceptance compares q and the subsequent native endpoints with a continuous
trajectory and records finite SCF differences instead of promising identical
iteration counts. Finite-field checkpoints must include A_left != A_right.
