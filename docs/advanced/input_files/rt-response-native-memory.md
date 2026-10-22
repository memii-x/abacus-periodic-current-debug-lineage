# Native t=0 response worker interface

For `allocation_scope=single-node`, server memory capacity is managed by the
scheduler and operating system. The controller adds no memory cgroup, admission
check, watchdog, or per-rank snapshot size limit. The worker protocol value
`max_snapshot_bytes=0` means no application-level capacity limit; serialization
integer bounds and identity checks still apply. Local runs retain their
configured memory controls.

This is an engineering adapter, not a new propagation algorithm or a scientific
validation result. It depends on `response_memory_image` and the separate local
memory transport implementation. The external controller owns worker launch,
resource binding, shared-memory lifecycle, tensor inference and reporting.

## Explicit lifecycle

Each worker has one solver and its own process-global ABACUS context. Do not run
these solvers concurrently in threads or fork a running MPI process.

```cpp
// Normal ABACUS before_all_runners has initialized this worker once.
solver.prepare_response_memory_worker(cell); // static owners/integrals; no SCF
auto actual = solver.response_memory_identity(cell, supplied_identity);

// Producer only: step 0 is the ordinary converged initial SCF.
solver.advance_response_memory(cell, 1);
auto mother = solver.capture_response_ground_state(cell, actual);

// A different, prepared worker: no eigensolve, file restart or SCF on import.
branch.import_response_ground_state(cell, mother, branch_actual_identity);
branch.advance_response_memory(cell, 1); // the existing step-1 propagation
branch.response_cal_force(cell, raw_force, native_corrected_force);
branch.finish_response_memory_worker();
```

Preparation and stepping reuse the same preparation and electronic-step bodies
as ordinary `runner()`. The worker is prepared once; later steps do not recreate
the Hamiltonian or repeat the base initializer. Import reconstructs owning
accepted-state views, real-space H/S history, fixed occupied sets and native
field mirrors. It emits the initial RT current/Berry sample once without
repeating base SCF finalization. Every subsequent step uses its own continuous
field manager and timestep.

`ResponseWorkerPhase` is an explicit lifecycle state used only by the public
response methods. It cannot alter ordinary `runner()`. Preparation, import,
advance and force exceptions mark the private worker failed; discard that
worker rather than retrying partially modified owners. A transport validation
failure never changes the mother image. This interface does not promise
rollback after a failed electronic SCF.

## Numerical closure and identity

The image owns named numerical fields: current/previous psi, occupations and
eigenvalues, DMK, DMR and saved DMR, rho/rhog and saved/core buffers, effective,
smooth and fixed potential, the naturally generated SCC `vnew`, energy/Fermi
scalars, previous k-space H/S and independent accepted real-space H/S values.
It carries the accepted source version, SCF iteration and coefficient cursors.
No solver, charge, potential, communicator, BLACS handle, file stream or owner
pointer is copied across workers.

The actual identity includes geometry/types, selected Hamiltonian controls,
functional, nelec/bands/SCF threshold, AO index distribution, actual FFT and
G-vector distribution, ordered k points/weights, and H/S/DMR sparse topology.
Capture and import recalculate this identity internally. The identity observer
is idempotent and may be used before shared-memory reads. Cross-worker file
content identity for pseudopotentials and orbitals remains the controller's
`material_fingerprint` responsibility; the solver also records actual PP
metadata, but does not independently hash those files.

Import requires exact E(0)/A(0) equality. Different directions and timesteps can
share a mother only when this initial boundary agrees. Do not erase a finite
field tail to satisfy the check. `td_tstart=1` can provide a field-free step 0
when it is part of the explicitly chosen field protocol.

The first SCF iteration resets the existing LCAO mixer through `mix_reset()`;
the transfer therefore copies numerical saved density, not a Pulay owner's
history. Charge extrapolation supports `none` and `first-order`. After restoring
rho on every rank, import performs the same t=0 `CE.update_delta_rho` as normal
SCF finalization, with a fresh predictor clock still at zero. The first RT step
therefore starts from the converged density; subsequent fixed-ion steps use the
existing first-order predictor. No predictor history from an evolved trajectory
is transferred, and second-order/atomic modes remain unsupported. The target must have the
same layout; no redistribution, reduced-k reconstruction or new SCF is used as
a fallback.

The worker capability `snapshot_detach=true` permits producer request field
`detach_snapshot=1`. After successful collective publication and readiness,
the producer exits without unlinking rank segments. The controller retains
their memory budget and unlinks them only after all consumer sessions exit.
Missing detach controls retain the resident release protocol for old clients.
`charge_extrapolation_modes=["none","first-order"]` explicitly advertises the
native prediction/import contract; absence does not imply first-order support.

The first-order import extension keeps the existing warning logger at the
solver boundary. Normal propagation reuses one local logger reference instead
of two global lookups; import uses that same logger for its t=0 atomic-density
configuration. This change adds two and removes two global references (net
zero). Electron count and charge controls are passed from the solver's bound
input; magnetization flags are false under the existing nonmagnetic nspin=1
support gate. No new global configuration switch is introduced.

## Forces and observation

`response_cal_force(cell, raw)` returns the assembled total force from the
existing observer before crystal symmetrization, net-force removal and test
clipping. It includes the existing RT ionic electric-field term. The three
argument overload also returns the existing native corrected force. Both are
in Ry/bohr; apply a unit conversion once in the caller. The ordinary
`cal_force()` override retains its original corrected-force behavior.

The response force wrapper restores the fixed-ion adjacency record before and
after force evaluation, because the existing force implementation releases it.
The field and accepted-source observers expose the real native endpoint; they
do not synthesize samples. Polarization continues through the existing Berry
path and retains its native units and branch conventions.

## First implementation support gate

CPU/double Gint, fixed ions, nspin=1, full-BZ fixed sewing, sHG, propagator 3,
occupied orthonormalization every step, KPAR=BNDPAR=1, norm-conserving PP and
LDA/PZ/PW/PBE/PBEsol only. Initial CPU eigensolvers are genelpa, elpa,
scalapack_gvx or lapack subject to their existing process restrictions.
The mother uses the same occupation classification as the Berry consumer:
an integer leading occupied manifold is required, while finite nonnegative
density weights may retain smearing tails. The snapshot preserves those weights
unchanged rather than normalizing them.

EXX, meta-GGA, SOC, noncollinearity, DFT+U, DeePKS SCF, solvation, vdW, static
electric/dipole/gate fields, isolated-cell corrections, manual occupations,
moving ions, restart and vector-potential sample files are rejected. These
gates close known additional owner/global-state dependencies; they are not a
claim that arbitrary unsupported combinations are physically invalid.

## Engineering verification

The native-owner synthetic test exercises value roundtrip, mother immutability,
two independent branches, same-size different-k/geometry rejection, incomplete
closure and E(0) rejection, unsupported occupations/physics, and raw-force
observation. No SCF, eigensolve or RT propagation is performed by that test.
The CTest target is `MODULE_LCAO_response_solver_state_test`; it links the
production native object closure, without the executable's main function.

Before claiming real memory-state reuse, compare the same-layout direct
step0-to-step1 path with an imported branch: psi/weights, DMK/DMR/rho, V/vnew,
H/S/time layers and initial/first-step raw F/P/J. Then test branch execution
order and independent processes. A passing synthetic test does not establish
that numerical equivalence or material accuracy.

No INPUT keys are added by this adapter. Standard INPUT documentation is
unchanged; the controller must supply a valid existing INPUT per worker.

## Executable controller

The executable supports `--rt-response-capabilities` before MPI initialization.
It prints a single JSON object containing the worker protocol, complete source
commit, backend ABI, supported memory transport and layout. A Linux LCAO build
advertises native memory support; the numerical support gate is checked again
against the actual initialized solver. This capability query runs no SCF.

`--rt-response-worker /absolute/request` selects a versioned worker lifecycle
using the ordinary INPUT in that worker's private working directory. The
request schema is `abacus.rt-response.worker.v2`; its roles are `producer`,
`branch`, and idempotent `cleanup`. The strict parser rejects missing,
duplicate, unknown or malformed fields. The external client writes requests;
the native driver receives them explicitly rather than changing global INPUT
or ordinary MD control flow.

The producer freezes the accepted step-zero state and publishes one immutable
POSIX shared-memory object per rank. Every rank must finish capture and
publication before rank zero atomically announces readiness. A failed
publication cleans up only objects successfully created by that producer.
The producer remains alive until an explicit release message or timeout.
Branches read the same-rank image under a per-rank wire-byte budget and import
it before advancing the existing electronic-step implementation. A local
import failure is collectively checked before accepted-state observation.
Failures inside an already-entered native collective still rely on external
process-group timeout and cleanup; this interface does not promise recovery of
a partially failed MPI group.

The raw endpoint TSV records the native electronic step, physical time in fs,
E in V/Angstrom, A in native Hartree units, energy in Ry, accepted source
version and the original atom-ordered raw total force in eV/Angstrom. A second
`observations.tsv.native_corrected.tsv` retains the ordinary corrected force
with the same header and clocks. Native Cartesian polarization remains in the
existing Berry log, including its time and branch information. The external
parser handles unit closure and continuous branch reconstruction explicitly.

### Explicit force sample steps

A Linux LCAO build with this extension advertises
`"observation_sampling":"explicit_force_steps_v1"` in its capability object.
The optional `force_sample_steps` worker.v2 field is accepted only for a branch.
For example, `force_sample_steps=0,1,9,10,11,19,20` selects seven accepted force
observations in a branch with `propagation_steps=20`. Values are comma-separated
canonical nonnegative decimal integers, strictly increasing, with no spaces,
duplicates or empty tokens. The list must start at zero and end at
`propagation_steps`; it must contain between 3 and 4096 entries. The complete control
record retains its 65536-byte bound. Omitting the field preserves the original
every-endpoint force calculation and exact TSV v1 header.

With an explicit selection, the endpoint TSV v2 retains the ten v1 columns
through `accepted_source_version`, then adds `force_sampled`, followed by the
existing original-atom-ordered `Fx_0_eV_A`, `Fy_0_eV_A`, `Fz_0_eV_A`, etc.
Every accepted electronic endpoint still produces one row. The flag is exactly
`1` for a selected endpoint and `0` otherwise; every force cell on an unselected
row is empty, including trailing cells. Missing observations are never zero
filled. The native-corrected sidecar has the same header, flags and missing
cells. Time, E, A, energy and accepted source version remain dense.

All MPI ranks verify a common selection before propagation and verify the
actual accepted electronic step before entering selected force collectives.
Only selected endpoints call `response_cal_force`. Propagation, accepted-state
current consumers and dense native Berry output remain unchanged; the Berry
sequence is retained for polarization branch reconstruction. No INPUT key is
added. This extension has source review and authored parser tests only at this
checkpoint; it has not been compiled or executed.
The request header includes `<vector>` because it owns the integer selection
by value and exposes a const view; the complete standard-library type is required.

The worker controller is not a scientific-run authorization mechanism. The
external client prepares reviewable inputs and starts workers only through its
explicit `execute` command. No fallback SCF, disk checkpoint reload, reduced-k
redistribution, scheduler submission or remote mutation is hidden in this
entry point.

Before this optional sampling extension, the controller's four production
translation units passed explicit GNU C++11 syntax checks and the complete
MPI/ELPA CPU executable linked in the integration build. That evidence does not
verify the new sampling code. Request parsing, numerical-image/transport tests and native-owner import
tests cover the individual contracts; no real SCF/RT result follows from these
checks. Driver changes reuse its existing global configuration boundary and
remove four net global references. The controller header needs only string
and ostream declarations; heavy solver ownership stays in its implementation.

The solver refactor moves the existing electronic-step body without adding
global configuration dependencies: the staged governance count is 20 added,
20 removed (`net_delta=0`). The low-level state module receives its owners and
configuration explicitly. Its header includes only standard types needed by
the declarations; heavy native owners are forward declared.
Local import validation and numerical restoration complete on every rank
before a reduction gate permits accepted-cache and observation collectives.
The rank-asymmetric gate test rejects a failure on rank 0 or rank 1 on all
workers; deeper existing propagation/observation failures still require the
controller timeout and process cleanup, rather than a rollback guarantee.
C++11 syntax/compilation and seven native-owner synthetic tests passed
in an independent temporary build. CMake configuration of the registered native
test also completed. Those checks do not constitute a real SCF/RT experiment.
