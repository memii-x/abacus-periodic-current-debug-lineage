# Native t=0 response worker interface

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
history. Charge extrapolation is restricted to `none`. The target must have the
same layout; no redistribution, reduced-k reconstruction or new SCF is used as
a fallback.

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
The mother must have exact insulating occupations under the existing 1e-12
occupation check; approximate leading-band acceptance is insufficient.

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
