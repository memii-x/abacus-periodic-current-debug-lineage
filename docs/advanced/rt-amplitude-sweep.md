# Native-memory signed-field sweeps

`rt_response_solver.sweep.plan_sweep` and `prepare_sweep` prepare explicit
nonzero Cartesian field vectors at one real timestep. They reuse the native
producer/branch lifecycle and its resource admission, input identities and
native k-map validation. These trajectories are not a BEC extrapolation: the
completion index is `sweep-analysis.json`, with no fine/coarse pairs.

The mother snapshot is POSIX shared memory, local to one node. Each independent
node runs its own SCF; all branches on that node import its immutable mother.
`max_concurrent` bounds simultaneous branches and remaining cases refill slots.
For `allocation_scope=single-node`, server memory is managed by the scheduler
and operating system. The controller adds no memory cgroup, memory admission,
memory watchdog, or per-rank snapshot size limit. Worker protocol value
`max_snapshot_bytes=0` means unlimited application capacity; serialization
integer bounds and input/layout identity checks still apply. Local runs retain
their configured memory controls. Thus process teardown cannot be hidden by a
server-side process-memory sampling error.
Preparation defaults to every-step observations. Continuation/recovery also
preserves the explicit force-only cadence metadata used by existing sparse-force
sweeps, while current and Berry output stay on the native electronic clock.
Mother capture accepts the same leading occupied Berry manifold as the RT
polarization consumer. Small smearing tails in the native density occupations
are transported without rounding or reweighting. Invalid weights and a
noninteger occupied band count still fail before branch propagation; successful
transport does not establish material response convergence.

With `checkpoint_final=True` and positive `out_freq_td`, the response worker
also saves accepted interval checkpoints in `native-restart-step<N>/`, distinct
from the final `native-restart/`. Each directory is new, and the completion
marker is published last. Binary complex-NAO WFC retains float64 values; field
state uses `max_digits10`, and text WFC now also uses that precision. No new
INPUT parameter or default changes: this cadence is specific to the response
worker control protocol. Ordinary MD behavior is unchanged.

Checkpoints do not include propagator/mixer histories. Native continuation
rebuilds endpoint state at fixed psi and does not repeat a ground-state SCF;
bitwise trajectory equivalence is not claimed. `prepare-continuation` accepts
both completed single-clock sweeps and completed two-clock extrapolation runs.
Explicit `prepare-recovery` selects one original sweep branch and a complete
native checkpoint without marking its interrupted parent completed:

```sh
python -m rt_response_solver.cli prepare-recovery /runs/parent \
  --branch d00_field_subgroup_h00 \
  --checkpoint-dir /runs/parent/branches/d00_field_subgroup_h00/native-restart-step500 \
  --output-dir /runs/recovered --parent-stopped
python -m rt_response_solver.cli execute /runs/recovered
```

`--parent-stopped` is an operator attestation: this command never signals parent
workers, and a new scheduler host cannot interpret old-host PIDs reliably.
The saved step, original field/dt, MPI ranks, basis/PP/input hashes and actual
representative k map remain bound to the native checkpoint. The output directory
must be new. A frozen observation prefix is joined with the resumed segment;
the source run, incomplete tails and checkpoints are not overwritten. The default
end is the original absolute end; `--duration-fs` can explicitly extend it.
No new ground-state SCF or shared-memory mother is created for recovery.

Current, Berry and atom-force seam differences remain explicit diagnostics.
There is no automatic retry/submission, or promise of bitwise endpoint rebuilding.
This entry currently handles an original single-clock sweep; recovery of an
already interrupted continuation requires its merged parent prefix and is rejected
rather than discarding that earlier history. INPUT parameters/defaults are unchanged.

Tests: six-field synthetic-worker lifecycle, exact signed amplitudes and one
clock, ordinary BEC lifecycle regression, periodic checkpoint path/cadence,
binary64 vector round-trip and text WFC coefficient round-trip. Process mocks
are engineering tests, not material convergence or restart-seam acceptance.
