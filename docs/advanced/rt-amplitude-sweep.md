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
Only every-step observation sampling is supported for these single-clock plans.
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
bitwise trajectory equivalence is not claimed. Automatic crash recovery of an
unfinished sweep is not implemented by the existing completed-parent
continuation CLI. Preserve checkpoint directories and original input/layout
identity for explicit recovery; never label a partial parent completed.

Tests: six-field synthetic-worker lifecycle, exact signed amplitudes and one
clock, ordinary BEC lifecycle regression, periodic checkpoint path/cadence,
binary64 vector round-trip and text WFC coefficient round-trip. Process mocks
are engineering tests, not material convergence or restart-seam acceptance.
