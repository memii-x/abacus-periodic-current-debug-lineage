# External RT response solver

Development worktree for an external material/field planner, native-memory
ABACUS backend adapter, and response estimator. This package is not dependent
on Codex or RT Studio at runtime.

The offline `inspect` and `plan` commands read the original cell without
replacing it, build nonmagnetic response symmetry, check BEC and symmetric
dielectric identifiability, and count unitary k orbits. `explain` reviews a plan
or prepared run. `prepare` creates isolated, reviewable inputs. Only `execute`
starts an electronic calculation. `analyze` reads explicit observation bundles.

```text
python -m pip install -e .
rt-response inspect /absolute/path/STRU
rt-response plan /absolute/path/STRU --kpt /absolute/path/KPT --output plan.json
```

Selection first enforces requested-target rank and a configurable conditioning
limit, then minimizes trajectory count, then compares an explicit cost seed.
The default seed is the user's observation that halving representative k points
gave a speedup near 1.5. It is not a universal material timing model.

The primitive cell is diagnosed; no input cell is modified. Time reversal is
not included in field-preserving k orbits. A geometry prediction is not a
backend-confirmed mapping or scientific accuracy/speed acceptance.

No command falls back to a new SCF per direction, wavefunction readback, or a
mock backend when native-memory support is absent. Successful worker exits
leave scientific acceptance `unassessed`.

## Native-memory execution

The v2 adapter supports one node, semilocal nonmagnetic CPU calculations,
fixed ions, `td_stype=2` and fixed-sewing propagation. One producer performs a
full-BZ SCF; independent branches import that exact mother state using either
the full mesh or the field-preserving unitary subgroup. MPI/AO/FFT/band layout
must remain identical. Native code derives representative k storage from the
full state and checks density, weights, overlap and generator consistency. There is no
time-reversal reduction or extra SCF. An explicit native binary-WFC restart can
extend a completed trajectory after rebuilding its fixed-wavefunction endpoint. The native periodic LCAO
convention permits a target representative coordinate to differ from its
source full-k coordinate by an integer reciprocal vector. Native code retains
that mapping evidence and verifies the numerical import in its existing
periodic convention. A geometric prediction alone does not establish reduction.

Prepare a compatible existing INPUT template and review the generated files:

```text
rt-response prepare /absolute/path/plan.json --template-dir /absolute/path/template --output-dir /absolute/path/new-run --kpoint-mode field_subgroup --mpi-ranks 1 --omp-threads 1 --cpu-budget 12 --max-concurrent 2 --memory-budget-mib 18432
rt-response explain /absolute/path/new-run
```

The default `allocation_scope=local` refuses a budget above 12 logical CPUs.
For one verified Slurm node with 64 CPUs, pass `--allocation-scope single-node`
and make the layout explicit. With two concurrent branches, for example,
`--mpi-ranks 4 --omp-threads 8 --cpu-budget 64 --max-concurrent 2` gives each
branch 4 MPI ranks × 8 OpenMP threads; a detached producer may use the same
4 MPI ranks × 16 OpenMP threads transiently. The producer and branches must
retain the same MPI rank count because the native snapshot distribution is not
redistributed. The client still checks the controller's actual Linux/Slurm
affinity before launch; the scope flag does not create or enlarge an allocation.

When `kspacing>0` is present in the RT template, the planner validates the ABACUS-generated mesh from the selected `STRU` and does not require a KPT file. The material archive INPUT is only a source of material-side reference values such as `kspacing`; RT thresholds, `td_*`, charge extrapolation, sampling and field settings come from the RT template. Relaxation settings in an archive INPUT are never silently copied into propagation.

CLI preparation defaults to `--sampling segmented`: three initial common
samples, five common samples nearest the field center `td_erf_t0` (the nearest
sample and two neighbours on each side), and three late common samples.
Use `--middle-points 3` for the center and one neighbour on each side. These
are actual endpoints shared by both time steps within the declared clock
tolerance, never interpolated force samples or integer-index mirroring.
An off-grid center records its nearest actual sample and offset. A center
outside the trajectory is rejected; stages near a boundary are clipped with
their actual counts recorded, and overlapping stage points are deduplicated.
Both the initial and final propagation endpoints are always retained.

The `0.5.0.dev0` extension adds transient producers and the first-order charge
predictor. Frozen earlier binaries/installations retain their recorded behavior;
new defaults apply to newly prepared runs. Engineering checks do not establish
material accuracy or a measured speedup.

Optional `--quarter-points 1` or `--quarter-points 2` adds the nearest one or two
common native endpoints to `t0/2`, one quarter of the nominal complete path
`0..2*t0`. This location also applies to runs stopping near `t0`; shortening
the run does not move the probes. Both force and window Berry evaluate at these
additional points. Their times and purpose are recorded as the `quarter` stage;
overlaps with other stages are evaluated once. The default is zero, preserving
existing schedules. These sparse probes help branch diagnostics but do not
prove that an unsampled interval contains no polarization winding.

`--initial-points`, `--middle-points` (odd and at least three) and
`--plateau-points` select the counts. Optional `--plateau-window-fs START END`
spreads the late samples across that explicit physical-time window by common
sample rank; the window must contain enough common endpoints. The trajectory
end remains an additional sample if outside that window. The manifest calls
this stage `late` and records `plateau_certified=false`: selecting late points
does not establish a physical plateau. The middle stage supplies observations
for validating temporal reflection and early plateau prediction; the reflection
estimator and automatic early stopping are not implemented by this schedule.

Schedules are stored in every branch's `sampling` contract, covered by
`prepared_id`, and exposed by `explain` with exact native steps, times and stage
membership. At most 4096 explicit force endpoints are allowed; modular prefix
counts and binary rank selection keep planning independent of trajectory
array size. Propagation still covers every requested native endpoint. Force and (when requested by the epsilon target) Berry evaluations occur only
at the selected endpoints. The explicit `berry_evaluation=explicit_berry_steps_v1`
contract enables native computation gating, including the initial endpoint.
Old prepared manifests without that marker retain dense Berry tracking before
selection; they are not reinterpreted as sparse runs. Native endpoint telemetry remains
complete so postprocessing cannot disguise an incomplete propagation as a
successful sparse run.

Use `--sampling every_step` for dense force and Berry output. Python API callers retain
this legacy behavior with `prepare(..., sampling=None)`; pass
`sampling='segmented'` or an options object such as
`{'mode': 'segmented', 'middle_points': 3}` to opt in. Segmented execution
requires the explicit backend capability
`observation_sampling=explicit_force_steps_v1`; window Berry also requires
`berry_sampling=explicit_berry_steps_v1`. Preparation with a bound old
backend fails before staging, and execution without that capability fails
before SCF. Dense every-step callers remain compatible with the earlier v2
backend and its original request keys.

Preparation does not start SCF or RT. The template must explicitly use LCAO,
`symmetry=1`, `td_fixed_sewing_frame=1`, explicit `td_kpoint_symmetry=0` or `1`,
`td_propagator=3`, `td_orthonormalize=1`, `td_orthonormalize_every=1`, `nspin=1`,
`scf_thr=1e-10`, an allowed semilocal functional and canonical erf parameters.
Preparation writes `chg_extrap=first-order` by default to producer and branches,
including when the original template used `none`. Use `--chg-extrap none` or
`prepare(..., chg_extrap='none')` for an explicit comparison. The source template
is unchanged; the executed choice is part of the recorded physical identity.
First-order execution requires explicit backend capability
`charge_extrapolation_modes` containing `first-order`; old binaries are refused
before SCF for this choice. Import seeds the t=0 charge predictor history once
from the accepted density. With fixed ions, the first advance retains rho0 and
later steps use the existing first-order predictor, without changing thresholds.
CPU `ks_solver` is explicit (`genelpa`, `elpa`, `scalapack_gvx` or single-rank
`lapack`), with `kpar=bndpar=1`, no dispersion/isolation correction or stress,
and explicit `0 0 0` atom mobility flags. File wavefunction/charge initialization, restarts and unsupported
magnetic/hybrid/U/solvent/DeepKS/static-field/dipole/gate settings are rejected. The original template,
structure, mesh and PP/orbital bytes are hashed. PP/orbitals stay at their
canonical paths; preparation does not duplicate them. Those paths must be
compatible with ABACUS's INPUT path parser and contain no whitespace.

Each branch receives its own INPUT, STRU, KPT, output suffix and working
directory. The producer explicitly derives `td_kpoint_symmetry=0`; each branch
derives `0` for `full_bz` or `1` for `field_subgroup`, the default. `both` creates
full/reduced branches at both time steps from the same mother snapshot. These
two mode families receive separate analysis manifests; their extrapolated
tensors are never averaged together. Only these declared layout controls,
direction, timestep, counts, charge-predictor choice, frozen-ion controls, output controls and
resource-path references change. The field rate and center
remain fixed in physical fs. Every branch uses `td_tstart=1` and the same
`td_tend` equal to the fine-grid step count, so the coarse grid never reaches a
timestep-dependent off boundary. The normalized shifted-erf field is exactly
zero at physical time zero; the native hybrid endpoint path integrates the
first interval from zero to the first endpoint.

`max_concurrent` is one global trajectory limit across every direction,
timestep and k-point mode. The default is 2; use 1 to run trajectories serially.
Newly prepared runs place similar estimated durations next to one another,
longest first, so two slots normally start fine-step branches of different
directions together. The estimate is propagation steps times the planner's
common-plus-k-fraction cost seed, not calibrated wall-clock seconds. The full
queue, estimates and policy are recorded in `prepared.json` and `explain`.
Ties preserve preparation order. A free slot is refilled after its worker
session exits; there is no round/batch barrier. Frozen older packages without
this policy retain FIFO. Running workers keep fixed MPI/OMP layouts and cannot
absorb idle cores from another branch. This ordering changes no scientific INPUT.
With `snapshot_detach=true`, the producer publishes immutable POSIX shared
memory and exits before any branch starts. Its CPU allocation is then replaced
by the concurrent branch CPU sets; there is no third resident solver group.
The same memory reservation and optional cgroup persist through both phases
and snapshot cleanup, so the shared snapshot never loses its budget.
CPU use is the maximum of the producer and concurrent-branch phases, bounded
by 12 logical CPUs and the controller's actual affinity. For example, with
`--mpi-ranks 2 --omp-threads 3 --producer-omp-threads 6 --max-concurrent 2`,
SCF uses 2 MPI x 6 OMP, then two branches each use 2 MPI x 3 OMP (12 CPUs in
either phase). The producer thread default 0 inherits the branch thread count.
Producer and branches must keep the same MPI rank count; redistributing the
native snapshot is unsupported. Old backends without detach keep their
resident producer and must pass the old, larger CPU/memory checks before SCF.
Linux/WSL controllers reserve disjoint CPU sets through a shared local registry.
Before the native executable starts, a small wrapper applies each rank's exact
CPU subset, including when an MPI launcher defaults to a narrower binding.
Per-rank affinity receipts are checked and retained. OpenMP uses passive waiting;
BLAS libraries use one thread per rank. Unrelated applications/build jobs remain
the responsibility of the external node allocation and project resource lease.
Let W be ranks times the per-rank wire cap and M the private solver estimate
per group. Transient execution budgets max(4W+M, W+c(4W+M)), with concurrency c:
one persistent snapshot plus each branch's import scratch and private arrays.
M must cover the larger private footprint of the producer and a branch,
including any extra per-thread workspaces when their thread counts differ.
Old resident execution retains the envelope (c+1)(4W+M).
Encoded images, native arrays and shared pages may coexist; a wire
cap does not bound total memory. Defaults are an 18 GiB configured total budget,
512 MiB wire cap per rank and 4 GiB estimated private solver storage per worker
group. For two one-rank branches the conservative estimate is 12.5 GiB with
detach, versus 18 GiB with a resident producer; both fit the default budget.
The 18 GiB value is a configured envelope, not an allocation request or a claim
that this much RAM is free. A smaller calibrated case may supply its own wire,
private-memory and total budgets. Increasing MPI ranks or concurrency requires
a compatible explicit budget; reducing an estimate does not reduce native RAM.
Before producer launch, at snapshot readiness and before every branch, runtime
checks inspect free RAM and `/dev/shm`. Linux admission retains 2 GiB guest RAM
and 64 MiB shared-memory headroom; finite cgroup v2 limits also apply with
256 MiB headroom. WSL additionally queries Windows host physical and commit
headroom and keeps 4 GiB free in each. An unavailable WSL host probe is an
explicit refusal, not permission to trust the VM's larger memory count.
New workers wait when additional memory is temporarily unavailable; existing
healthy branches keep running. Consuming the reserved system headroom is a
separate emergency failure that stops owned workers.
Snapshot size and producer full-mesh counts are checked again at readiness.
Worker-session PSS (or conservative RSS fallback) plus the unmapped source
segment is sampled during SCF and propagation. Budget excess stops owned
workers; the latest samples and sampled peak are retained. Controllers also
coordinate their configured memory envelopes before launching. Where the
parent allocation delegates cgroup v2, a child `memory.max` caps the entire
run; otherwise the manifest explicitly records `watchdog_only`. Sampling can
miss a short peak and is not an OS hard limit. These checks do not change WSL
configuration. Reduced-K branches retain full-grid arrays and import/state
transition scratch, so their private RAM cannot be scaled by Nrep/Nfull.
An MPI launch is an explicit argument list, for example repeated
`--launcher-arg=mpiexec --launcher-arg=-n --launcher-arg={ranks}`. No shell string,
running-MPI fork, server submission, or remote operation is involved.
Native execution now requires Linux/WSL session, affinity and `/proc` support;
planning and analysis remain independent of this execution requirement.
`timeout_seconds` covers the initial SCF, resource waits and all queued
directions/timesteps together. It is not a fresh timeout for each trajectory.

Planning and preparation share the estimator's two-step stability gate and
require at least three common native physical-time samples before any SCF.
Analysis additionally checks actual observable clocks and the chosen window.
Full-BZ and subgroup families must be analyzed separately, including in a
hand-written analysis manifest. A BEC-only request retains additional raw
polarization observations without requiring a polarization fit.

For an authorized calculation in an existing node allocation:

```text
rt-response execute /absolute/path/new-run --backend /absolute/path/abacus
rt-response analyze /absolute/path/new-run/analysis.json --output /absolute/path/new-run/report.json
```

`execute` first requires `abacus --rt-response-capabilities` to advertise the
exact native-memory worker protocol, backend ID and explicit source commit.
It requires capability schema `abacus.rt-response.capabilities.v2`, worker
protocol `abacus.rt-response.worker.v2`, full-BZ snapshots and explicit
`full_to_representatives_same_mpi_ao_fft_bands` support, together with
`kpoint_equivalence=modulo_integer_reciprocal`. Package version 0.5.0.dev0 keeps
the v2 native image contract and adds optional branch request
`force_sample_steps` for segmented observations. Earlier development binaries,
including the unpublished 0.2 slice without this explicit equivalence
capability, are refused before producer launch. Existing v1 observation bundles
remain readable; analysis now checks explicit mode consistency before tensor fitting.
The input-chain hash is recorded separately from the reported source commit.
It rejects unsupported or changed
capabilities and modified staged inputs/assets before starting a producer.
ABACUS performs one SCF and publishes its native payload to read-only POSIX
shared memory. Independent process/MPI groups import that mother snapshot and
hold private mutable propagation state. Python handles only small requests,
identities and observations, never ground-state matrices.

Native execution requires Linux/WSL with inspectable `/proc` sessions; planning
and analysis remain available on Windows. Each launcher creates a new session.
All MPI subgroups within that session belong to the same lifecycle boundary,
even when individual ranks create their own process groups. A successful
launcher exit alone does not certify that its workers have stopped.

An explicit plan field `scheduling_policy: "coarse_first_v1"` starts larger
time steps first, retaining similar-duration ordering within each time step.
It changes the reviewed launch order only; propagation and sampling are
unchanged. The default remains `similar_duration_longest_first_v1`. Changing
this plan field requires recomputing its plan identity before preparation.

The controller collects exited branches before memory monitoring, resource
admission or deadline checks. It marks a branch `completed` only after its
affinity, native observations/layout, endpoint/sampling inventory and any
required final checkpoint have all passed validation. Each branch result is
atomically saved in `control/branch-results/<branch-id>.json` before updating
the shared `control/execution.json`. Validated sibling results remain available
when another branch or the controller fails. `pending_branch_ids` and final
`not_started_branch_ids` account for prepared branches that never launched;
failed launch attempts retain `failed_to_start` and their error.

A nonzero worker exit or invalid branch output fails that independent branch
while other already-approved branches continue without retries. The whole
batch remains failed if any branch fails, and no complete two-step analysis
manifest is produced for it. Shared snapshot/resource failures, uncertain
session exit, signals, storage/permission failures and whole-batch deadlines
still stop the batch. Cleanup first attempts to collect already exited complete
workers; it never infers completion from partial files or a still-live launcher.
`collection_failed` distinguishes a zero-exit worker whose outputs could not
be read from a worker actually terminated during cleanup. Partial branch
receipts are evidence, not implicit authorization to restart or reuse a failed
parent batch through the continuation command.

Memory sampling checks process birth identity and allows three reads with at
most two 10 ms waits for an exit-teardown race. A persistently unmeasurable live
worker still fails the resource watchdog; it is not assigned zero or its last
known memory. Worker sessions retain birth identities across launcher exit and
resource leases to avoid treating a reused PID as an old owned session.
Linux cleanup checks current session membership before signaling subgroups;
older kernels still have the small syscall-to-syscall race inherent in `killpg`.
These checks cover engineering lifecycle behavior, not native physics validity.

Transient producers must exit successfully, with no live session members,
before branch CPUs can be reassigned. Old resident producers stay alive until
all branches exit. Failure, timeout, SIGTERM or Ctrl-C enters controlled cleanup;
termination requests during cleanup do not interrupt it. Graceful termination
escalates to SIGKILL for remaining session members. Only verified branch exit
permits producer release, and verified publisher exit precedes native idempotent
cleanup. If exit cannot be confirmed, the execution fails and defers snapshot
unlinking instead of reporting successful cleanup. Logs and an execution manifest are
retained under `control/` and each worker directory. A used execution directory
cannot be rerun; prepare a new isolated directory. Cleanup failure is reported
as a failed execution.

If a still-owned PID generation temporarily loses its RSS fields during exit,
the controller records an explicitly incomplete memory observation and pauses
new branch admission. Existing branches and their resource leases stay owned;
unknown RSS is never reported as a measured zero. The controller continues to
collect normally exited sessions and rechecks the metric across polling ticks.
An unresolved observation on the same generation is fatal after a five-second
lifecycle grace. Permission/I/O faults, observed budget violations and kernel
OOM events retain their immediate failure behavior. The execution record keeps
the pending PID generation, duration and bounded `stat`/`status`/`statm`
diagnostics. This handles missing metrics; it does not certify a normal worker
exit, waive complete output/checkpoint validation or provide a strict memory
peak bound. The same rule applies to ordinary and continuation execution.
Before acquiring resources or starting any producer/branch, execution runs a
tiny independent Python subprocess through NumPy's determinant, inverse,
SVD/rank, least-squares and norm/BLAS paths used by collection and analysis.
A loader abort, timeout, non-finite value or failed numerical check rejects the
run before SCF/RT. The subprocess inherits the case's library/threading-layer
selection; the probe does not repair or override that selection. Its successful
receipt is recorded as `python_math_runtime` in the execution manifest.
If a main thread calls `pthread_exit` while sibling threads remain alive, the
zombie group leader is still an owned live process. Its memory is sampled from
one live thread's shared address space and counted once per process. Missing or
inaccessible thread inventories cannot certify that a session has exited.

The native worker TSV, its `observations.tsv.layout.json` map report, optional
corrected-force audit stream and, for dielectric targets, the nonempty native
gdir=0 Berry log are retained with hashes. Scheduled TSVs retain a row at every
endpoint and add `force_sampled` after the existing first ten telemetry columns;
unsampled force cells are empty. Collection checks the exact native force-step
inventory against the prepared contract, together with the complete contiguous
endpoint trace. Each native layout report must
identify its source snapshot and branch, actual full/representative k counts,
representative and restoration mappings, star sizes and permitted operations.
The native map also declares
`reciprocal_shift_convention=target_k_equals_source_k_plus_G` and
`representative_reciprocal_shifts`, an Nrep by 3 array of signed int64 integer
vectors. Its sign means `target_k = source_full_k + G`. Missing, malformed,
noninteger, boolean or overflowing values fail the affected branch. Full-BZ and strict
identity maps must report only zero vectors. Subgroup imports may report
nonzero vectors while retaining the same native consistency checks; the
vectors themselves establish neither additional reduction nor physical
acceptance. Every native-map hash includes this evidence, and each same-mode
two-timestep pair must agree on the entire map, including its reciprocal shifts.
Counts must agree with the producer and the geometric plan; discrepancies fail
the affected branch. Reduced imports require all five native relative consistency errors
at most `1e-8`; full imports report `checked=false` without invented residuals.
An identity-only field subgroup retains that requested mode while recording
`reduction_active=false`. Observation identities use each actual branch layout,
separately from the mother snapshot identity. A version-specific adapter verifies clocks,
units, atom order, source/snapshot/layout/physics identities and field shape,
then writes observation bundles and a two-timestep analysis manifest. The
default analysis path is `analysis.json`; `both` also writes
`analysis-full_bz.json`, listed explicitly in `execution.json.analysis_manifests`.
Each time-step pair must share the same actual native branch layout. The
estimator preserves initial baselines, raw observations, extrapolated curves,
fits and residuals. It does not turn a successful process into a validated BEC
or dielectric result.

Each branch records elapsed wall time from process launch to observed exit,
including launcher and polling overhead. This is engineering cost evidence;
it is not a controlled speedup benchmark. Runtime admission snapshots,
including a rejected memory check, are retained in the execution manifest.

For `both`, compare full and subgroup observations at each identical timestep:

```text
rt-response compare /absolute/path/full-branch/observations.json /absolute/path/subgroup-branch/observations.json --output /absolute/path/comparison.json
```

This compares actual native sample inventories and Cartesian E without
interpolation. It retains raw, initial and initial-baseline F/P differences.
Polarization also requires native integer shifts and lattice quanta; its
explicit constant-quantum alignment preserves noninteger initial differences.
The comparison does not certify numerical or material accuracy.

`tests/test_execution.py` uses a deliberately fake executable to verify process
coordination, concurrency, fail-closed capability/input/map/resource gates,
cleanup, CLI routing and actual branch layout identity handoff. Most coordination tests mock the observation
writer; a separate integration test generates explicitly synthetic native TSV
and Berry records and passes them through the real parser and tensor analysis
CLI. These tests do not establish real ABACUS snapshot reuse, propagation
correctness or speed.


## Window Berry branch diagnostics and field defaults

New plans default to `5e-5 V/Angstrom` (`5e5 V/m`); explicit amplitude arguments
and existing plans retain their values. Preparation supplies `berry_link_order=2`
when the RT template omits it; an explicit template value is preserved. This does
not change the global ABACUS INPUT default or rewrite existing prepared runs.

At observation collection, `native_berry.branch_diagnostics` records each sampled
interval's native steps, duration, omitted-step count, raw lattice-quantum
increment, nearest integer jump candidate, and residual. The original Cartesian
polarization, lattice quantum vectors, and applied integer branch shifts remain
in the bundle. Comparison reports retain these diagnostics. This is collection-time
monitoring, not an online abort mechanism during propagation.

A residual at or above the configured guard (default 0.25 quantum per lattice
coordinate) or a candidate larger than one quantum rejects automatic unwrapping.
A tiny physical displacement near a principal-branch boundary can yield an integer
jump candidate even under a weak field; this alone is not an instability.
Successful unwrapping is conditional on small physical change between observed
points. Sparse data cannot exclude an unobserved integer-quantum transport, even
when the residual is tiny. No extra dense Berry evaluations or fabricated bridging
states are inserted. Field-shape corrections are not applied: they can be added as
an explicitly labeled estimator, but cannot certify a unique branch across a gap.

## Stop after a sampling window and continue later

Pass `--checkpoint-final` to the initial `prepare` command (Python:
`prepare(..., checkpoint_final=True)`). Every successful branch retains its
standard ABACUS binary NAO wavefunctions and `Restart_td.txt` at the absolute
final electronic step. The default remains false, preserving old prepared runs.
The backend must explicitly advertise `checkpoint=abacus_native_restart_v1`;
an unsupported backend is refused before SCF. This route reuses ABACUS native
WFC reading and field restart, then rebuilds density and H/S from the fixed
saved wavefunction. Predictor and propagator histories are warmed up again;
this is not an exact in-memory-state snapshot or a bitwise-restart claim.

After the first segment finishes, prepare a separate continuation directory:

```text
rt-response prepare-continuation /absolute/path/first-run --output-dir /absolute/path/continued-run --duration-fs 12.0 --plateau-points 6 --plateau-window-fs 11.5 12.0
rt-response explain /absolute/path/continued-run
rt-response execute /absolute/path/continued-run
```

`--duration-fs` is the new absolute endpoint measured from the original zero.
Preparation is offline. Execution launches resume branches, without a producer,
new ground-state SCF, or shared-memory mother snapshot. Each branch rebuilds
its saved endpoint through the native fixed-wavefunction restart path before
advancing. The field, timestep, source/branch identity, MPI rank count and other
physical INPUT values remain fixed. The child writes `init_wfc file binary`,
`md_restart true`, and `read_file_dir` pointing to its frozen native restart.
The worker explicitly retains the original fixed-ion STRU; this route does not
require moving-ion `Restart_md` or `STRU_MD` files. Ordinary MD restarts retain
their existing structure rules. Duration, suffix/output switches and sampling
may change; the executable bytes and capability/source identity remain fixed.
Prepare and execute on the host holding the original native restart files.

Every branch writes a fresh `native-restart/` directory containing only
`Restart_td.txt`, `WFC/`, and `response_restart.complete`. Current standard WFC
names are `WFC/wfk<K>g<q+1>_nao.dat`, where q is the absolute accepted step.
These `.dat` files contain binary complex NAO coefficients; text WFC is refused.
The completion marker has exactly seven `key=value` lines: `schema`,
`source_id`, `branch_id`, `mpi_ranks`, `electronic_step`, `backend_commit`, and
`storage`. Their fixed schema/storage values are
`abacus.rt-response.native-restart.v1` and `binary_wfc_and_Restart_td`.
The controller freezes the complete file inventory and SHA-256, checks native
binary header dimensions/k indices, and records actual k coordinates and the
parent branch map/layout. Missing/unknown files, symlinks, changed hashes or
incompatible physical identities fail before any worker starts. Existing
restart directories cannot be overwritten. Each continuation saves its own
final native restart, allowing several segments.

The complete absolute sampling schedule retains all parent observations and
the shared resume endpoint. New samples in elapsed intervals are refused
unless the parent observed them. Raw segment TSV/Berry files remain separate;
merged native files keep the parent boundary q as canonical. Its physical
clock, field and vector potential must agree with the rebuilt q. Force and
energy differences are recorded in full as diagnostics, with no uncalibrated
material tolerance used to certify accuracy. Berry diagnostics retain both raw
q samples, their Cartesian/quantum differences, integer candidate and residual;
a quantum residual at or above 0.25 or a candidate above one quantum fails
branch diagnostics. The existing full-clock sparse Berry parser then handles
the merged raw samples without fabricated bridging values or field corrections.

Accepted-source counters remain unchanged in native TSV files. They restart
with each native process; `native_counter_segments` identifies each raw source
and its absolute interval, allowing resets only at declared segment boundaries
while requiring strictly increasing native counters within each segment. No
logical counters are substituted. Resumed layout evidence explicitly declares
`origin=native_wfc_restart`, `common_layout_verified=false`, and unchecked
mother-state projection: it proves the saved branch map is retained, without
claiming a new full-mother projection check. All scientific acceptance stays
`unassessed`. This route chooses no center-reflection estimator and certifies
no plateau value. Continuous-versus-native-restart material comparisons remain
necessary to assess restart transients and useful numerical tolerances.

## Explicit branch subset execution

`execute PREPARED --branch-id ID` (repeatable), or `execute_selected`, runs only
explicitly selected prepared branches without modifying prepared.json. Unknown,
empty or duplicate selections fail before worker launch. State records omitted
branches and identifies subset completion separately from full-plan completion.
Unpaired completed branches retain validated observation bundles, cleanup and
checkpoints; analysis.json marks them as observations only and does not invent
a timestep extrapolation. Complete pairs retain the existing analysis contract.
This is a Python orchestration option; no native INPUT parameter changes.
