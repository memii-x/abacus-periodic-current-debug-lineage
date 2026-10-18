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

The first adapter supports one node, semilocal nonmagnetic CPU calculations,
fixed ions, `td_stype=2`, fixed-sewing full-BZ propagation, and the same
MPI/AO/FFT/k/band layout in every worker. The backend validates the actual
converged integer occupations and payload layout. A reduced-k candidate in a
geometric plan remains a prediction; this adapter explicitly executes the
full-BZ reference on the original mesh. A template with `td_kpoint_symmetry=1`
is rejected rather than silently changed.

Prepare a compatible existing INPUT template and review the generated files:

```text
rt-response prepare /absolute/path/plan.json --template-dir /absolute/path/template --output-dir /absolute/path/new-run --mpi-ranks 1 --omp-threads 1 --cpu-budget 12 --max-concurrent 2 --memory-budget-mib 32768
rt-response explain /absolute/path/new-run
```

Preparation does not start SCF or RT. The template must explicitly use LCAO,
`symmetry=1`, `td_fixed_sewing_frame=1`, `td_kpoint_symmetry=0`, `chg_extrap=none`,
`td_propagator=3`, `td_orthonormalize=1`, `td_orthonormalize_every=1`, `nspin=1`,
`scf_thr=1e-10`, an allowed semilocal functional and canonical erf parameters.
CPU `ks_solver` is explicit (`genelpa`, `elpa`, `scalapack_gvx` or single-rank
`lapack`), with `kpar=bndpar=1`, no dispersion/isolation correction or stress,
and explicit `0 0 0` atom mobility flags. File wavefunction/charge initialization, restarts and unsupported
magnetic/hybrid/U/solvent/DeepKS/static-field/dipole/gate settings are rejected. The original template,
structure, mesh and PP/orbital bytes are hashed. PP/orbitals stay at their
canonical paths; preparation does not duplicate them. Those paths must be
compatible with ABACUS's INPUT path parser and contain no whitespace.

Each branch receives its own INPUT, STRU, KPT, output suffix and working
directory. Only the generated direction, timestep, counts, frozen-ion controls,
output controls and resource-path references change. The field rate and center
remain fixed in physical fs. Every branch uses `td_tstart=1` and the same
`td_tend` equal to the fine-grid step count, so the coarse grid never reaches a
timestep-dependent off boundary. The normalized shifted-erf field is exactly
zero at physical time zero; the native hybrid endpoint path integrates the
first interval from zero to the first endpoint.

CPU limits include the resident producer plus all concurrent branches.
OpenMP is bounded explicitly and BLAS libraries use one thread per rank.
Memory preparation checks a configured envelope with four times the per-rank
wire cap for every resident producer/branch group, plus their private solver
estimates. Encoded images, native arrays and shared pages may coexist; a wire
cap does not bound total memory. Snapshot size is checked again at readiness.
Native peak memory remains unmeasured, and private-memory estimates are not
OS-level hard limits. An MPI launch is an explicit argument list, for example repeated
`--launcher-arg=mpiexec --launcher-arg=-n --launcher-arg={ranks}`. No shell string,
running-MPI fork, server submission, or remote operation is involved.

For an authorized calculation in an existing node allocation:

```text
rt-response execute /absolute/path/new-run --backend /absolute/path/abacus
rt-response analyze /absolute/path/new-run/analysis.json --output /absolute/path/new-run/report.json
```

`execute` first requires `abacus --rt-response-capabilities` to advertise the
exact native-memory worker protocol, backend ID and explicit source commit.
The input-chain hash is recorded separately from the reported source commit.
It rejects unsupported or changed
capabilities and modified staged inputs/assets before starting a producer.
ABACUS performs one SCF and publishes its native payload to read-only POSIX
shared memory. Independent process/MPI groups import that mother snapshot and
hold private mutable propagation state. Python handles only small requests,
identities and observations, never ground-state matrices.

The producer remains alive until all branches have stopped. Failure, timeout,
or interruption stops owned worker process groups, signals release, and invokes
the native idempotent cleanup entry. Logs and an execution manifest are
retained under `control/` and each worker directory. A used execution directory
cannot be rerun; prepare a new isolated directory. Cleanup failure is reported
as a failed execution.

The native worker TSV and, for dielectric targets, the nonempty native gdir=0
Berry log are retained with hashes. A version-specific adapter verifies clocks,
units, atom order, source/snapshot/layout/physics identities and field shape,
then writes observation bundles and a two-timestep analysis manifest. The
estimator preserves initial baselines, raw observations, extrapolated curves,
fits and residuals. It does not turn a successful process into a validated BEC
or dielectric result.

`tests/test_execution.py` uses a deliberately fake executable to verify process
coordination, concurrency, fail-closed capability/input gates, cleanup, CLI
routing and identity handoff. Most coordination tests mock the observation
writer; a separate integration test generates explicitly synthetic native TSV
and Berry records and passes them through the real parser and tensor analysis
CLI. These tests do not establish real ABACUS snapshot reuse, propagation
correctness or speed.
