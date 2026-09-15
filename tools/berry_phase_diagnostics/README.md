# Berry diagnostic reference tool

Run from the e7 diagnostic worktree with:

```powershell
python tools/berry_phase_diagnostics/reference_lu.py
```

The tool uses frozen complex matrices only. `numpy.linalg.slogdet` supplies the
independent determinant phase and log-magnitude reference; SciPy's LAPACK
`getrf` supplies an independent `INFO` check; `scipy.linalg.lu` supplies
`P`, `L`, and `U`. The residual convention is

$$
R_{PLU}=\frac{\|A-P L U\|_F}{\max(\|A\|_F,\epsilon)}.
$$

This covers ordinary complex matrices, an explicit pivot case, large/small
scales, a near-singular matrix, and an exactly singular matrix. It is a
diagnostic for a frozen matrix, not a proof of Berry phase accuracy and not a
substitute for a same-input ABACUS regression.

The actual distributed entrance is the MPI/LCAO test target
`MODULE_IO_berry_lcao_determinant_test`. It calls the production sequence
`ScalapackConnector::getrf` -> the shared local pivot/determinant helper ->
`MPI_Allreduce(..., MPI_PROD, DIAG_WORLD)`. Its fixed cases include a forced
pivot, near-singular and singular matrices, overflow/underflow, and NaN. A
usable MPI+ScaLAPACK build can run it with:

```text
cmake --build <build> --target MODULE_IO_berry_lcao_determinant_test
ctest --test-dir <build> -R MODULE_IO_berry_lcao_determinant_test_parallel --output-on-failure
python tools/berry_phase_diagnostics/reference_lu.py --actual-log <test-output>
```

The last command is the independent high-precision check for the six
`BERRY_LU_PROBE` records. If MPI/ScaLAPACK is unavailable locally, keep the
test source and expected probe format as the reusable asset and record the
actual-path test as unrun; the NumPy/SciPy output above is not a substitute.
The actual-log checker derives `finite` and `phase_defined` from the recorded
real/imaginary determinant, verifies the expected magnitude with a scale-aware
tolerance, and checks the wrapped phase. Thus a sign-flipped near-singular
determinant or a NaN pivot cannot pass by printing optimistic marker fields.

## Runtime diagnostics

Configure with `-DENABLE_BERRY_DIAGNOSTICS=ON` to compile the optional
diagnostic channel. The default is `OFF`, and the disabled build does not add
the diagnostics translation unit. When enabled, output is one line per
direction after a complete sample, followed by the sample wall time. It
contains string/link counts, occupied bands, global basis and distributed
workspace scales, LU `INFO`, determinant absolute-value range, and max/mean
times for allocation/zero, preparation arithmetic, GEMM1, GEMM2, LU,
pivot/determinant, and the existing Allreduce. It does not print individual
links or add a barrier to the computational route.

For the LCAO route, `local_workspace_complex` is the three distributed complex
arrays (`midmatrix`, `C_matrix`, and `out_matrix`) expressed in element count;
`local_pivot_integer` is the local pivot-array length. The diagnostic reductions
run only after all three directions of the sample and do not replace or reorder
the existing determinant Allreduce.

## Same-input plan

`emit_layout_commands.sh` prints, without executing, the uninstrumented versus
instrumented commands and metadata records for the required 64-core layouts
`64x1`, `32x2`, and `16x4`, plus separately selected fixed-MPI-rank OMP sweeps.
`regression_plan.md` defines identity, binding, and interpretation rules.
After a pair has been run, `compare_observables.py` performs a strict comparison
of the physical output markers while ignoring only `BERRY_DIAGNOSTICS` lines:

```powershell
python tools/berry_phase_diagnostics/compare_observables.py baseline.log instrumented.log `
  --baseline-current baseline/current_tot.txt `
  --instrumented-current instrumented/current_tot.txt `
  --require-diagnostics
```

The strict text result is reported separately from the time/sample-matched
numeric result. Numeric comparison checks record completeness, finite values,
and the predeclared tolerances in `regression_tolerances.json`; a text mismatch
is not by itself a physical failure. ABACUS does not emit the current as `J_`
log markers in this route: `current_tot.txt` has four whitespace-separated
columns `step J_x J_y J_z`, with values in the declared
`current_total/ucell.omega` convention. The current row for a
`TD_OBSERVABLE_SAMPLE istep` is `istep + 1`; the comparator enforces this
mapping, column count, direction order, finite values, and row completeness
from `current_tot_contract.json` rather than manufacturing a J log.

The final result is `UNDETERMINED` until both a same-source OFF/ON build receipt
and an independent repeatability receipt are supplied. Those receipts must be
bound to the compared run's source identity, binary hashes, normalized
dependencies, and (when present) input/receipt hashes through `run-identity.json`.
This prevents the old `49724.143` pair from being retroactively promoted: it has
neither receipt under the corrected identity contract.

`source_identity.py` records the base commit, complete tracked patch, and the
SHA-256 inventory of every modified or untracked file. `verify_build_pair.py`
then requires OFF/ON CMake caches to differ only in
`ENABLE_BERRY_DIAGNOSTICS`, checks normalized `ldd` output, and records both
binary hashes. Its `--check-receipt` mode additionally requires the actual
OFF/ON binaries and freshly captured `ldd` files, and rejects a stale or wrong
receipt before `mpirun`. The manifest and receipt must be written outside the
source tree, normally into the run directory. The comparator accepts a build
receipt only when it contains the source identity, both binary hashes, and both
normalized dependency hashes matching the run identity. A
repeatability receipt must contain `baseline_vs_baseline.verdict=PASS` and
`instrumented_vs_instrumented.verdict=PASS`; a bare `{"verdict":"PASS"}` is
intentionally insufficient.

`run_64core_smoke.sbatch` is retained as historical evidence only; it uses the
wrong `dt0050` case, `ENABLE_LIBRI=ON`, and `abacus_std_para`. The reviewed
`run_64core_dt0100_pair.sbatch` is the reusable 32 MPI x 2 OMP / 64-core asset:
its required build target is `abacus_basic_para` with `ENABLE_LCAO=ON`,
`ENABLE_MPI=ON`, `ENABLE_LIBRI=OFF`, `ENABLE_MLALGO=OFF`, and Release mode. It
derives `td_dt=0.10000000`, `td_tend=68`, and short-step settings from the
frozen reference input, requires pre-existing verified binaries and receipts,
and never compiles implicitly. Submission remains an explicit user-authorized
operation. The `scf_thr=1.5e-1` micro case is performance-only and is not a
precision or convergence reference. The runner requires an explicit absolute
`BERRY_TOOL_DIR`, so copying the Slurm file does not break its helper paths;
the local preflight can be checked without Slurm or `mpirun`:

```bash
BERRY_TOOL_DIR=/absolute/path/to/tools/berry_phase_diagnostics \\
BERRY_PREFLIGHT_ONLY=1 bash /independent/copy/run_64core_dt0100_pair.sbatch
```
