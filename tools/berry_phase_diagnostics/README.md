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

## Independent AO second-moment reference

An `ENABLE_BERRY_DIAGNOSTICS=ON` LCAO binary can emit a small, opt-in probe
for the cached second-position moments:

```bash
ABACUS_BERRY_LINK_ORDER=2 \
ABACUS_BERRY_MOMENT_PROBE=1 \
mpirun -np 2 <abacus_basic_para>
```

The probe is diagnostics-only and does not run unless
`ABACUS_BERRY_MOMENT_PROBE` is set. It defaults to the $(L,N,m)=(0,0,0)
pair and prints $R$, $S$, and
$(Q_{xx},Q_{xy},Q_{xz},Q_{yy},Q_{yz},Q_{zz})$. Probe records may also append
`R3=(...)` in the ten-component order below; older logs without it remain
valid. When present, the tool reports the observed-to-reference absolute and
relative R3 errors. `R3_error_over_max_reference` normalizes the maximum
absolute error by the largest reference component and is null when every
reference component is numerically zero. The
`ABACUS_BERRY_MOMENT_PROBE_L1/L2/M1/M2` environment variables select a
different angular channel for a follow-up check. The independent Python
reference evaluates s, p, and d pairs directly in spherical coordinates:

```bash
python tools/berry_phase_diagnostics/ao_moment_reference.py \
  --orb tests/PP_ORB/Si_gga_8au_100Ry_2s2p1d.orb \
  --probe-log <order3-factor1-run>/running_nscf.log \
  --factor 1 --json-out <result-dir>/ao-r3-factor1.json
```

`--orb` is an alias for `--orbital`; `--factor` labels the production
moment-k-mesh factor and, if the log contains a `BERRY_MOMENT_KMESH` marker,
requires it to match. It does not change the independent quadrature. Use
`--q-halving Q0` on the same command to add the four-direction order-scaling
series to the JSON output.

It deliberately uses linear interpolation instead of ABACUS's spline table,
so the comparison is an independent integration check rather than a duplicate
of the production table builder. The quadrature reports the ten independent
symmetric Cartesian third moments in the fixed order
`xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz`. Adding `--q qx,qy,qz` evaluates the
direct exponential in the same quadrature pass and reports order-1, order-2,
and order-3 Taylor link errors. For a compact truncation-order check,
`--q-halving Q0` evaluates $q_0,q_0/2,q_0/4,q_0/8$ along x, y, z, and the
normalized oblique direction $(1,2,3)/\sqrt{14}$. The order-3 term is
$+i\sum_{ijk}q_iq_jq_kR_{ijk}/6$, with symmetric-component multiplicities
included in the contraction. If the input probe contains `R3=(...)`, this also
compares that production diagnostic value against the independent AO integral.
The q-halving result is still only a fixed-AO Taylor-order check; it does not
certify the occupied-subspace determinant, Berry polarization, or TD
propagation, and is not a production tolerance gate.

For a same-input, same-wavefunction AO-link comparison, set
`ABACUS_BERRY_LINK_ORDER=2 ABACUS_BERRY_LINK_ORDER_COMPARE=1`. The diagnostics
path temporarily rebuilds the first-order legacy `midmatrix` from the same
cached $S,T$ data and reports finite per-link differences. It does not replace
the production determinant path and does not claim a determinant-level gate.

For the static occupied-subspace check, additionally set
`ABACUS_BERRY_DETERMINANT_ORDER_COMPARE=1`. After the normal order-2 result,
the diagnostics path performs a second GEMM/LU with the same `psi_in` and the
first-order legacy link, then prints the wrapped determinant-phase difference.
This is a mechanical fixed-wavefunction check; its physical tolerance must be
declared separately before production use.

For an independent occupied-subspace determinant check, set
`ABACUS_BERRY_DETERMINANT_REFERENCE=1` in a diagnostics build. For each link,
the channel copies the pre-LU distributed matrix, reconstructs the complete
occupied-band matrix with an MPI sum, and evaluates its phase and log-magnitude
with a small explicit partial-pivoting elimination. It reports
`BERRY_DETERMINANT_REFERENCE` with `delta_phase`, `delta_log_abs`, and fixed
engineering tolerances of `1e-10`. The reference is diagnostics-only and adds
an $O(n_{occ}^2)$ all-reduce per link; it is never called by a normal build.
On the 10-step MoS$_2$ PBE check, 3300 records were `PASS`, with maximum phase
and log-magnitude differences of $3.6\times10^{-15}$ and
$4.2\times10^{-16}$, respectively. This validates the occupied-subspace
determinant reduction independently of ScaLAPACK, but it is not an independent
exponential link integral or a production convergence certificate.

For a diagnostics-only occupied-subspace comparison against a direct real-space
exponential link, set `ABACUS_BERRY_EXACT_LINK_REFERENCE=1` in a build with
`ENABLE_BERRY_DIAGNOSTICS=ON`. The path reuses the existing Lebedev/Gauss
`FR_overlap` integrator to form the direct exponential AO link, then applies
the same distributed occupied-coefficient GEMM/LU and reports
`BERRY_EXACT_LINK_REFERENCE`. `ABACUS_BERRY_EXACT_LINK_REFERENCE_LIMIT=N`
limits the number of links (default `1`, maximum `16`). The fixed quadrature is
`400` radial points and Lebedev degree `302`; this explicit reference path is
never entered by a normal production build. Set
`ABACUS_BERRY_EXACT_LINK_REFERENCE_DIRECTION=1|2|3` to count only links whose
`dk` is along the selected reciprocal direction; zero selects all directions.
`status=AVAILABLE` means both
determinants are finite; it is not a tolerance pass. In a short MoS2 PBE link
check, factor 1/order 1 gave a phase difference of `4.31e-4` rad and factor
1/order 2 gave `-6.51e-4` rad, while the matrix maximum difference fell from
`1.74e-1` to `3.21e-2`. This wires the direct reference through the actual
occupied subspace, but the phase-error tolerance and multi-link convergence
gate remain open. A three-link sample in each direction gave maximum absolute
phase differences of about `6.51e-4`, `3.04e-4`, and `1.39e-4` rad for directions
1, 2, and 3; this directional spread is why no global tolerance is declared yet.
Changing the direction-1 mesh to 8x8, 10x10, and 12x12 gave phase differences
`1.308e-3`, `6.505e-4`, and `3.841e-4` rad, respectively, consistent with the
expected cubic residual of a second-order link. The next precision change must
therefore target a third-order or direct-exponential link, rather than only
raising the cached-Q mesh factor.

The diagnostics build also accepts the explicit exploratory control
`ABACUS_BERRY_LINK_ORDER=3`. It constructs matched `r^3 Y_1m` and `r^3 Y_3m`
channels, converts the ten real-harmonic channels to Cartesian third moments,
and adds `+i(q.r)^3/6` to the link expansion. The default remains order 1 and
order 2 is unchanged. On the same one-step MoS2 PBE input (2 MPI x 2 OMP,
factor 1, direction 1), the first-link direct-reference results were:

| k mesh | order 2 phase | order 3 phase | order 2 matrix max | order 3 matrix max |
| --- | ---: | ---: | ---: | ---: |
| 8x8x1 | `-1.308e-3` | `-1.998e-4` | `5.697e-2` | `1.434e-2` |
| 10x10x1 | `-6.505e-4` | `-1.288e-4` | `3.212e-2` | `1.450e-2` |
| 12x12x1 | `-3.841e-4` | `-1.006e-4` | `1.957e-2` | `1.459e-2` |

These are exploratory link-level improvements, not a production tolerance gate;
the remaining error includes finite radial/moment-table and direct-quadrature
effects. With `ABACUS_BERRY_PREPARE_COMPARE=1`, the order-3 cached and legacy
prepare paths covered 80 links with `global_mismatches=0` and
`global_nonfinite=0`. The extra third-moment tables increase initialization
cost and memory, so order 3 remains opt-in and HSE/long-window production
validation is still open.

The committed `independent_determinant_reference` section in
`precision_gates.json` declares the $10^{-10}$ phase and log-magnitude markers.
Run `evaluate_determinant_reference.py --log <running_md.log>` to parse the
diagnostic records and return `PASS`, `FAIL`, or `UNDETERMINED`; use
`--metrics-out` to preserve the parsed receipt outside the source tree.

The `real_ao_link_reference` section declares the exploratory fixed-AO gate for
an `ao_moment_reference.py` manifest. Run
`evaluate_ao_link_reference.py --manifest <manifest.json>` to check the
factor-8 moment errors, the factor-1-to-factor-8 improvement, and the
first-/second-order $q$-scaling ratios. This gate only covers the local
two-centre moment/link reference; it is not a production $P/J$, k-point, HSE,
or long-window certificate.

The `independent_exact_link_reference` section is the narrower gate for the
direct exponential values emitted by the same real-AO manifest. Run
`evaluate_exact_link_reference.py --manifest <manifest.json>` to require
positive order-1 and order-2 errors, a declared order-2 improvement, at least
three halved-$q$ levels, and the expected quadratic/cubic scaling. A `PASS`
closes only the fixed-AO exponential-link check; it does not combine the link
with the occupied coefficients or certify TD propagation.

The second-order moment cache accepts an additional exploratory control,
`ABACUS_BERRY_MOMENT_KMESH_FACTOR=N` (default `1`, supported range `1..8`).
For `N>1`, the row and
column numerical orbitals are rebuilt together with the `r^2` auxiliary
channels on one matched radial k-mesh; changing only the auxiliary orbital is
unsafe because `Orb21`'s Fourier convolution reads both `Psi_k2` arrays on the
same grid. In the opt-in second-order path the same copies are also used for
the regular `S` and first-moment `T` tables, so all Taylor coefficients share
the mesh. Factor `8` reduced the Pb p/p $R=0$ independent $Q$ residual to
about $1.7\times10^{-5}$ in the local probe, but increased the small HSE/sHG
20-substep wall time from about 7.0 s to 7.8 s. This remains an opt-in
precision experiment; it is not a production default or a convergence claim.
Values outside `1..8` emit a runtime warning and use the safe default `1`; they
are not implicit requests for an unsupported factor-16 convergence point.

On the existing 47-atom Hf$_{14}$Al$_2$O$_{31}$ PBEsol fixture, a one-k-point
resource smoke (1171 LCAO basis functions, `scf_thr=0.2`, one MD call and a
0.2-fs TD window, 2 MPI ranks x 1 OpenMP thread) completed for both factors.
Factor 1 versus 8 used 351.93 versus 400.18 s wall time and 6040880 versus
7785840 kB peak process RSS; the printed polarization and `current_tot.txt`
were identical. The production-like 243-k-point input did not finish its first
TD step within five minutes on this low-resource host, so the reduced-k result
is a resource boundary only and is not a k-point convergence result.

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

`source_identity.py` records the base commit, complete tracked patch, the
SHA-256 inventory of every modified or untracked file, and the fixed tolerance
and current-file contract consumed by the comparator. `verify_build_pair.py`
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

### Short-window precision gate

`precision_gates.json` contains the predeclared engineering markers for the
next fixed-wavefunction and short-TD checks. It requires finite/pass LU and
determinant diagnostics, bounds the wrapped determinant phase difference, and
checks the integrated-current versus $\Delta P$ relation above the declared
signal floor. Evaluate an analysis-produced metrics JSON with:

```powershell
python tools/berry_phase_diagnostics/evaluate_precision_gates.py `
  --metrics <short-window-metrics.json>
```

This checker reports a diagnostic `PASS` or `FAIL`; it does not promote the
second-order path to the default and does not represent k-point, timestep,
HSE, or long-window scientific convergence. The gate specification is included
in `source_identity.py` so a run identity binds the thresholds used to
interpret its output.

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
