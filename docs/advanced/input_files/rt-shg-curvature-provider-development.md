# Fixed-frame sHG curvature provider: development contract

This is exploratory CPU work. Publishing a source ref is not scientific
acceptance. The default-off
`td_quasistatic_compensation` now composes the provider, measurement and actual
CPU propagation APIs in SCF. Its material accuracy, stability and cost are not
accepted. Disabled runs keep the existing propagation path.

## Units and fixed frame

`ShgCurvatureHistory` owns complex snapshots of the three real-space field
connections D and the overlap S. Real inputs are validated and copied by
translation key, rather than bulk-promoted before checking their dimensions.
The `Parallel_Orbitals` owner remains borrowed: the caller must keep its values
and lifetime unchanged, including on empty local shards. Equal S values alone
cannot establish that geometry, basis and D belong to the same physical frame.
Changing that frame requires a new provider. Reset clears accepted history only.

Input Hamiltonians and `OutputDensityHResidual::delta_hr_ry` use Ry. Stored
Hamiltonians use Ha; D uses bohr, fields use Hartree atomic units, and all stamps,
midpoint times and time derivatives use Hartree atomic time. The stored nodes are

$$
\bar H_n=(H^{trial}_{n,Ry}+\Delta H_{n,Ry})/2-E_n\cdot D.
$$

The trial input uses $H^{trial}_{Ry}/2-E\cdot D$ without an unavailable future
output correction. Four causal nodes give the midpoint value and first/second
derivatives of this reduced H. Analytic $E\cdot D$, $\dot E\cdot D$ and
$\ddot E\cdot D$ are then restored at the physical midpoint. Folding uses the
physical $A(t_m)$, not the endpoint-average propagation phase. H''' remains
unavailable; fixed SR and the analytic phase supply S through its third time
derivative. No connection or compatibility residual is symmetrized away.

## Two evidence contracts

The provided-bound path retains `CurvatureAcceptance` and
`CurvatureTrialEvidence`. The caller must supply actual justified H error bounds
in Ha. A density SCF threshold or a raw HR residual is not such a bound.

The explicitly named exploratory path uses `MeasuredCurvatureAcceptance`,
`append_output_exploratory` and `fold_exploratory`. Accepted nodes require physical
SCF convergence, an independent output-H measurement, associated step/iteration
and source version, and a finite positive closure limit. The true measured norm
ratio and both reported closure values must satisfy that limit. A tiny nonzero
ratio cannot be relabelled zero by an absolute rounding tolerance.

An iteration-local trial is a valid argument of the SCF map; it cannot be
required to provide its own post-propagation closure before propagation. The
exploratory fold therefore has no such argument and never appends the trial.
Unknown endpoint/derivative bounds remain `error_bounds_available=false` and
NaN. Strict accessors and gates reject measured nodes; the two node kinds cannot
be mixed without an explicit reset. No observed contraction ratio is promoted
to a uniform fixed-point contraction bound.

Both paths use the same Hbar arithmetic and analytic field/phase folding.
Step/iteration/layout checks do not prove that a residual and a trial Hamiltonian
have the same value source. The caller must preserve that immutable association.

## Measurement and access

`OutputDensityHProbeOptions` separates measurement, diagnostics writing and
required support. Flags are copied at construction and agreed collectively.
Silent measurement neither consults/mutates the diagnostic INPUT flag nor opens
an output file. Required support rejects disabled or unsupported configurations
before I/O. The old constructor keeps its diagnostic behavior. The support scope
remains CPU fp64, local PBE/NCPP, nspin=1, fixed ions/cell, sHG and one k/band pool,
without extra density-dependent Hamiltonian extensions.

`HamiltLCAO::copy_shg_field_connection()` exposes independent values through a
typed observer installed by its factory. Missing operators and changed chain
heads are rejected; copied values do not own the borrowed orbital layout.

## Guarded SCF integration

The runtime copies the assembled Htrial after its GS/propagation matrix
construction and before base `iter_finish`. That base call updates Vout; the
independent probe integrates Vout-Vtrial using the same Htrial copy.
Rebuilding H between the copy and residual would break the association.

Use ordinary GS0 plus raw propagation intervals 1 and 2 as three accepted
history nodes; first active compensation is step3. Preserve history across
fixed-ion MD blocks. This startup does not justify a global fourth-order claim:
the existing independent startup model exhibits third-order contamination.
Restart and `init_wfc=file` need a separately defined history/GS seed strategy
and are rejected by the initial runtime design.

Per k, form the arithmetic common-phase H/S stage once and pass that owned
midpoint to the CPU caller. Actual $L_c=-iS_s^{-1}H_{s,Ry}/2$ comes from that
stage; the raw-map defect K uses physical-midpoint jets and common-phase L2.
The physical-left S must be folded from fixed SR at explicit A_left.
`Sk_laststep` and common-phase S are not proof of the left coefficient metric.
Active failures and nonconverged/maxiter endpoints stop before the last-step
state is force-saved; there is no silent raw fallback. All local runtime failures
are terminal. Distributed append has no rollback, so a failed owner cannot be
reused. `create_collective` allocates the probe locally before entering its
collective initialization; the runtime constructor is local and its caller
agrees construction success before collective capture.

The runtime independently refolds private Htrial and fixed SR at the endpoint
average Aprop to check the supplied current common-phase H/S. Previous common-
phase H/S still belong to the caller's accepted-history contract. Measured
output-H history and the raw trial-based stage differ at finite SCF closure;
that difference is retained and requires threshold convergence evidence.

The explicit multi-k Evolve entry consumes prepared midpoints and physical
endpoints without calling `updateHk` again. Its live Hamiltonian matrix view
supplies valid same-layout storage, not scientific stage values. The old entry
still updates each k as before. Enabled calls validate full-basis/Psi/Tensor
capacity and synchronize local preparation failures before collective kernels.

`td_compensation_h_closure_thr` defaults to 1e-10 and bounds the independently
measured native-HR normalized closure. It is separate from `scf_thr` and is not
an endpoint error bound. The independent `td_compensation.tsv` records mode,
step/SCF iteration, physical acceptance, history/source/frame, measured closure,
its limit, unavailable error bounds, and maximum inner-closure/Gram diagnostics.
Adaptive rows also record the minimum correction scale used and maximum
correction retries in the returned per-step reports. These are continuation
diagnostics, not error estimates or accuracy guarantees.
The old diagnostic INPUT need not be enabled. Raw startup rows have no inner
solve, and unaccepted rows have no independent output-H measurement.

## Fresh engineering evidence

At clean local commit `609c8315c9fb41baf805e1e4eff9cf525504ba13`:

- Provider: 15/15 GTests native and on each of two MPI ranks, including real
  BLACS layout/empty-column shards, analytic references and evidence isolation.
- History/stencil: 35 pass plus one MPI-only skip native; 35 pass plus one
  fork-only skip per MPI rank. The original fork assertion runs natively.
- Real Gint/probe: 11/11 native and per MPI rank, including silent independent
  integration and rank-local option/support failures.
- Full `abacus_basic_para` links with GNU 11.4, C++14, CPU/OpenMPI, LibRI/LibXC off.
  Binary SHA-256: `ec5f40150b7fc51a196174bf574c919444a62eb9f00fdffe16ba6c27bf284b43`.

The first fixed-R fixture failure and the terminated MPI fork run are retained.
The former lacked a populated R index before `fix_R`; precondition assertions
were added without relaxing rejection. The latter is not a successful test run.
No material or remote scientific job was started. This table is the earlier
provider-only snapshot; new runtime, multi-k and INPUT checks must be reported
separately after fresh execution. Construction/SCF noise, stability, material
accuracy and cost remain open.

The earlier provider/measurement patch had no INPUT changes. The new runtime
switch and closure threshold require regenerated parameter YAML/Markdown from
the new executable. Header growth is restricted to owned result/configuration
types and required NaN defaults. The solver reuses an existing logging stream
through one local alias: its global dependency budget decreases by one.

### Fresh SCF caller engineering check

At clean local `15f8a82d6addcfda6624237d6920fa30bb6a17a4`, full CPU/MPI
`abacus_basic_para` links. SHA-256:
`02441dc7310de438229b2a9db2b418a6250e0c2fc04c5b4f322c3babc8d9a616`.
The first full build exposed a HamiltBase/LCAO matrix-interface type error;
the typed query was fixed without changing the stage or formula.
The test-enabled cache raises the global language standard to `gnu++14` through
`cmake/Testing.cmake`. These results do not verify a C++11 build. A separate
production cache with testing off and explicit `-std=c++11` is an independent
release check; source compatibility is not inferred from the C++14 test binary.
That check exposed nonempty aggregate initialization of a slot with default
member initializers. Explicit slot construction and assignments preserve its
values under C++11; the repaired RT target compiled, while full-program
verification is tracked separately.

- Real Gint/probe/runtime/factory: native 18 pass and 3 MPI-only skips;
  two MPI ranks each pass all 21, including unowned-atom trace, independent
  nonzero DeltaHR/private-trial normalization and collective failure cases.
- Multi-k wrapper: 5/5 native and per MPI rank. The scientific fixed-gauge
  propagation chain is real; only the unsupported moving-gauge method has a
  throw-if-called link stub. This does not validate moving-gauge propagation.
- INPUT/help: 43/43 native, including defaults, metadata and invalid combinations.
- Parameter YAML and Markdown were generated by this executable and the repository
  generator. This snapshot is still unpublished and has no material run.

The old Gaussian MoS2 template has demonstrably nonzero tail occupations, whereas
this prototype requires equal positive propagated weights. It must not silently
drop those tails. A paired zero-temperature `smearing_method=fixed` baseline can
retain 23 bands and 26 electrons: iweights gives 13 equal positive weights and
10 exact zeros per k. That is a new common physical baseline, not a strict
reproduction of the old Gaussian trajectory. Material inputs and run authority
must state this distinction.

## Inner-solver stiffness and optional Anderson prototype

The original Picard finish branch could bypass its configured damping after a
failed independent closure check. It now continues with the configured damped
update. Both original closure checks and all tolerances remain unchanged.
An independently bracketed constant two-level small-seed branch reproduced the
old failure: the same 13 tests change from 12 pass/1 fail to 13 pass after this
repair. At 0.04 fs the default half-damped iteration remains noncontractive for
the deep-energy pair; the repair does not hide that separate limitation.

`ActualMapDefectInnerSolver::SafeguardedAnderson` is an optional dense-kernel
prototype, separate from the DenseReference/LowRank linear backend. It uses
real-coefficient AA-II, thin real SVD, bounded history and same-map residual
checks/backtracking. History never survives a kernel invocation. The default
kernel choice remains Picard. The enabled compensation runtime explicitly
selects Anderson with the DenseReference CN backend. Before conditional AA
collectives, runtime and preparation agree and validate the inner-solver enum;
only an agreed AA selection reads and compares its two integer and four real
controls. Picard continues to ignore unused AA fields, including NaN values.
No additional INPUT switch or mutable global control is introduced.

Map, Gram, CN, SVD and allocation failures remain fatal. Explicit proposal
guards and residual-growth rejection do not accept raw fallback states.
Successful results count actual map/SVD/CN work, including rejected evaluated
proposals and fresh checks; fatal calls do not return complete cost statistics.
The packed bridge broadcasts all fourteen integer statistics from the actual
BLACS (0,0) owner. A module-owned transactional accumulator checks successful
reports, rejects default unexecuted reports, guards unsigned cost-sum overflow,
and computes local per-k sums plus maxima. The solver never sums these already
broadcast reports again across MPI ranks. Last SVD rank is retained in each
report but is neither summed as cost nor described as a peak over the solve.
`td_compensation.tsv` appends returned-call work for both accepted and
unaccepted SCF trials. Raw startup and fatal/unreturned work are excluded;
wall time still includes the full physical run and cannot be inferred from
these counts. An incomplete report set fails collectively before acceptance.

Eighteen standalone tests compile with explicit C++11 and pass, including the
unchanged frozen oracle, nonorthogonal multiple occupied states, right-unitary
covariance, high-gap local-branch endpoints, rejected-work accounting and
configuration validation. For two nonzero seeds at 0.04 fs, Anderson needs
7--13 iterations instead of 247--303 for stabilized Picard in this model.
These are solve counts, not material timings. A solved implicit branch can
still have a substantial finite-step phase error; no uniform phase accuracy,
global branch uniqueness or material acceptance follows from this test gate.
