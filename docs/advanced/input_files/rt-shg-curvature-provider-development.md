# Fixed-frame sHG curvature provider: development contract

This is unpublished, exploratory CPU work. The provider and measurement APIs
are not a new INPUT switch or a completed material SCF compensation path.
The existing production propagation behavior remains unchanged.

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

## Actual SCF integration boundary

The next runtime must copy the assembled Htrial after its GS/propagation matrix
construction and before base `iter_finish`. That base call updates Vout; the
independent probe then integrates Vout-Vtrial using the same Htrial copy.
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
Active failures and nonconverged/maxiter endpoints must stop before history or
coefficients are published; there is no silent raw fallback.

## Fresh engineering evidence

At clean local commit `609c8315c9fb41baf805e1e4eff9cf525504ba13`:

- Provider: 15/15 GTests native and on each of two MPI ranks, including real
  BLACS layout/empty-column shards, analytic references and evidence isolation.
- History/stencil: 35 pass plus one MPI-only skip native; 35 pass plus one
  fork-only skip per MPI rank. The original fork assertion runs natively.
- Real Gint/probe: 11/11 native and per MPI rank, including silent independent
  integration and rank-local option/support failures.
- Full `abacus_basic_para` links with GNU 11.4, C++11, CPU/OpenMPI, LibRI/LibXC off.
  Binary SHA-256: `ec5f40150b7fc51a196174bf574c919444a62eb9f00fdffe16ba6c27bf284b43`.

The first fixed-R fixture failure and the terminated MPI fork run are retained.
The former lacked a populated R index before `fix_R`; precondition assertions
were added without relaxing rejection. The latter is not a successful test run.
No material or remote scientific job was started. Full SCF activation, real
source binding, construction/SCF noise, stability, accuracy and cost remain open.

There are no user-visible INPUT changes in this provider/measurement patch, so
generated parameter YAML/Markdown regeneration is not applicable. Header growth
is restricted to owned result/configuration types and required NaN defaults.
