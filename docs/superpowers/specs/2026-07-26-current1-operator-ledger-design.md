# Current1 Physical-Operator Ledger Design

Date: 2026-07-26

## Objective

Add a default-off diagnostic ledger for ABACUS RT-TDDFT `out_current=1`
that identifies which physical operator contribution leaves the periodic
platform-current offset. The diagnostic must preserve the existing total
current calculation and must reconstruct that total from independently
recorded components.

## Scientific and Version Scope

- Scientific base:
  `f086efed74b382a84c41516667174f94ef84190c`
  (`Snapshot f097 custom erf and HSE mother tree`).
- First implementation and validation:
  PBE, `nspin=1`, sHG, total `current1`.
- HFX is out of scope for the first implementation. The component interface
  may be extended later, but the first output must not contain a misleading
  zero-valued HFX column.
- `out_current=2`, per-k current output, midpoint changes, endpoint-A changes,
  propagator changes, and new physical formulas are out of scope.
- The existing `R=0` / `R!=0` diagnosis is retained as a cross-check dimension,
  not treated as a new scientific experiment by itself.

## Source Audit Result

For the f086 sHG `current1` path, the real-space velocity operator stored in
`Velocity_op::current_term` is assembled from two directly identifiable
physical sources:

1. `Velocity_op::calculate_grad_term()` contributes
   \(i\nabla_R\), the gradient/canonical-momentum term.
2. `Velocity_op::calculate_vcomm_r()` contributes
   \(-i[r,V_{\mathrm{nl}}]\), the nonlocal-pseudopotential commutator term.

There is no separate overlap-\(A\) matrix container on this path. The vector
potential enters the sHG density-matrix contraction through its real-space
phase. Therefore this implementation records only source terms that exist
unambiguously in the code; it does not invent an overlap-\(A\) label.

## Architecture

### Preserve the production total

Keep the existing three Cartesian `current_term` containers and all current
matrix writes unchanged. They remain the sole source of `current_tot.txt`.

### Add diagnostic component containers

When `out_current_components` is enabled, `Velocity_op` owns two additional
three-Cartesian container groups:

- `grad_term`: contributions written by the gradient kernel.
- `vnl_comm_term`: contributions written by the nonlocal commutator kernel.

Use an explicit component identifier and read-only getters. The identifier
provides a stable extension point for future physical sources without adding
unused first-version output columns.

The component containers are allocated only when diagnostics are enabled.
Their atom-pair layouts match the corresponding source kernel. A missing
component matrix for an atom pair means zero contribution from that source;
it is not an error in the production total.

### Mirror each kernel write

Each source kernel computes its matrix-element increment once. The same
increment is then added to:

1. the unchanged production `current_term`; and
2. the matching diagnostic component container.

The component value is not recomputed in an output routine, and the total is
not rebuilt from components for use by the simulation.

## Output Contraction and File Format

`write_current` contracts the existing DMR with:

- the production total operator;
- the gradient component operator; and
- the nonlocal-commutator component operator.

All contractions use the same atom-pair loop, sign convention, OpenMP
reduction, MPI reduction, volume normalization, and output step as
`current_tot.txt`.

For each physical component, accumulate separate `R=0` and `R!=0` buckets.
Write `current_tot_components.txt` with one header and one row per current
output step. Every vector has x, y, and z columns:

- `grad_R0`, `grad_Rnonzero`;
- `vnl_comm_R0`, `vnl_comm_Rnonzero`;
- `grad_total`, `vnl_comm_total`;
- `reconstructed_total`;
- production `current_total`;
- `reconstruction_residual`.

Definitions:

\[
J_{\mathrm{grad}}
  =J_{\mathrm{grad},R=0}+J_{\mathrm{grad},R\ne0},
\]

\[
J_{\mathrm{vnl}}
  =J_{\mathrm{vnl},R=0}+J_{\mathrm{vnl},R\ne0},
\]

\[
J_{\mathrm{reconstructed}}
  =J_{\mathrm{grad}}+J_{\mathrm{vnl}},
\qquad
\epsilon_{\mathrm{reconstruct}}
  =J_{\mathrm{reconstructed}}-J_{\mathrm{total}}.
\]

## Input and Error Handling

Add a default-false input parameter:

`out_current_components`

The first version accepts it only when:

- `out_current=1`; and
- `out_current_k=false`.

Unsupported combinations terminate with an explicit diagnostic message rather
than silently omitting the requested file.

Failure to open `current_tot_components.txt` also produces an explicit error.
The diagnostic does not change output scheduling or restart behavior.

## Verification

### Unit tests

- Component vector summation and residual calculation.
- `R=0` / `R!=0` bucket selection.
- Reconstruction from gradient and nonlocal components.
- Default-off behavior and unsupported-mode validation where the input-test
  framework permits isolated coverage.

### Build verification

- Configure from the exact f086 base with LCAO, MPI, LibRI, LibXC, and test
  support.
- Build and run the component-ledger unit tests.
- Build the complete `abacus_std_para` executable.
- Run `git diff --check`.

### Runtime verification

Use the same newly built binary for two otherwise identical short runs:

1. `out_current_components=false`;
2. `out_current_components=true`.

`current_tot.txt` must remain unchanged within exact reproducibility of the
same binary and runtime configuration.

For the enabled run:

- each output step must appear once in the component file;
- `grad_R0 + grad_Rnonzero = grad_total`;
- `vnl_comm_R0 + vnl_comm_Rnonzero = vnl_comm_total`;
- `grad_total + vnl_comm_total = reconstructed_total`;
- reconstruction residual must be near floating-point roundoff.

The first scientific run uses the established MoS2 PBE sHG baseline:

- `12x12x1` k mesh;
- `td_dt=0.01 fs`;
- y-directed erf field;
- amplitude `0.016`;
- erf parameter `k=0.4`;
- enough propagation to cover approximately 5--10 fs of the platform.

After closure is established, report the platform mean and standard deviation
for the gradient and nonlocal components. A second time step, basis change, or
k-mesh change is not started until the first ledger identifies which component
contains the offset.

## Acceptance Criteria

The implementation is complete when:

1. diagnostics are default-off and do not change the production current;
2. the full executable and focused tests build successfully on WSL;
3. the real PBE sHG run creates `current_tot_components.txt`;
4. all component identities close to floating-point roundoff at every step;
5. component platform statistics can attribute the observed current offset to
   the gradient term, the nonlocal term, or their cancellation; and
6. the source base, diagnostic commit or patch, build configuration, binary
   SHA-256, and run directory are recorded.
