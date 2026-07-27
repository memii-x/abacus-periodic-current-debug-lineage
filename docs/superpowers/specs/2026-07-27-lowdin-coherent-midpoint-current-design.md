# Full-band Löwdin + coherent-midpoint current diagnostic

Date: 2026-07-27

Scientific base: `f086efed -> 2cab0f7cf`

Scope: CPU/ScaLAPACK LCAO RT-TDDFT, `out_current = 1`, `td_stype = 2`

## 1. Objective

Test whether the small current improvement previously observed from a coherent
midpoint observable is complementary to the much larger improvement obtained
from endpoint full-band Löwdin orthonormalization.

The existing full-band Löwdin propagation must remain unchanged. The new
midpoint state is diagnostic only: it is used to construct an additional
current observable and is never stored as the state for subsequent
propagation.

The formal comparison uses the existing MoS2 input with:

- `td_dt = 0.01 fs`;
- 2500 electronic steps;
- 25 fs physical duration;
- the same erf/sHG field, k mesh, structure, orbitals, pseudopotentials,
  occupations, output cadence, and parallel layout as the completed
  `2cab0f7cf` run.

## 2. Alternatives considered

### 2.1 Direct coherent midpoint of corrected endpoints — selected

After both endpoint states have passed full-band Löwdin correction, construct

\[
C_{n-\frac12}=\frac{C_{n-1}+C_n}{2},
\qquad
D_{n-\frac12}
=C_{n-\frac12}F C_{n-\frac12}^{\dagger}.
\]

Contract this density with the current operator evaluated with the midpoint
vector potential

\[
\mathbf A_{n-\frac12}
=\frac{\mathbf A_{n-1}+\mathbf A_n}{2}.
\]

This reproduces the definition used by the earlier coherent-midpoint
experiment and therefore directly tests whether its approximately 0.654%
legacy-relative improvement combines with the Löwdin correction.

### 2.2 Cross-time metric/gauge alignment before averaging — deferred

A stricter midpoint could align adjacent orbital frames through a cross-time
overlap such as

\[
C_{n-1}^{\dagger}S_{n-1,n}C_n
\]

and a polar-decomposition/parallel-transport transform before averaging. The
current source does not expose a validated cross-time overlap matrix, so this
would mix a new physical definition with the requested combination test.

### 2.3 Arithmetic average of endpoint currents — control only

\[
\mathbf J_{n-\frac12}^{\rm interp}
=\frac{\mathbf J_{n-1}+\mathbf J_n}{2}
\]

changes only the sampling time and omits the wavefunction cross terms. It does
not reproduce the previous coherent-midpoint diagnostic and is not selected
for this first test.

## 3. Invariants

The implementation must preserve all of the following:

1. Full-band symmetric Löwdin is still applied to all 23 bands after every
   initial-SCF and RT self-consistent iteration.
2. Endpoint propagation, density feedback, Hamiltonian construction,
   occupations, Berry polarization, `current_tot.txt`, and
   `current_tot_components.txt` are byte-for-byte algorithmically unchanged
   apart from harmless extra diagnostic work.
3. The midpoint wavefunction and midpoint density are temporary values used
   only while writing current.
4. The saved previous state is the converged, endpoint-Löwdin-corrected state
   from the preceding electronic step.
5. The first step without two adjacent physical endpoints must not emit a
   fabricated midpoint record.
6. The feature is restricted to the already validated CPU/ScaLAPACK,
   `out_current = 1`, non-k-resolved, `td_stype = 2`, `nspin = 1` path.

## 4. Data flow

For electronic step \(n\):

1. Propagate from the stored \(C_{n-1}\) to the trial endpoint \(C_n\).
2. During every inner self-consistent iteration, apply endpoint full-band
   Löwdin correction using \(S_n\).
3. On convergence, compute the normal endpoint density, endpoint current, and
   Berry polarization exactly as in `2cab0f7cf`.
4. Before the standard storage routine overwrites `psi_laststep` with \(C_n\),
   preserve its previous value \(C_{n-1}\) in a diagnostic-owned buffer.
5. In current output, construct a temporary `Psi` object containing
   \(C_{n-\frac12}\).
6. Use the existing fixed `wg` values to form the midpoint density matrix.
7. Convert the midpoint density to real-space DMR using
   \(\mathbf A_{n-\frac12}\).
8. Contract it with the same physical `current1` velocity operator and write a
   separate midpoint record.
9. Destroy the temporary midpoint state; continue propagation only from the
   normal endpoint state \(C_n\).

## 5. Source boundaries

The old non-Git prototype at

`/home/zya/opt/abacus-patched/current-coherent-midpoint-20260724/source`

is a behavioral reference only. The implementation must be made directly on
the clean `2cab0f7cf` tree and must not replace files wholesale.

Expected touched areas:

- `source/source_esolver/esolver_ks_lcao_tddft.h`
  - own a diagnostic buffer for the preceding converged endpoint;
- `source/source_esolver/esolver_ks_lcao_tddft.cpp`
  - preserve the preceding endpoint before `psi_laststep` is overwritten;
  - pass the diagnostic state to TD output;
- `source/source_io/module_ctrl/ctrl_output_td.h/.cpp`
  - thread the optional previous endpoint through the output interface;
- `source/source_io/module_current/td_current_io.h/.cpp`
  - construct the temporary midpoint state and density;
  - contract and write the extra current;
- a small helper/test file under
  `source/source_io/module_current/`
  - isolate midpoint arithmetic and output eligibility.

Only the minimum compatible subset of the old prototype is to be ported.
Unrelated three-layer-\(\mathbf A\), \(R\)-partition, or historical diagnostic
code must not be reintroduced because the current tree already has the
independent physical operator ledger.

## 6. Output contract

The existing files retain their current meaning:

- `current_tot.txt`: endpoint full-band-Löwdin current;
- `current_tot_components.txt`: endpoint operator ledger;
- `overlap_metric_endpoint.txt`: endpoint overlap diagnostic;
- `lowdin_orthonormalization.txt`: per-iteration Löwdin diagnostic.

Add:

- `current_coherent_midpoint.txt`.

Each row contains

```text
half_step_label Jx Jy Jz
```

where the label is \(n-\tfrac12\) in the existing one-based output
convention. The file must contain a descriptive header stating that:

- both endpoints have been full-band Löwdin corrected;
- coefficient averaging is direct and does not perform cross-time metric or
  gauge alignment;
- the midpoint state is observable-only.

No INPUT parameter is added for this one-purpose experiment. Emission is
enabled only under the same explicit diagnostic condition already used by the
tree: `out_current_components = 1` together with the supported `current1`
configuration.

## 7. Error handling

Abort with a clear message if:

- previous and current `Psi` shapes differ;
- the optional previous endpoint is present on only part of the supported
  output path;
- the midpoint density/current output file cannot be opened.

Do not emit midpoint data when no preceding endpoint exists. Do not silently
fall back to an endpoint state.

## 8. Verification

### 8.1 Unit tests

Test the isolated helper for:

- complex coefficient midpoint arithmetic;
- output eligibility;
- first-step suppression;
- shape mismatch detection where practical.

Retain and rerun the existing full-band Löwdin tests and current-component
ledger tests.

### 8.2 Smoke test

Run a short WSL calculation with the same 2 MPI x 6 OpenMP layout. Verify:

- exit code 0;
- `current_tot.txt`, `current_tot_components.txt`,
  `current_coherent_midpoint.txt`, `overlap_metric_endpoint.txt`, and
  `lowdin_orthonormalization.txt` are nonempty;
- endpoint ledger residual remains at roundoff;
- endpoint post-Löwdin metric remains below the existing \(10^{-10}\) hard
  threshold;
- endpoint `current_tot.txt` matches the `2cab0f7cf` reference for the common
  smoke window to numerical roundoff.

### 8.3 Formal 25 fs run

Use the completed full-band-Löwdin run as the immutable endpoint reference and
submit one new combination run with an input copied byte-for-byte from that
run. Record source commit, binary path and SHA-256, input diff, parallel
layout, start/finish time, and exit code.

## 9. Analysis and acceptance criteria

Use the same platform-shift definition as the existing report:

\[
\Delta J_y
=\langle J_y\rangle_{16\text{--}17.5\ {\rm fs}}
-\langle J_y\rangle_{0\text{--}2\ {\rm fs}}.
\]

Compare:

1. legacy endpoint current;
2. endpoint-\(S\) per-band-normalized current;
3. full-band-Löwdin endpoint current;
4. full-band-Löwdin coherent-midpoint current.

Report:

- shift and absolute shift divided by peak current;
- improvement relative to legacy and relative to Löwdin endpoint;
- peak change;
- correlation with the Löwdin endpoint current after half-step time alignment;
- \(J_y\) versus \(dP_y/dt\), with the polarization derivative aligned to the
  same half-step convention;
- long-platform mean over 15–25 fs.

Interpretation:

- a materially smaller absolute shift than
  \(1.3416\times10^{-10}\), without a comparable peak distortion or degraded
  \(J=dP/dt\), supports complementary errors;
- no significant change means the earlier 0.654% effect scaled away after
  Löwdin correction;
- a sign reversal, larger shift, or worse continuity residual means the
  near-100% arithmetic was coincidental or that direct coefficient averaging
  is not a valid midpoint in the time-dependent AO representation.

No result from this test alone validates direct coefficient averaging as the
final production observable. A positive diagnostic result motivates the
deferred cross-time metric/gauge-aligned formulation.
