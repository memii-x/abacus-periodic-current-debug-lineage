# Occupation-block endpoint overlap metric

## Objective

Extend the existing endpoint diagnostic for

\[
M_k(t)=C_k(t)^\dagger S_k(t)C_k(t)
\]

so the maximum off-diagonal error is reported separately for pairs of
initially occupied orbitals, mixed occupied/zero-weight orbitals, and pairs of
zero-weight orbitals. The change is diagnostic-only: it must not alter the
wave functions, density matrix, current observable, Hamiltonian, overlap
matrix, or propagation.

The scientific run will use the existing endpoint-normalization branch rooted
in the committed `f086efe` scientific snapshot. It will use `td_dt=0.005 fs`
for 5000 propagation steps, giving a physical duration of 25 fs.

## Occupation semantics

ABACUS RT-TDDFT propagates orbitals with the occupation weights inherited from
the initial state. Physical excitation appears through time evolution of the
initially occupied orbitals, not through reassignment of `pelec->wg`.

At each k point, build an occupation mask from the initial `pelec->wg` values,
using the existing `ModuleBase::threshold_wg` threshold:

- `initial_occ`: occupation weight is above the threshold;
- `zero_weight`: occupation weight is at or below the threshold.

The mask is fixed for the RT trajectory. The three reported blocks mean:

- `OO`: initially occupied--initially occupied;
- `OU`: initially occupied--zero-weight, in either matrix orientation;
- `UU`: zero-weight--zero-weight.

These names do not represent instantaneous valence/conduction populations.
Dynamic excited-state populations would require a separate projection
diagnostic and are outside this change.

## Source interface and output

Extend `module_rt::PsiMetric` with:

- `max_offdiag_oo`;
- `max_offdiag_ou`;
- `max_offdiag_uu`.

Extend `measure_psi_metric` to receive the fixed occupation mask for the
current k point. During the existing scan of the distributed
\(C^\dagger S C\) matrix, classify every off-diagonal matrix element into
exactly one block and update both the existing all-band maximum and the
corresponding block maximum. Reduce all four maxima over MPI ranks.

Keep all current columns in `overlap_metric_endpoint.txt` unchanged and append:

```text
worst_initial_occ_oo_k max_offdiag_initial_occ_oo
worst_initial_occ_ou_k max_offdiag_initial_occ_ou
worst_zero_weight_uu_k max_offdiag_zero_weight_uu
```

The existing `max_offdiag` remains the all-band maximum, and must satisfy,
within floating-point comparison,

\[
\max_{\mathrm{all}}
=\max(\max_{\mathrm{OO}},\max_{\mathrm{OU}},\max_{\mathrm{UU}}).
\]

Only the worst k point is required for each block in this change. Reporting
the individual band pair can be added later if one block is shown to dominate.

## Validation

1. Extend the `norm_psi` unit test with a synthetic occupation mask and
   controlled OO, OU, and UU off-diagonal entries.
2. Verify every block maximum and the all-band maximum identity.
3. Verify the endpoint normalization still reduces the diagonal endpoint
   metric to numerical precision.
4. Run a short real MoS2 smoke test and confirm:
   - the new columns are emitted once per electronic step;
   - current-component reconstruction remains closed;
   - the diagnostic does not change the current relative to the same endpoint
     binary apart from floating-point noise.

## Scientific run

Reuse the completed `dt=0.005 fs` legacy input as the physical-time reference,
but run the endpoint-normalization binary containing only the new diagnostic.
The intended timing diff is:

```text
td_dt          0.005
estep_per_md   5000
td_tstart      1
td_tend        5000
td_error_t0    1756.484
out_freq_td    5000
out_wfc_lcao   1
```

Keep `td_error_amp=0.016`, `td_error_k=0.4`, PBE, sHG,
the 12x12x1 k mesh, structure, basis, pseudopotentials, and all current
settings unchanged.

Compare the new run against endpoint `dt=0.01 fs` at identical physical times,
and against the completed legacy `dt=0.005 fs` run for the current shift.
Primary checkpoints are 5, 9, 13, 17.5, and 25 fs.

## Explicit non-goals

- No Loewdin, Gram--Schmidt, or other full orthogonalization.
- No occupation reassignment during RT propagation.
- No instantaneous-band population calculation.
- No change to current-density time interpolation or current operators.
- No reuse of the official `2257279b` tree for the scientific run.
