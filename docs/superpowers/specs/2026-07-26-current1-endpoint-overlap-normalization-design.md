# current1 endpoint-overlap normalization A/B design

## Objective

Test whether the `O(td_dt)` current plateau shift is primarily caused by
normalizing the propagated endpoint coefficients with the midpoint overlap
matrix.

## Scientific baseline

- Mother snapshot: `f086efed74b382a84c41516667174f94ef84190c`
- Current component ledger: `69251a36be34de0674046bc5047a46d7b3eb345d`
- System: MoS2, PBE, sHG, 12x12x1
- Field: existing erf input, amplitude 0.016, y direction, k=0.4
- First A/B: `td_dt=0.01 fs`, 1750 steps, total time 17.5 fs

The current observable, field timing, Hamiltonian, SCF settings, k mesh,
structure, pseudopotentials, orbitals, and output cadence remain identical.

## Version A: legacy metric

Preserve the legacy propagation behavior:

`norm_psi(..., S_mid, C_end, ...)`

Add one endpoint metric record per electronic step:

- maximum diagonal deviation of `C_end^dagger S_end C_end` from one;
- maximum off-diagonal magnitude;
- real and imaginary trace deviation;
- worst k point and associated metric values.

The metric output must not alter wave functions, Hamiltonians, density
matrices, or current output.

## Version B: endpoint normalization

Inherit Version A and change only the metric passed to the post-propagation
normalizer:

`norm_psi(..., S_end, C_end, ...)`

Apply the same behavior to CPU and tensor paths. Do not change the midpoint
matrices used by the propagator.

## Output

Write `OUT.ABACUS/overlap_metric_endpoint.txt` with a header and one line per
electronic step. Keep the existing `current_tot.txt` and
`current_tot_components.txt` formats unchanged.

## Run matrix

Submit two local WSL runs initially:

1. legacy metric, `dt=0.01 fs`, 1750 steps;
2. endpoint normalization, `dt=0.01 fs`, 1750 steps.

If Version B reduces both the endpoint metric error and the plateau current
shift, submit one conditional confirmation:

3. endpoint normalization, `dt=0.005 fs`, 3500 steps.

Use the already running legacy `dt=0.005 fs`, 3500-step run as the matching
baseline. Do not submit a duplicate legacy half-step run.

## Acceptance criteria

The candidate is supported only if all of the following hold:

1. Version B substantially reduces the endpoint metric error.
2. Version B substantially reduces the plateau current shift, not merely its
   apparent time origin.
3. The physical current component ledger still closes to numerical precision.
4. Both `R=0` and `R!=0` changes are consistent with a common modified
   propagated state.
5. The conditional `dt=0.005 fs` result shows a consistent convergence trend.

If the endpoint metric is fixed but the current shift is essentially
unchanged, classify the mismatch as real but not the dominant cause. The next
target is the time discretization of a time-dependent nonorthogonal basis,
including endpoint or cross-time overlap, not another current-observable
time-layer adjustment.

## Interpretation boundary

The earlier molecule calculation used the Gamma-only route. It is not a
controlled comparison with the current multi-k periodic route and must not be
used to infer that the `R=0` current component should have no shift.
