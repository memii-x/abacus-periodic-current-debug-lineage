# Accepted density for standard RT current

The fixed-sewing sHG `out_current=1`, total-current consumer now uses the
accepted full-order DMK, rather than contracting the accepted full WFC into
another DMK. `AcceptedCurrentDensity` borrows Q only during its fold and owns
only the resulting sparse **complex** DMR. The accepted real DMR used by rho
and force cannot replace this owner: its discarded imaginary part contributes
to the real current contraction.

The new fold reuses the native DM helpers `get_dmr_block`, `build_kphase`,
`transpose_dmk_block` and `exp_mul_dmk`. It uses the legacy `Record_adj` sparse
shape, explicit local-to-global layout, native conjugate-first Q and the same
hybrid phase as the previous consumer. It does not copy full Q, reconstruct
coefficients, reweight stars, or mutate either accepted Q or spin DMR channels.
Both independent spin channels enter the current sum without `switch_dmr`.

## Endpoint phase and source contract

The manager's propagation-stage A may differ from the arriving-state A. The
production ordering in `ESolver_KS_LCAO_TDDFT::after_scf` is significant:

1. For `td_stype=2`, call `td_p->set_A_prop(istep, manager.A_state_ha())`.
2. Run the base `after_scf`, then `observe_rt_accepted_state`.
3. The existing restricted-current guard requires accepted A to equal the
   published `TD_info::A_prop_ha` before any current consumer is selected.

`TD_info::set_A_prop` updates both that static A and every stored hybrid phase
to `exp(i A dot R_cart)`. Thus, at this observable boundary the legacy current
already consumes the arriving-state phase, not the manager's independent
propagation-stage A. The new consumer receives that same `get_phase_hybrid()`
map. It checks the map against accepted A and the cell, but does not replace it
with a newly generated map or silently switch the current operator's frame.

Before reading or reusing complex DMR, require the expected accepted layer,
electronic step, SCF iteration, source version, sewing generation, time and A to
match the authoritative immutable snapshot. Also require full-grid order,
spin labels, occupations/weights, AO layout, atom-pair sizes and every required
R phase to match. Errors reject collectively before folding or tracing; local
rank disagreement cannot make only part of a BLACS communicator proceed.

The cache key includes the immutable snapshot's identity and owner, layout
owner/descriptor/atom offsets, sparse structure and complete phase map. A cache
hit skips the fold. A new source folds from Q, using a temporary owner and
publishing it only after completion. Returned container views expire on the
next miss or `invalidate`; callers must not retain or modify them. The solver
creates the cache lazily only when this total-current output is requested, and
resets it together with its accepted-state owners during initialization.

## Fallbacks and limits

The old WFC route remains for per-k current, nonfixed-frame calculations and
other field styles. Commutator current, force/EDMK and Berry are unchanged. A
source/phase mismatch in the new route is a stale-state error, not a silent
fallback with different physics. The file columns, electron-step numbering,
volume normalization and single global current reduction remain unchanged.

Tests compare against native `dm_from_psi -> cal_dmr_td` for unequal complex
occupations, nonzero A and one/two spin channels, followed by an independently
written legacy contraction. They check cache reuse, source turnover, unchanged
accepted Q and negative source/time/phase/weight/spin/grid/block cases. The
focused test is registered in `MODULE_ESTATE_dm_cal_DMR_test`, which already
owns the native WFC/DMK/DMR/full-state fixture and its MPI link closure. Only the
small density adapter is linked there; the legacy current writer and IO library
are not added to that target. The new test filename follows its implementation
module (`test_accepted_current_density.cpp`).

This is an engineering equivalence optimization. It does not establish material
current convergence, BEC accuracy or net material speedup; those require the
separate same-input full/reduced run comparison.

The adapter header includes `unitary_full_state.h` because it stores the source
identity by value, and includes `map`/`memory` because it owns those value
members. Its legacy writer helper only relocates the existing rank/output-path
global reads; the PR's global-dependency budget is unchanged. The adapter's
implementation is LCAO-guarded, matching the current writer in PW-only builds.
