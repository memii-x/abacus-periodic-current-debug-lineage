# Symmetry develop integration

Long-lived branch: `codex/develop-symmetry`, based on published main
`78b23de9a094ed51452ffdfe8eb376f93bf59d05`.
The legacy `feature/rt-field-symmetry-response-pbe` checkout and its dirty
changes remain untouched; do not merge its full history over the official-first baseline.

## Scope and promotion

Port existing conservative spatial-unitary field-preserving subgroup selection,
the DMK/DMR restoration service, static sewing caches and guarded restoration
optimizations by function. Keep the default full-k path unchanged. Preserve
existing unsupported-path guards; do not infer force/Berry/HSE/multi-MPI support
from current-only legacy comparisons. Complete time-dependent sewing and WFC
forensic consumers are not the first production migration.

Selected, verified commits may be merged into main without deleting this branch.
Further symmetry research remains on this branch. A merge requires fresh build,
focused tests, default-off regressions, supported-path comparisons and separate
end-to-end timing evidence. Historical speedups are context, not new-version certification.

## Incremental sequence

1. Standalone field/center-sewing selection kernel with skew-cell tests.
2. Input and k-star selection adapted to current cell/symmetry interfaces.
3. DMK/DMR restoration and explicit static-cache identity/lifecycle.
4. Guarded canonical-monomial/sparse restoration optimizations.
5. Supported-path and default-off validation before selective main promotion.

Current step: only step 1 code is added; no solver or INPUT caller is connected.
The historical selector assumes unitary input operations and identity at index 0.
Before caller integration, verify current operation ordering and operation-table
conventions; index 0 cannot be assumed identity without this caller contract.
The kernel tests do not establish subgroup closure or full physical equivalence.

No new scientific run or remote action is implied by branch initialization.

## Step 1 checks (2026-10-07)

The standalone C++11 kernel and six GTests compile with GNU g++, system gtest,
and `source_base/matrix3.cpp`; all six tests pass. The standalone link uses
`-ffunction-sections -Wl,--gc-sections` to discard the unused Matrix3::to_matrix
conversion (a first direct link without section GC lacked its matrix dependency).
The production symmetry object and focused test target have explicit CMake entries.
Full application/CMake-target builds have not yet been run for this new worktree;
this result establishes only the isolated kernel test, not solver integration.
Evidence outside the source tree: `analysis/symmetry-main-integration-20261007/field-test.xml`.
Header governance: Matrix3/Vector3 use forward declarations; `<vector>` is
required for the explicit std::vector API and is the remaining expected warning.
