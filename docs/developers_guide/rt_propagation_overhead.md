# RT propagation overhead correction

Base: `8000ac010b7302ec7cd41fc34aef1d6249d9c555` (complete-field-subgroup
development). This is not a change to the CN generator, fixed-sewing formula,
positive-occupation selection, nonuniform weights or weighted polar transform.

## Selected columns

The old compact propagation path redistributed each selected column separately,
then repeated that packing in occupied orthogonalization. For leading columns,
the full and compact descriptors have the same block-cyclic ownership. Copy
local rows using actual BLACS coordinates and descriptor leading dimensions;
never infer coordinates from MPI rank. Empty local rows/columns remain valid.

For non-leading or differently distributed columns, batch each consecutive run
into one `Cpxgemr2d` call, preserving the requested selection order. The helper
returns the number of redistribution API calls for focused regression tests;
this is not a network-message or elapsed-time estimate.

Occupied orthogonalization borrows the input when every column is already
selected in order and its block-cyclic descriptor matches the compact layout.
Different coefficient blocking retains redistribution, even for a complete
selection. It still computes the corrected coefficients into a separate
buffer and only writes back after Gram/eigensystem/SVD success, preserving the
existing transactional failure behavior. SVD and tiny positive tails remain.

Tests exercise reversed BLACS maps, 1xN/Nx1/2x2 grids, padded leading dimensions,
empty local blocks, leading/offset/noncontiguous selections and differing block
sizes. Existing independent dense/distributed orthogonalization and fixed-frame
propagation tests remain the mathematical reference.

No INPUT behavior changes are introduced; generated INPUT metadata is unchanged.
No existing scientific job is cancelled, replaced or silently switched to a new
binary. A local engineering pass is not long-trajectory scientific acceptance.

## ELPA and numerical-library closure

The ELPA pkg-config file may list its own sequential MKL and Fortran interface.
When ABACUS selects MKL, its owned ELPA adapter substitutes the selected ABACUS
MKL closure for these transitive MKL entries. Provider-owned pkg-config targets,
non-MKL dependencies and compile/link options are retained. Non-MKL builds keep
their previous numerical dependencies. ILP64 is rejected, not silently changed.

On native Linux, inspect the ELPA library's ELF dependencies without executing
it. A GNU/Intel OpenMP mismatch is a configuration error: use a compiler/runtime
consistent with ELPA, or rebuild ELPA. The thread-count workaround is not a
replacement for a coherent toolchain. Shared ELPA may still intrinsically need
its sequential MKL library; the adapter must not claim to rewrite that DSO.

Configure-only regression fixtures:
`python3 toolchain/tests/test_elpa_math_compatibility.py`.
Native WSL ELPA configuration exercises real discovery; it does not certify the
125 Intel-MPI/MKL environment. No server binary or existing job is modified.

## Opt-in propagation detail timing

The existing `td_sewing_timing` stream gains ten completed local-accumulation
rows in each `hamilt2rho` scope: validation, selected-column transfer, k-folding,
fixed-frame transforms, propagation solve, Gram, eigensystem, weighted SVD,
orthogonalization application and band energy. All rank-local samples are
reduced together in the existing `finish()` reduction; no per-k synchronization
or output is introduced. Disabled scopes do not read the clock or communicate.

Every rank contributes the same fixed-length detail suffix, even when only one
rank enters a measured block. Zero means no measured work in that category
(including initial SCF); it is not a claim that all backend work was timed.
The current fine scopes cover the CPU distributed propagation path, not tensor
or GPU internals. Phase maxima need not add to the coarse propagation maximum,
and these detail rows must not be added to their enclosing coarse row.

Weighted SVD and eigensystem scopes retain all numerical calls and their order.
Tests compare fixed-frame propagation with profiling enabled/disabled exactly,
and verify aggregation when the writer is not the slow or measuring rank.
