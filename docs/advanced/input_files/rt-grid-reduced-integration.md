# Compatible grids and response/restoration integration

This integration merges `ab9d4b6c737da07a185fbdb0a127155765cdb69a`
into the compatible-grid branch at
`a3dddec6d86f0d6de95b029478f549ba746dbf33` without rewriting either history.
It retains the identity sewing bypass, analytic angular identity, streamed
reduced trial density, accepted-density current reuse, native response memory
workers, checkpoint support, and their explicit eligibility checks.

The grid work retains its shared field-operation selector, initialization before
FFT allocation, explicit-grid precedence, and lightweight `--check-rt-grid` CLI.
The combined driver accepts both a check-only flag and an optional response
request. Check-only mode does not create output directories. Response restart
still selects fixed input geometry and validates its restart input contract.
Grid selection exceptions retain the concise error handler; other response
worker exceptions retain their worker failure handling.

Both driver object lists are included: the grid checker and response worker
implementation. Unit-cell setup uses the shared grid-branch helper for ordinary
and response initialization. No propagation formula or field/time convention is
changed to resolve the merge.

## Scope of validation

Use the focused grid, field, rotation-k, DMR, response owner/memory/k-branch/shared
memory, response request and argument-parser tests, plus the external controller
suite. Repeat Si/MoS2 grid CLI fixtures using 1/2/4 MPI ranks. These are engineering
checks; no new scientific trajectory or speedup claim follows from this merge.

For full/reduced comparisons, check the target grid under the planned MPI layout
and explicitly bind the same actual dimensions in both inputs. In particular,
the full-BZ mother and reduced consumers must retain matching grid/layout
identities; grid compatibility alone does not certify integral or force accuracy.
Existing deployed binaries and jobs are not updated by a source merge.
