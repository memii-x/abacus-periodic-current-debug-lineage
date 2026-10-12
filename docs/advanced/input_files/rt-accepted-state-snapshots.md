# Accepted full-state forensic snapshots

Existing opt-in `td_sewing_diagnostics=1` now also writes one binary stream per
BLACS grid coordinate: `td_full_state_r<row>_c<col>.bin`. The streams contain
full-order accepted C, stored conjugate-first DMK, and physical endpoint H/S.
When total force computes native EDMK, its actual consumer buffers are appended
to the same stream, not recomputed by a diagnostic formula. No default, INPUT
registration, spin/layout support, propagation, ownership or physical algorithm
changes. The parameter parser/type/default metadata is unchanged; this document
describes the additional audit output, so no generated parameter regeneration
is required.

This is a forensic output, not a new restart interface or a performance cache.
It is deliberately disabled for timing. Space scales with full k count, AO
matrix size and accepted steps; start with a few endpoints. Snapshot output
errors are collectively rejected, rather than allowing partial-rank success.
No gather or new MPI operation is introduced. Rank-local global index maps
are explicit: offline readers must use them, not MPI rank or file ordering.
Empty row/column owners still produce valid metadata and zero-size blocks.

## Binary v1

Scalars use native byte order. Each record starts with eight ASCII magic bytes,
then uint64 marker `0x0102030405060708` identifying endianness. IEEE binary64
and adjacent real/imaginary double representation are compile-time checked.
Counts/indices use uint64. Complex arrays are native column-major local buffers,
with real then imaginary binary64 per element; no text rounding/clipping.

`RTFS0001` record:

1. Identity: step, SCF iteration, accepted source version, sewing generation
   (four uint64), followed by time/fs and Cartesian A (four binary64).
2. AO layout, then coefficient layout. Each has nine uint64 values: global
   rows/columns, local rows/columns, block size, process-grid rows/columns,
   grid row/column coordinate. Then local-row global indices and local-column
   global indices (counts given by that layout).
3. Spatial full-point count (uint64), then fractional coordinates (three
   binary64 per point). Spin channels use the same physical point order.
4. Weight matrix rows/columns (two uint64), then row-major binary64 weights.
   These are frozen full-k weights, including spin degeneracy, not just bare
   occupations. Positive bands select the propagated occupied subspace.
5. Four block collections, in order C, DMK, H, S. Each starts with k/spin
   block count (uint64), then for each block an element count and complex
   array. C uses coefficient layout; the other three use AO layout.

`RTED0001` record: identical identity, AO layout, then one EDMK block collection.
It is associated with the matching accepted RTFS record by step/source version;
it exists only when the total-force consumer is called. EDMK units follow native
Ry Hamiltonian convention, and its buffer uses the native stored conjugate-first
density convention. Do not pair records using array position alone.

Layouts are checked against the owning state before serialization. H/S and
coefficient block sizes must agree with those layouts and the frozen weights.
All numerical arrays are const views; no Psi cursor, source/version, matrices
or histories change. The accepted audit keeps its existing endpoint cursor
restoration on both normal and failure paths.

## Checks and evidence boundary

Native finite-A fixtures round-trip every identity scalar, layout/global index,
point, weight and complex element. They include fractional translation/glide,
both collinear spin channels, reversed communicator ordering and empty columns.
Malformed block counts, trial owners and broken output streams are rejected;
owned C/DMK remain exactly unchanged. Application and esolver compilation are
separate checks. Passing serialization tests alone does not certify material
projectors, force, Berry, current, long-time accuracy or speed.

Material comparison should reconstruct full matrices with exact one-owner
coverage, align state identity/A/weights/k order, compare occupied S-projectors
instead of phase-sensitive individual bands, and independently close
WFC→DMK and native EDMK against endpoint H/S. Keep raw force and shared
SCF/grid/time errors separate from the full/reduced symmetry error.
