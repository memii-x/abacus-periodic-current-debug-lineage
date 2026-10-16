# RT sewing phase timing

Set `td_sewing_timing true` on either an existing `td_kpoint_symmetry` path or
the `td_fixed_sewing_frame` full-BZ reference. The default is false. Output is
`OUT.<suffix>/td_sewing_timing.tsv`, written by the explicitly selected output
rank. This switch is independent of `td_sewing_diagnostics`; timing alone does
not open the large WFC/DMK/EDMK, SCC or overlap-kernel snapshots.

## What the records mean

`begin` is a flushed root progress marker emitted before each named phase. Its
zero duration is a placeholder. It is available before `GE1`, so the last
marker helps locate a long first iteration. An unfinished phase has no `end`
record if its enclosing scope did not finish; this alone cannot identify a
slow non-root rank or prove a hang.

`end` rows contain wall-clock milliseconds measured locally with a monotonic
clock and reduced by maximum over the AO matrix communicator. Phase boundaries
do not add MPI barriers or reductions. Each completed scope reduces all its
durations in one batch and collectively checks output failure. No destructor
performs a collective, including during an exception.

Scopes and phase boundaries follow actual source calls:

| Scope | Main phases |
| --- | --- |
| `hamilt2rho` | Common-phase/endpoint setup; initial eigensolve or RT propagation; density pipeline; postprocessing/energy |
| `density` | `dmk_from_psi`; DMR pipeline; `dm2rho` |
| `scf_finish` | Base SCF mixing, potential update and iteration output |
| `trial` | Geometry/phase map; sewing cache; finite-A snapshot; DMK restoration; DMR refresh/import |
| `accepted` | Geometry; sewing cache; representative coefficient packing; finite-A snapshot; DMK/WFC restoration; full Psi copy; DMR refresh; endpoint fold; publication/retirement; optional operator audit |

Full-k identity trials use `identity_dmr_direct`, with no dense sewing GEMM.
Accepted full-k identities use `identity_state_copy`, followed by the same full
Psi, DMR and endpoint consumer preparation. This still costs memory and time.
The profiler does not remove those owners or change their source-version gates.

The same bypass applies when `td_kpoint_symmetry=true` selects only the identity
and the resulting map is exactly the full ordered mesh. Recognition validates
the operation, point coordinates, member/representative/restoration indices,
singleton stars and positive weights; `nrep == nfull` alone is insufficient.
The identity-only reducer preserves the original mesh order explicitly, so a
generic representative reorder cannot disable this safe bypass; it also emits
one singleton identity star per point for the distributed map validator.
The symmetry switch remains enabled: field/geometry validation, supported
consumer guards and accepted-state source/version contracts are retained.
This is not a fallback to the legacy propagation frame. A nonidentity or
reordered map continues through the existing restoration path.

Field selection currently preserves each configured Cartesian field-card axis
by grouping cards with the same waveform type and exact shape parameters. Cards
in one group may have different amplitudes; their amplitude-weighted Cartesian
vector becomes one synthetic direction. Different shape parameters remain
separate constraints, and zero-amplitude groups are ignored. This avoids
constraining a trajectory with independent axes when the actual time-dependent
field is a single fixed direction. An identity-only case measures bypass
overhead, not k-point speedup.

`nrep`/`nfull` are spin-free counts; `channels` gives the collinear spin channels.
`source_version` and `sewing_generation` identify trial/accepted restoration
sources. The enclosing solver/density scopes leave these fields zero because
they may contain several distinct sources. An unchanged sewing generation
across restore calls can be used alongside `sewing_cache` time to identify
reuse; it is not a cache-hit counter for every nested call.

Dense GEMM counts are estimates for successful restoration phases only:

$$
N_{\rm DM\ GEMM}=2N_{\rm channels}N_{\rm full},\qquad
N_{\rm WFC\ GEMM}=N_{\rm channels}N_{\rm full}.
$$

Trial states omit WFC restoration. Identity full-BZ states have zero sewing
GEMMs. These counts do not include eigensolve, propagation, orthonormalization,
EDMK, current or audit matrix products. All other phases and `total` carry zero
counts to prevent double counting. The current reduced path still rotates even
the identity members of a nontrivial star map, so those members are included.

The maximum of each phase can come from a different rank. Phase maxima need
not sum to the maximum total. Parent scopes include nested scopes, and totals
include local diagnostic logging overhead. Do not sum all scopes into a runtime
or treat these diagnostic runs as clean benchmarks. Existing standard ABACUS
timers remain available for deeper eigensolver, GEMM and consumer attribution.

## Minimal queue-constrained use

Use a previously authorized matched full/reduced case with the same physical
inputs and layout. Timing can localize a first-iteration stall without a long
trajectory. Inspect `initial_eigensolve`, `sewing_cache`, `finite_a_snapshot`,
`restore_dm`, `dmr_refresh_import` and the accepted-state phases before choosing
another code change. Scientific reruns/submissions remain separately authorized.

For eventual clean performance comparisons, switch both timing and matrix
audits off after a diagnostic case establishes the bottleneck. Compare matched
settings and preserve source, binary, INPUT and runtime identity. A reduction
in GEMM count or allocation cost alone does not establish material speedup.

Local tests cover disabled output with an invalid layout, progress visible
before completion, a slow non-writer rank's MPI maximum, an explicitly selected
non-root writer, and collective output-failure handling. They do not exercise
a material trajectory or establish a numerical performance gain.

Header dependencies are limited to the profiler's owned monotonic time points,
sample vector, strings and size types; the output stream and matrix layout use
forward declarations. No global configuration is read by the RT profiler.
Generated parameter documentation is refreshed from the C++ registry, also
bringing the already-existing `td_scf_thr` and fixed-frame Berry descriptions
into sync without further changing their parser or runtime behavior.
