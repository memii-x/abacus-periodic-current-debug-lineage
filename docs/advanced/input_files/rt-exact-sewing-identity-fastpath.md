# Exact sewing identity restoration

The spatial-unitary full-order DMK and WFC restoration interfaces retain their
existing validation and routing. For each consumed member matrix, the new fast
path compares every distributed entry to the global identity **exactly**. It
uses global row/column indices; local blocks may be rectangular or empty. A
single batched `MPI_MAX` over all members makes every rank take the same branch.
The operation id, representative index, equality of k points, and geometry
precision are not identity criteria. Nonidentity finite-A or reciprocal-wrap
phases retain the existing dense transformation.

For $M=I$, the stored convention $Q_{full}=M^T Q_{rep} M^*/n_{star}$ reduces to
copy and one real scale. Coefficients $C_{full}=M^\dagger C_{rep}$ are copied
without star weighting. Spin channels remain independent. This is not a cache
of physical DMK, WFC, or SCF trial results.

Finite-A snapshot dressing is $D M D^\dagger$ with pure diagonal phase $D$.
The implementation leaves diagonal entries and exact zeros untouched: equal
row and column phases cancel analytically. This avoids an unnecessary
floating-point norm product which can change a diagonal one by roundoff and
prevent exact identity recognition. General nonzero off-diagonal entries keep
the existing complex phase multiplication. No approximate identity threshold
is introduced; this changes floating-point rounding only.

AO construction also evaluates $R(I)=I$ analytically for an exact identity
spatial rotation in the supported scalar/collinear sectors. This avoids
roundoff in the complex-to-real spherical-harmonic basis conversion for p/d
and higher angular momenta. The actual atom mapping and return-lattice phase
are still applied: a pure translation with identity spatial rotation is not
assumed to be an identity sewing matrix. The same exact consumed-matrix test
remains the final criterion; no operation number or tolerance is substituted.

Each restoration API has an explicit final `RestorationWorkCounts&` overload.
The original signature forwards to it and discards the counts. Counts reset per
call and include all spin channels: `identity_copy_members` counts executed copy
members, and `dense_members` counts executed dense members. Dense DM members
perform two GEMMs each; dense WFC members perform one. Validation failures do
not return a successful workload. No mutable last-call or global counters are
added. Callers that log timings can publish these counts alongside the elapsed
time rather than estimating work from the number of full k points.

No INPUT parameter or scientific protocol changes.

## Full-BZ accepted-state ownership

The full-BZ identity route already bypasses sewing construction and dense
restoration. Its accepted-state capture now transfers the temporary packed
coefficient vectors into the owning `UnitaryFullState`. Previously this pack
was deep-copied and immediately discarded. Lvalue callers retain copy semantics.
The live propagation Psi and DMK, accepted snapshot, contiguous consumer Psi,
DMR workspace and endpoint Hamiltonian remain separate owners. No borrowed
pointer, last-trial cache or lifetime dependence is added. This removes one
full WFC copy per accepted endpoint; it does not bypass the endpoint consumers.

`UnitaryFullState` also carries the number of executed DM/WFC restoration GEMMs
as read-only diagnostic metadata. `SewingTiming` corrects the active phase after
restoration: begin progress rows retain the pre-call estimate, while end rows
report the executed count in the existing `*_gemm_calls_est` columns. Zero is
retained for identity full-BZ. No extra timing collective or serialized physical
state is introduced.

## Verification entry points

The existing `MODULE_CELL_SYMMETRY_rotation_k` target includes new focused
regressions for swapped operation ids, complex weighted DMK, independent spin
channels, rectangular/empty WFC blocks, exact finite-A identity preservation,
and a $10^{-16}$ off-diagonal on one owner forcing every MPI rank into the dense
path. Existing glide, reciprocal-wrap, affine-composition, validation and
snapshot tests remain active. Run the target with 1, 2, 4 ranks; 8 ranks also
exercises truly empty square-matrix blocks in the two-AO fixture.

Two production-geometry p/d fixtures additionally require an exactly unit
identity AO matrix, rather than only near-equality. Before the analytic
angular-identity construction both fail this requirement due to $C^\dagger C$
roundoff; their ordinary Fourier/eigenproblem checks had passed. Keeping
this regression prevents a synthetic-only fast path that misses real bases.

An opt-in disabled test benchmarks only synthetic restoration kernels:

```bash
OMP_NUM_THREADS=1 mpirun -np 2 ./MODULE_CELL_SYMMETRY_rotation_k \
  --gtest_also_run_disabled_tests \
  --gtest_filter='*DISABLED_SyntheticIdentityKernelBenchmark'
```

Defaults use 436 AOs, 112 bands, 84 representatives and 140 full members: 84
exact identity copies plus 56 dense members. The comparison multiplies every
sewing matrix by $i$ to force all 140 members through the dense path. DMK is
unchanged; WFCs are compared after the known global phase is aligned. Numerical
equivalence is checked before timing the repeated comparison. Both cases run
through the same public validation and routing interfaces. Override sizes with
`ABACUS_RESTORE_BENCH_BASIS`, `_BANDS`, `_REPS`, `_EXTRA`, and `_REPEATS`; extra
members must not exceed representatives. Timings use the maximum rank elapsed
time. Default repetitions are two, and the test is excluded from normal runs.

This benchmark isolates dense-versus-copy restoration. It is not an old/new
production binary comparison or a material-level propagation speedup claim.
Scientific acceptance still requires same-input comparisons of an explicitly
identified binary after compilation.

## Local engineering evidence (2026-10-20)

Release MPI/LCAO/ELPA build with GCC 11 and OpenBLAS, one BLAS/OpenMP thread per
rank. The 436-AO/112-band synthetic comparison uses 84 identity-copy members
and 56 dense members, against 140 dense members after multiplication by $i$.
Three timed repeats per route, maximum rank wall time averaged over repeats:

| MPI ranks | All dense (s) | Exact-copy route (s) | Kernel ratio | Maximum aligned error |
|---|---:|---:|---:|---:|
| 2 | 3.51137 | 1.50439 | 2.33408 | 0 |
| 4 | 2.07446 | 0.880025 | 2.35728 | 0 |

These are isolated restoration measurements on WSL, not the Intel/MKL server
or material trajectory timing. Ordinary CTest covers symmetry restoration,
DMR/endpoint consumers and timing (four registrations). Complete symmetry
(21 tests) and DMR/endpoint (48 tests) suites also pass with 2 and 4 MPI ranks.
Eight-rank targeted coverage passes five symmetry and four full-BZ ownership
tests, including empty AO blocks. OpenMPI requires `--use-hwthread-cpus` for
that eight-rank check on this host; no oversubscription is used.

The existing running job 728228 keeps its original binary. This optimization
does not replace that binary or change its submitted scientific protocol.
