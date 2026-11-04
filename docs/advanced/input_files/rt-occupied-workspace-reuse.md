# Occupied orthonormalization workspace reuse

This is an allocation/query optimization of the existing CPU RT kernel, not a
new propagator or orthonormalization rule. It applies to ordinary full-k and
fixed-frame full/reduced propagation when occupied orthonormalization is used.
There is no new INPUT switch, occupation threshold or default change.

## Mathematical boundary

For positive fixed occupations $F$ and $G=C^\dagger S C$, the kernel still solves
the occupation-weighted minimum-displacement repair. If
$G^{1/2}F=U\Sigma V^\dagger$, its output is

$$
Q=C G^{-1/2}UV^\dagger.
$$

Equal occupations retain the existing ordinary Lowdin fast path. The selection
of all strictly positive occupations, frozen density weights, eigenvalue floor,
ScaLAPACK eigensystem/SVD, operation order and failure guards are unchanged.
The repair is not claimed to preserve the uncorrected density matrix exactly.
No inverse occupation or inverse singular value is introduced.

## Ownership and reuse

`Evolve_elec::solve_psi` owns one `OccupiedLowdinWorkspace` on the stack for a
single invocation. `OccupiedOrthSettings` explicitly borrows it through the
per-k CPU calls, including selected-column recursion and optional repaired-Gram
diagnostics. Its storage is opaque and has no solver, field or accepted-state
dependency. Tensor/GPU normalization remains unchanged.
The current CPU k loop is sequential. Concurrent tasks must own independent
workspaces; this object is not a shared global or a thread-safe factor cache.

The storage reuses vector capacity for Gram/occupied matrices, eigenvectors,
weighted-SVD matrices and LAPACK work arrays. Every active range, padding and
empty-block sentinel is reinitialized before use, just as on the cold path.
Neither matrix factorizations nor coefficient/occupation results are cached.
Changing S, C, weights or time therefore still recomputes the complete repair.

Only the last successful workspace-size query for each of PZHEEVD and PZGESVD
is cached. The key contains all nine ScaLAPACK descriptor fields, BLACS grid
dimensions and local BLACS coordinates. Dimensions, blocking, source ranks,
leading dimension or context changes cause a miss. There is no growing map of
k-point states; memory is bounded by the largest scratch capacities seen in
this invocation. All scratch is destroyed before the next SCF invocation.

One BLACS-grid maximum over two missing-query flags makes every rank agree on
collective query execution, including a cold workspace on just one rank. Cold
queries retain the global maximum of required work sizes and their error
checks. Actual eigensystem/SVD checks still execute on every repaired trial.
No assumption equates MPI world rank with a BLACS coordinate.

Legacy overloads retain a cold per-call workspace. This permits direct cold/
warm comparisons without a runtime mode or mutable global cache.

## Engineering verification and limits

`test_occupied_lowdin_parallel.cpp` checks changing metrics, coefficients,
weights and selected counts, noncontiguous columns, different coefficient
blocking, empty local blocks, equal weights, tiny positive tails through
$10^{-300}$, rejected inputs and a rank-local cold cache. Reversed row/column/
square BLACS grids are exercised with 1/2/4 MPI. Warm successful repairs match
the cold kernel, while diagnostics and failures do not mutate coefficients.
`test_evolve_selected.cpp` also compares cold/warm fixed-frame CN outputs and
energies with equal and unequal weights.

A new synthetic nontrivial 2-by-2 fixture exposes PZGESVD INFO=N+1 on the local
four-rank library. Compiling the exact pre-optimization 6ae78be9 translation
unit with exported-symbol aliases independently reproduces this rejection.
The regression checks matching rejection without partial writeback; it does
not accept that input or claim to repair the underlying library limitation.
Existing successful extreme-tail fixtures remain mandatory. See the official
[PZGESVD return-code contract](https://www.netlib.org/scalapack/explore-html/dd/d2b/pzgesvd_8f_source.html).

Local controlled timing compares the frozen translation unit against the warm
kernel in the same executable/library, with single-threaded BLAS and interleaved
old/new/new/old batches. It measures the occupied orthonormalization kernel,
not SVD alone, a propagation step or application speedup. Independent weighted
DMK, endpoint Gram and electron-count checks accompany the timing. Actual
material J/P/F, ramp/long-time, HSE and 125 Intel runtime acceptance remain
separate gates; no scientific run is authorized by these engineering tests.
