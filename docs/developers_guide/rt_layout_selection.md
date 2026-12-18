# Selection of fixed-frame propagation and spatial work

The input and validated k-star map determine the representation. MPI ranks
agree on the execution path before exchanging orbitals. The automatic
fixed-frame candidate requires a frozen scalar PBE system with fixed
occupations and the existing layout, solver and observable checks. An
identity map retains the full mesh. Nontrivial stars return trial columns
at each iteration. The density owner can publish the trial DMK before
restoration, or the host can form it from those columns. The physical
weight enters the DMK once and sewing accounts for the star size.
ABACUS_RT_DMK=off retains the host construction. Explicit selection of
sewing and retention takes precedence over automatic batching and reuse.
Fixed-frame propagation keeps the interval cache disabled. Restart keeps
the saved representation and existing native checks.

The spatial planner operates later on the actual orbital support of a
geometry. For eligible ordinary scalar runs it can now propose two or
eight integration boxes in addition to the original four. Keep the FFT
decomposition and shared integration map for density, local potential and
force. Retain a new automatic two- or eight-way cut only if peak estimated
pair work falls by at least 15 percent. This is a heuristic margin for
redistribution, not a timing guarantee. Explicit split keeps the original
search. Reconsider on geometry setup, never inside an electronic iteration.
