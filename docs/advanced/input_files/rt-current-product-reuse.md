# Per-k current product reuse

The MPI commutator-current kernel previously recomputed $H(k)S(k)^{-1}$ for
each Cartesian component. Compute it once per k/spin after the overlap inverse,
then consume it in all three components. This removes two distributed GEMMs
per k/spin/sample. All remaining matrix associations and descriptors are
unchanged; this is local product reuse, not a cache across field/source updates.

The change applies equally to full/reduced and ordinary users of this kernel.
No historical branch is merged and no wavefunction-copy candidate is adopted.
No INPUT/default changes. The noncommuting dense-oracle fixture now supplies
three nonzero Cartesian position matrices (scales 1,-0.5,2), checking both AO
velocity matrices and weighted band-current contractions for every component.
The old zero y/z references change because the fixture now has nonzero y/z
operators; tolerance remains 2e-13. Native current tests pass at MPI1 and MPI2.
Physical equivalence and wall-time benefit require matched material A/B runs.

## Trial-weight validation and borrowed per-k DMK

The streamed trial-density validator now retains the last rank-consistent
weight values within one solver/communicator lifetime. Each call still validates
frame metadata and checks for local weight changes. A collective scalar flag
sends every rank through full value validation whenever any rank changes its
weights. Unchanged weights require no temporary min/max arrays or full-weight
collectives. Resetting the solver destroys this cache; it is not an accepted
endpoint cache and cannot authorize a stale time layer.

The accepted-density per-k current writer uses a DMR-only workspace and borrows
const DMK blocks for each fold. It neither allocates nor copies an owning
full-grid DMK buffer. The existing real/SOC folding helpers receive the source
blocks explicitly, keeping the phase and spin contraction formulas unchanged.
No borrowed source pointer survives the call. Legacy wavefunction-based current
and owning-density callers keep their original behavior.

No INPUT/default changes, stress/HSE support-gate changes, or production-job
changes are included. Tests compare borrowed and owning folds at each k for
real/complex DMR and independent spin channels, including finite-A phases and
source immutability. Cache tests include unchanged/replaced weights, a changed
rank after a cache hit, recovery after rejection, and invalid source metadata.
These tests establish engineering equivalence, not a measured material-run
speedup.

Verification for this patch: the DMR, SOC magnetization roundtrip, and commutator
current CTest targets passed (3/3); the UnitaryDmrWorkspace/UnitaryCacheChain
selection passed with 4 MPI ranks (8/8). Solver and per-k writer translation
units passed compiler syntax checks using the configured MPI/LibRI flags.
Governance has no errors; its global-dependency warning concerns moving the
existing gauge selection into one local constant (net global references: zero).
No full ABACUS executable/material benchmark was rebuilt for this patch.
