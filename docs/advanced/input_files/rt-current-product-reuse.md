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
