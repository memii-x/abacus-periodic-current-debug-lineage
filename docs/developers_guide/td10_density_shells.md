# Charge-density shells in real-time LCAO propagation

The charge grid stores the integer reciprocal vector and its metric value
`gg = f · (GGT f)`. The default plane-wave table groups nearby squared
lengths on each local rank. The mean of such a group can change when a
different FFT decomposition places a close pair on separate ranks. This
affects the radial factors of local potentials, atomic charge, and forces.

For LCAO TDDFT, `pw::density_shells` selects `ShellGrouping::Exact` on the
ordinary charge basis, its optional dense companion and their cell updates.
Only identical computed squared lengths share a radial entry, retaining the
original key. The G vectors, cutoff, FFT dimensions, radial integration,
SCF stopping rule and force convention stay the same. The no-argument
`collect_uniqgg()` and other solvers retain their existing averaging.
There is no additional MPI collective. The local table can grow when the
lattice splits almost degenerate shells. This can cost more setup time.

The change can shift old trajectories slightly even when the rank layout is
unchanged. It does not recover a trajectory as if its older input states
had also used exact grouping. For strict continuity keep the original
program or start a fresh comparison using both the same seed and the same
shell policy. A saved map of reciprocal vectors remains indexed by G.
Native block-distributed SOC endpoint matrices still require their original
process layout.

## Regression

`PWBasisTEST.ExactShellsKeepSmallSplittings` places two close reciprocal
vectors on one rank, verifies exact reconstruction for every stored vector
and checks that the default policy can be restored. Compare split and
continuous trajectories from one saved state, including the force on the
restart frame. A second control keeps the physical mesh and process count
fixed while varying tile depth. Compare the potential and charge-derived
terms separately from the nonlocal projectors. Test a nearly degenerate
strained cell and an ordinary cell with equivalent symmetry stars. Assess
the maximum and RMS force differences, the total current, each k component
when requested and the final band occupations.
