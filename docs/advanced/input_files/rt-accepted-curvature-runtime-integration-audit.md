# Accepted-curvature runtime integration boundary

This is an exploratory integration audit for the isolated compensation
develop branch.  It records the current call boundary; it does not change the
stable propagation path.

## What is currently wired

`module_rt::Evolve_elec::solve_psi` calls `phm->updateHk(ik)`, then passes the
current Hamiltonian through `evolve_psi`/`evolve_psi_tensor`.  The propagator
consumes the current and previous `H/S` arrays (`Htmp`, `Stmp`, `H_laststep`,
`S_laststep`).  The optional `EndpointMatrices` pair is consulted only after
the CN/ETRS/Taylor propagation, for occupied-band orthonormalization and band
energy evaluation.  It is therefore not a propagation-generator correction.

`RealSpaceHSHistory` owns one accepted real-space H/S snapshot and can refold
that snapshot for observable consumers.  It is not a three-node derivative
provider and does not expose SCF closure/error evidence.  The new
`AcceptedCurvatureHistory` and `accepted_curvature_time_folding` APIs are
registered in the module build and exercised by standalone/native tests, but
`rg` finds no production caller from `evolve_elec`, `evolve_psi`, `Propagator`,
or the SCF endpoint code.

## Required production handoff

The future caller must be placed after a physically converged SCF endpoint and
before the propagation generator is finalized.  For each fixed-geometry/time
frame it must:

1. append exactly three accepted H(R) spin snapshots plus S(R), carrying the
   electronic step, source version, frame/layout identity, absolute time and
   dt; a current trial must remain separate and must not be promoted early;
2. provide measured H-closure and derivative/noise bounds, not just a boolean
   SCF flag, and pass the explicit L2/noise budgets;
3. fold H and S with the same k/A/E/E-dot phase convention, construct the
   moving metric root and physical generator, and obtain the common-phase
   quadratic stage coefficient;
4. inject that coefficient into the same coefficient-space CN map that will
   propagate the selected occupied states, then run the existing endpoint
   orthonormalization only as a separate invariant/diagnostic step;
5. keep spin, k-point, MPI layout, and real/complex HContainer ownership
   collective and source-tagged.  A post-hoc `EndpointMatrices` replacement is
   insufficient because it does not alter the already constructed propagator.

The isolated synthetic scalar and dense two-state tests prove the mathematical
bridge and its fail-closed evidence gates only.  They do not prove this
handoff, SCF self-consistency, fractional-occupation semantics, MPI coverage,
GPU coverage, or material accuracy.  Any runtime wiring must therefore add a
separate production caller test and preserve a compensation-off path with
bitwise-identical source/propagator inputs before scientific runs are allowed.
