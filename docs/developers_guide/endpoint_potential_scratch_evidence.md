# Endpoint potential scratch evidence boundary

The three added `GintCommonTest` cases exercise production `HContainer<double>`
and `ModuleGint::hr_gint_to_hR`, using the existing two-atom serial layout fixture
(two atom pairs, only R=0, and a null Parallel_Orbitals pointer).
The fixture supplies matrix increments directly; it has no numerical orbitals,
mesh, or grid-potential integration. No production call site or INPUT changes.

- `ZeroShapeCloneDoesNotAliasGenerator` checks independently owned zero storage
  from `HContainer(generator, nullptr)` and explicit `add(generator)` for a
  value snapshot. Scratch mutation leaves the generator unchanged.
- `TransferDeltaIsAdditiveAndLeavesGeneratorUntouched` checks the actual serial
  transfer adds the supplied increment, preserves its input, and leaves the
  separate generator unchanged. Repeated transfer adds twice; it does not reset.
- `IndependentSpinDeltaContainers` checks distinct channel buffers and transfers,
  including a repeated up-channel transfer that leaves the down channel intact.
  This is storage/transfer evidence, not a spin-polarized integration test.

The existing `MODULE_LCAO_gint_common_test` target already compiles production
`gint_common.cpp` and HContainer sources. Its CMake configuration disables MPI
and CUDA. The unrelated UnitCell/Atom fixture stubs do not replace either
tested implementation. Run with `OMP_NUM_THREADS=1`; compilation and execution
are separate verification steps and must be recorded before claiming a pass.

This evidence does **not** establish `cal_gint_vl` grid projection linearity,
MPI transfer, multi-pool layouts, GPU/fp32 behavior, physical nspin=2 response,
SCF acceptance, or a complete freshly rebuilt endpoint Hamiltonian. It does not
test A-state phase or symmetry covariance. The candidate same-endpoint mismatch
remains an SCF construction-stage hypothesis, not a demonstrated instability bug.

A future runtime diagnostic must consume the accepted `vnew` before another
`get_vnew`, validate the installed Gint grid mapping, create a zero scratch per
spin, and invoke the collective projection on every participating rank. It must
report the local-potential increment separately from generator and accepted
history, without refreshing the live Hamiltonian. MGGA/HSE and other nonlocal
increments require separate scope checks before calling it a full endpoint H.
