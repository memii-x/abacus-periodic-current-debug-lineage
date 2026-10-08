# Static sewing and density-workspace lifecycle chain

The focused test is
`UnitaryCacheChain.StaticGeometrySurvivesFieldAndBlockChangesWhileDensityRefreshes`
in the existing `MODULE_ESTATE_dm_cal_DMR_test` target. Its source is
`source/source_lcao/module_rt/test/test_unitary_dmr_workspace.cpp`.

The chain under test is the production sequence
`cal_Ms_for_operations` → `restore_static_unitary_state` → independent Trial
and Accepted `UnitaryDmrWorkspace::refresh` → `DensityMatrix::import_dmr_values`.
No production API, INPUT behavior, propagation algorithm or solver caller is
changed. No sewing matrices are injected.

## Geometry and independent value oracle

The geometry is the existing rotation-k return-lattice fixture: one atom at
$(1/2,0,0)$, two s-zeta orbitals, and reflection in x. The atom-map builder is
called through its existing narrow friend seam. Production sewing gives the
return lattice $(-1,0,0)$ and the nonidentity complex $M=iI$ at representative
$k_x=1/4$; both are asserted explicitly.

The target reuses its existing UnitCell/Atom constructor and neighbor link
stubs. Geometry, orbital routing and native symmetry fields used by the sewing
cache are supplied explicitly. These stubs do not replace the production
atom-map, AO-sewing, static restoration, Fourier fold, workspace or import code.
Statistics retains ownership of the allocated atom index arrays.

Pool routing is spin-free: `para_k.kinfo` receives a local representative count
of 1, while the subsequent spin-inclusive DMK metadata retains nks/nkstot=2
and `ik2iktot={0,1}`. This matches production `K_Vectors::set`, which distributes
k points before `set_kup_and_kdw`. The fixture asserts that `nks_np` matches the
one representative star, checks both M0=I and mirror M=iI, and independently
checks every restored DMK member against representative Q/2 before DMR folding.

For this fixture the overall sewing phase cancels in stored density:
$M^TQ\overline M=Q$. Therefore this is a lifecycle-chain test, not a general
orbital-mixing or covariance proof. Both spin channels carry distinct existing
representative weights, and the coefficients supplied for Accepted are
consistent Cholesky factors of the changing representative density.

The DMR expected value is independent of workspace recomputation:

$$
Q_s(R)=f\,(0.25s)\,Q_{\mathrm{base}}
\cos(2\pi(1/4)R_x)\exp(iA_yR_y),\qquad s=1,2.
$$

The cosine is the native Fourier sum of the two full-star $Q/2$ members,
not an additional k/star normalization. Current A phase is included exactly
once. The nonzero translations $(2,1,0)$ and $(4,2,0)$ exercise a nontrivial
native k phase and different current A phases without cancellation to zero.

## Lifecycle assertions

Steps 0, 1, 16 and 17 simulate changing density sources and fields with fixed
geometry, operations, orbitals and distributed layout. The production sewing
builder is called at every frame, including both sides of the block boundary.
Its generation and complete cached matrix values must stay exactly unchanged.

At step 16 a new HContainer object with identical IJR shape replaces the old
one. Both workspace allocation generations must stay unchanged, while their
source versions, electronic steps, A identities and current DMR values refresh.
Before Accepted advances, a Trial refresh must leave the prior Accepted identity
and every local DMR value unchanged. Accepted refresh must likewise leave the
current Trial values unchanged. Every import preserves the representative DMK
exactly and is checked against the independent DMR oracle.

Finally the second translation changes with the same nnr. Each workspace must
rebuild allocation exactly once, while sewing generation and matrices remain
unchanged. Refreshing Trial for that new IJR must still leave Accepted's old
values intact until Accepted itself advances.

A final explicit component reset invalidates both workspace views and the
sewing cache. Both identities become unavailable; rebuilt sewing has the
expected advanced generation and identical matrices. Restoration rejects the
stale identity, then fresh-generation Trial/Accepted states recover the current
DMR and import values with exactly one new workspace allocation each.

## Verification boundary

The implementation handoff includes read-only interface review and
`git diff --check` only. No compilation, unit test, numerical calculation or
material run was executed by the implementation agent: the shared 12-CPU
budget was occupied by the two authorized material tasks. Root must reserve
resources and run this target, including desired MPI layouts, before reporting
test acceptance.

Root's initial candidate validation configured and built successfully but the
full target aborted in this new case: DMR oracle failures were followed by
`free(): invalid next size`. Its preserved evidence is
`analysis/symmetry-main-integration-20261007/unitary-cache-chain-unit-20261008-candidate/`
in the project workspace (`ctest.log`, `verification.json`). Read-only diagnosis
found a fixture contract violation: passing spin-inclusive count=2 to `kinfo`
made `nks_np=2`, whereas production `cal_Ms_impl` allocated its representative
k-vector buffer with `kstars.size()=1`; the gather then wrote past that buffer.
Numbers produced after this undefined behavior are not evidence of a
normalization error or a production bug. The authorized fixture correction
changes only routing initialization and adds stage-specific assertions; the
independent DMR oracle and 1e-12 tolerances remain unchanged. Corrected code has
not been compiled or run by the implementation agent.

This evidence concerns a production-component chain with a controlled static
geometry fixture. It does not certify the entire solver's caller sequence,
moving ions, restart, general angular-momentum mixing or physical accuracy.
This component reset/recovery is not a solver reinitialization or restart test.
