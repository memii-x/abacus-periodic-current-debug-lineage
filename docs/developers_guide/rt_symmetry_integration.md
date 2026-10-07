# Symmetry develop integration

Long-lived branch: `codex/develop-symmetry`, based on published main
`78b23de9a094ed51452ffdfe8eb376f93bf59d05`.
The legacy `feature/rt-field-symmetry-response-pbe` checkout and its dirty
changes remain untouched; do not merge its full history over the official-first baseline.

Current orientation warning: the historical $C_{full}=M^T C$ interpretation
below is superseded by the production geometry/Fourier eigenproblem regression
at the end of this document. Its old internal-consistency passes are not
physical sewing covariance evidence. Current restricted restoration uses
$C_{full}=M^\dagger C$ and $Q_{full}=M^T Q\overline M/m$.

## Scope and promotion

Port existing conservative spatial-unitary field-preserving subgroup selection,
the DMK/DMR restoration service, static sewing caches and guarded restoration
optimizations by function. Keep the default full-k path unchanged. Preserve
existing unsupported-path guards; do not infer force/Berry/HSE/multi-MPI support
from current-only legacy comparisons. Complete time-dependent sewing and WFC
forensic consumers are not the first production migration.

Selected, verified commits may be merged into main without deleting this branch.
Further symmetry research remains on this branch. A merge requires fresh build,
focused tests, default-off regressions, supported-path comparisons and separate
end-to-end timing evidence. Historical speedups are context, not new-version certification.

## Incremental sequence

1. Standalone field/center-sewing selection kernel with skew-cell tests.
2. Input and k-star selection adapted to current cell/symmetry interfaces.
3. DMK/DMR restoration and explicit static-cache identity/lifecycle.
4. Guarded canonical-monomial/sparse restoration optimizations.
5. Supported-path and default-off validation before selective main promotion.

Current integration: step 1 and the standalone final-star mapping kernel are
added; subgroup solver/INPUT callers are not connected. Independent eigenvalue
output buffering is connected to the existing production output functions.
The historical selector assumes unitary input operations and identity at index 0.
Before caller integration, verify current operation ordering and operation-table
conventions; index 0 cannot be assumed identity without this caller contract.
The kernel tests do not establish subgroup closure or full physical equivalence.

No new scientific run or remote action is implied by branch initialization.

## Step 1 checks (2026-10-07)

The standalone C++11 kernel and six GTests compile with GNU g++, system gtest,
and `source_base/matrix3.cpp`; all six tests pass. The standalone link uses
`-ffunction-sections -Wl,--gc-sections` to discard the unused Matrix3::to_matrix
conversion (a first direct link without section GC lacked its matrix dependency).
The production symmetry object and focused test target have explicit CMake entries.
Full application/CMake-target builds have not yet been run for this new worktree;
this result establishes only the isolated kernel test, not solver integration.
Evidence outside the source tree: `analysis/symmetry-main-integration-20261007/field-test.xml`.
Header governance: Matrix3/Vector3 use forward declarations; `<vector>` is
required for the explicit std::vector API and is the remaining expected warning.

## Stable IO migration

Replace per-line `std::endl` with newline characters in `write_eig_iter` and
`write_eig_file`. Flush the live running-log stream once at function completion;
file close still flushes file output. Retain existing band-world gathering,
MPI communication, pool order, numbers, formatting, truncation and append rules.
This is an IO gain, not a k-point reduction speedup. No INPUT changes are made;
therefore generated parameter documentation does not need regeneration.

Tests add complete file/log golden bytes and a stream sync counter. Shared
fixture setup avoids repeated global configuration. Production log access is
localized through one ostream reference; remaining existing globals represent
unchanged launcher/pool infrastructure, not new cross-layer control. Governance
global-reference budget is non-increasing.

## Restoration-interface boundary

The new baseline separates LibRI-free `Symmetry_rotation_k` from real-space RI
restoration. Its `cal_Ms`/`restore_dm` also construct/average little-group rotations
of the full crystal group. Those static averages cannot be reused blindly for
the field-preserving RT subgroup: they can project out field-induced response.
The RT adapter must pass the permitted operations explicitly and preserve
representative/star weights, without reverting the official class separation.

The migrated `build_static_star_map` kernel retains original operation ids,
rebuilds after final representative selection, prioritizes identity, counts every
full-mesh member, rejects invalid/unmatched/empty stars without partial output
writeback, and checks operation 0 is identity. It is preparation for, not proof
of, the future solver/restoration caller. No full-crystal little-group average,
antiunitary operation or forensic WFC consumer is enabled by this kernel.

## Fresh migration checks (2026-10-07)

Separate Release PBE build `/tmp/develop-symmetry-basic-20261007`, GNU11.4,
MPI/OpenMP enabled, ELPA/LibRI/LibXC disabled. Full `abacus_basic_para` and both
focused CMake targets build successfully; final incremental rebuild includes
the final-star kernel and consolidated test fixture. CTest 2/2 passes: field
selection/star mapping has 9 GTests; eigenvalue output has 3 GTests. The log
golden/one-flush test also passes at 2 and 4 MPI ranks (KPAR=1, OMP/BLAS=1).
The file golden and truncate/append fixture are single-rank file tests; do not
claim they test concurrent filesystem readers, every KPAR/bndpar/alllog layout,
or HSE. No timing speedup or material-response acceptance is asserted.

Source checks: diff check passes; remaining governance warnings are documented
header/global dependencies with a non-increasing reference budget. No new
direct MPI routine, global INPUT control or output parameter is added.
Verification commands, exit codes and persistent logs:
`analysis/symmetry-main-integration-20261007/verification.json`.

Main is not changed by this migration. The active DZP trajectory still uses
its frozen main binary. Next step is the explicit permitted-operation adapter
and sHG DMK/DMR restoration; do not enable a reduced solver before that path,
its occupation/star weights and consumer guards are complete and validated.

## Explicit restricted sewing interface (2026-10-07)

`Symmetry_rotation_k::cal_Ms_for_operations` accepts the original unitary
operation ids explicitly. It rejects unsupported nspin=4, empty/duplicate/out-of-
range subsets, missing id 0, excluded star members and antiunitary ids before
modifying cached rotations. The common construction filters little-group
operations by this subset, preserving the existing four-argument `cal_Ms`
full-crystal route. The call-local subset pointer is not stored workflow state.
The shared whole-function timer now uses `cal_Ms_impl` as its label.
The restricted route refreshes inverse-operation metadata on construction.

The RT caller must still validate physical identity, subgroup closure/inverses,
field/center projection, mesh compatibility and rank-consistent metadata before
calling this API; rank-local exceptions are not a collective validation service.
The restricted interface is not yet called by the RT solver. Static rotation
cache keys and accepted/trial-state full WFC/DMK/DMR views remain to implement.
No new INPUT behavior is enabled, so parameter documentation is unchanged.

Fresh full PBE build and CTest 3/3 pass (field helper 12 GTests; rotation-k
restoration 6 GTests; existing SOC density tests). The new LibRI-free test ports
the existing RI rotation density oracle and directly calls production
`restore_dm` on synthetic complex distributed matrices. All six tests also pass
at 2 and 4 MPI ranks, OMP/BLAS=1, KPAR=1. Tests cover original full little-group
average, star weight, independent collinear spins, existing spinor restoration,
identity-only subgroup retaining response blocks and rejected-entry cache
preservation. Rotation matrices are injected: these tests do not validate real
geometry `cal_Ms` construction or material observables. The test initially failed
in shared MPI finalization after all assertions passed; its isolated fixture now
initializes unowned pool/grid communicators to MPI_COMM_NULL. No production MPI
finalizer or communication semantics were changed.

Persistent checks: `analysis/symmetry-main-integration-20261007/restricted-sewing/`.
No material rerun, remote job change or main promotion occurs in this stage.

## Unitary MP reduction primitive

`K_Vectors::reduce_by_unitary_operations` is the explicit root-local stage for
the future RT setup route, before pool distribution or spin expansion. It uses
only permitted original reciprocal-operation ids; it never appends time reversal.
It validates physical identity, matrix-subgroup closure/inverses, uniform positive
weights, finite coordinates and operation membership in the offset MP grid.
Mesh membership is O(nk * nops), not pairwise full-point lookup. Affine space-group
translations, atomic-center/field projection and geometry sewing remain the RT
selection/adapter's responsibility; matrix closure alone does not prove these.

The scratch reduction retains the existing max-norm representative selection and
rebuilds stars after final representatives. Rejection leaves the original grid
and output map unchanged. The value map preserves original full-mesh order,
coordinates/weights, final representative coordinates, representative index,
original operation id, star size and full-index-to-packed-restoration index.
This last index is necessary because production `restore_dm` emits representative
then operation-map order, not the original full MP order. Density and WFC consumers
must use the explicit mapping, never assume those orders coincide.

Scope is MP nspin=1/2. Listed/line grids, unequal weights and nspin=4 are rejected
by this primitive. Existing `set`/`reduce_by_symmetry` is untouched and no INPUT
parameter is enabled. The production setup wrapper, rank-consistent map broadcast,
weight normalization and restoration consumers are the next integration step.

Fresh full PBE build passes. CTest 3/3 passes (field, distributed restoration,
klist); the complete klist executable reports 39/39 GTests including five new
unitary-map tests. New tests verify original full order and original operation
ids, reconstructed uniform weights, the packed-to-original permutation, no
implicit TR in identity-only mode, incompatible-offset rejection without partial
mutation, unequal-weight/spinor rejection and physical identity/closure checks.
Existing 34 klist tests pass unchanged. Source governance and diff checks pass.
Evidence: `analysis/symmetry-main-integration-20261007/unitary-kmesh/`.

## Direct full-order RT DMK restoration

`restore_unitary_dm_full_order` directly calls the distributed AO rotation for
each original full-mesh member, returns spin-major full-k order and divides the
already occupation-weighted representative DMK by star size once. It deliberately
does not call the legacy `restore_dm` little-group projector: a separate projection
would alter the representative density and need not match restored WFC density.
Static sewing covariance must be established by the RT selector/initial state;
this reconstruction does not impose it by averaging after propagation.

The first adapter is KPAR=1, nspin=1/2. Before GEMM it checks map sizes, unique
packed indices, original star membership/coordinates, cached local rotation block
sizes and local representative DMK sizes. BLACS-communicator reductions reject a
rank-local invalid state collectively, compare dimensions, global matrix sizes
and block sizes, then compare representative/operation/star-size routing exactly.
No new direct MPI routine or global parameter dependency is introduced. Every
call rebuilds physical DMK from the passed trial/accepted density: there is no
physical-value cache. It does not yet establish a structural sewing cache key,
restore WFC/EDMK or connect the RT/current/force solver consumers. Distribution
of setup metadata, time-dependent phase and endpoint ownership remain open.

Synthetic two-AO complex tests compare direct output to an independent dense
product, preserve off-diagonal response despite a nontrivial injected little
group, reverse packed/full ordering, check independent spins and changed trial
density, and collectively reject a bad matrix on only rank 0 or locally valid
but rank-inconsistent routing. These test the production reconstruction function,
not actual geometry sewing, field covariance or material response.

## Distributed full-order WFC reference

`restore_unitary_wfc_full_order` implements $C_k=M_{g,k}^T C_r$ using
ScaLAPACK rectangular GEMM on AO-row/band-column coefficients, preserving
original full-k order within each spin channel. Coefficients are not multiplied
by star weights; the frozen occupations must be divided by star size in the
consumer's full-mesh weight view. The DMK and WFC entry points now share one
collective map/block validator. WFC checks the square-AO and rectangular layouts
have the same BLACS context, block sizes and source-process indices and checks
global band count consistently before distributed arithmetic.

Temporary padding provides a valid pointer when a rank owns zero coefficient
elements, then is removed from the returned block. There is no per-step result
cache or occupation refilling. The API uses explicit Parallel_2D views rather
than reading ParaV or INPUT globals. Its rectangular layout must be constructed
by the RT adapter from the existing coefficient descriptor; it is not a replacement
for Psi's layout contract. Phase/covariance and endpoint-A ownership remain
responsibilities of that adapter, not silently inferred here.

Synthetic complex one-band tests (nspin1/2) verify the independent coefficient
product, unchanged coefficient amplitude, and $D_k=C_k(f_r/m_r)C_k^\dagger$
against production DMK restoration. np4 exercises zero local coefficient columns.
A malformed coefficient block only on rank0 is collectively rejected. This is
the full-WFC arithmetic foundation for Berry, not an accepted Berry string
calculation: real cell sewing, Psi/weight view creation, consumers and structural
cache keys remain incomplete. No INPUT behavior is enabled.

Fresh full PBE build, CTest3/3 and all10 restoration GTests at np2/np4 pass;
WFC assertions extend the existing two full-order spin tests. Governance and
diff checks pass. Persistent commands/exit codes/logs:
`analysis/symmetry-main-integration-20261007/full-order-wfc/`. Tests remain
synthetic; neither full solver integration nor material acceptance is asserted.

## Explicit unitary grid setup entry

An explicit `K_Vectors::set` overload accepts permitted original operation ids
and an output UnitaryStarMap. Both entry points delegate to a call-local
`set_impl`; no persistent workflow flag is added. The original entry uses null
subset/map arguments and retains the original reduction, normalization,
distribution and spin-expansion path. The unitary entry requires reduction,
MP nspin1/2 and KPAR1; root rejection is broadcast before exiting on all ranks.
It performs no time-reversal completion or symmetry-autoclose fallback.

The unitary entry normalizes full-mesh weights from normalized representative
weights/star sizes, broadcasts full/final representative points, weights,
representative/operation/packed indices, star sizes and permitted operations,
then preserves the true full-to-representative ibz_index instead of resetting it
to identity. Existing pool setup and spin expansion are retained. Root map is
authoritative; all ranks must enter the same overload with consistent settings.
No INPUT parameter or ESolver caller is enabled yet; field/atomic-center gates
remain required at the future RT caller.

Repeated setup must replace old k-star metadata. A first np4 test failed because
the existing bcast_kstars inserts rather than replaces keys on nonroot ranks:
members from the prior default/full-group setup survived. The new restricted
route clears nonroot stars before distribution. The unchanged default route is
not claimed to fix this historical repeated-setup issue generally.
Tests extend the existing real cubic-cell symmetry fixture's SetAfterVC test,
cover original default setup and repeated restricted nspin1/2 setup on Gamma8^3,
checking star-member coordinates, full map broadcast, weights and retained
ibz_index. This is grid setup validation, not a physical trajectory.

Fresh full PBE build and focused CTest3/3 pass; all39 serial klist tests pass.
The complete existing parallel klist executable including the extended setup
test passes at np1/2/4, OMP/BLAS1. Commands/exits/logs are retained under
`analysis/symmetry-main-integration-20261007/unitary-setup/`. Governance has no
errors: remaining test launcher globals are unchanged infrastructure; localizing
its running-log stream lowers the net global-reference count by4. No default
argument, direct MPI routine, INPUT switch or runtime result is introduced.

## K-space return-lattice preparation

Restricted `cal_Ms_for_operations` now explicitly prepares return-lattice
metadata before constructing AO matrices, instead of requiring the unrelated
real-space irreducible-sector enumeration to have run first. A narrow public
`Irreducible_Sector::prepare_kspace_sewing` wrapper rebuilds the existing return-
lattice table for the supplied analyzed symmetry/atoms/Statistics. Ordinary
four-argument `cal_Ms` behavior and real-space sector construction are unchanged.

The new geometry test builds an atom map using the original private builder via
a narrow friend accessor (no access-specifier macro and no injected AO matrix).
Two s-zeta functions share a center at x=.5, reflection x->-x yields O=-1 and
at k=.25 the actual constructed sewing has phase exp(-i2pi*k*O)=i. Moving that
center to x=0 keeps its single-atom map valid but changes O to0; rebuilding on
the same rotation object yields identity phase rather than the cached old one.
The test also verifies restricted little-group construction. This covers actual
return-lattice/Slm/AO construction, not full symmetry analysis, general basis
rotations, structural cache hit keys, sHG A phases or material covariance.
The caller must still supply a freshly analyzed, valid symmetry atom map and
consistent geometry on every rank; this wrapper is not a collective geometry
validation service. Complete cache identity/invalidation remains to implement.

The first compile exposed private atom-map access in the test and was repaired
using the friend seam; an accidental run of the stale binary selected zero tests
and is not acceptance evidence. The subsequent fresh build runs the named new
geometry test at np4 and it passes. Persistent full-stage checks are recorded
under analysis/symmetry-main-integration-20261007/geometry-sewing/.

The existing return-lattice builder used outer-vector resize, which retained
old inner row lengths when atom count stayed fixed but operation count changed.
It now assigns the current full shape on every rebuild. The geometry test also
reinitializes from two operations to identity-only and requires the removed
operation's return-lattice entry to throw rather than expose stale data.
This scoped cache-shape fix applies to the shared return-lattice builder;
no physical state-history cache or propagation algorithm is altered.

Final full PBE rebuild, CTest3/3 and all11 restoration/geometry GTests at np2/np4
pass, including the shape-change assertion. Governance/diff checks pass.
Final-stage receipts are geometry-sewing-final/ (the earlier geometry-sewing/
receipt predates the inner-shape fix). No main promotion or material run.

## Static restricted sewing cache

The restricted entry compares exact integer/real construction metadata, without
hash-only acceptance or tolerance-based approximate hits. The key includes
spin, geometry/lattice, atom order/type/index maps, AO angular/radial index
metadata and cutoff, full symmetry rotations/translations/atom permutations,
allowed original operation ids, representative/star coordinates, local-to-global
indices, pool metadata and the complete local distribution descriptor. Slm
generation is included so explicit harmonic-rotation rebuilds force a miss.
It is a rotation-construction key: separate integral/basis-file identities and
DMR layout/nnr keys still belong to the future RT service and its consumers.

If any rank misses or invalidates its cache, world-wrapper max reduction makes
every rank rebuild, matching existing cal_Ms's world representative gather.
Invalid star-operation ids and nonfinite key values are collectively rejected.
Shared key sizes and complete shared geometry/map values are compared exactly
across ranks before hit/rebuild branching. Rank-local distribution and Slm
generation are kept outside that shared comparison. KPAR1 is enforced for this
entry. A fresh valid analyzed atom map must still be supplied by the caller;
equality of metadata does not prove physical symmetry covariance.
Key publication occurs only after successful construction; failures clear the
matrices, little groups, return lattice and inverse map. Explicit invalidation
does the same. A local sewing generation marks initialization/invalidation;
it is not a globally synchronized physical step or accepted-state version.

The normal cal_Ms entry clears the restricted hit key and retains its rebuild
behavior; injected test rotations invalidate it too. No raw external mutation
of public rotation vectors is covered unless the caller explicitly invalidates.
No A, trial density or accepted WFC value is cached by this key. Current state
reconstruction still overwrites physical output every call, so an unchanged
structure never permits reuse of a previous SCF trial.

Geometry tests now check exact repeat hits retain generation and matrix values,
rank0-only invalidation causes all ranks to rebuild, changed atomic coordinates,
operation shape and AO cutoff trigger refresh, and explicit invalidation removes
return-lattice lookup as well as matrices. Basis/layout variants and complete
consumer cache lifecycle remain separate gates. No INPUT/solver activation.

An added rank0-only change of a shared basis cutoff is collectively rejected
without changing cached matrices. Final-stage commands/exits/logs are in
analysis/symmetry-main-integration-20261007/static-sewing-cache-final/;
the initial static-sewing-cache/ check predates the shared metadata guard.

Final full PBE rebuild, CTest3/3 and11 restoration/geometry tests np2/np4 pass.
Governance/diff checks pass. Tests extend geometry assertions; they do not
establish integral/DMR caches, real RT state ownership, material precision or
end-to-end speed. No default solver behavior or INPUT parameter is activated.

## RT owning full-state snapshot service

ModuleRT `restore_static_unitary_state` combines the actual full-order DMK/WFC
operators and frozen-weight expansion into an owning, read-only UnitaryFullState.
Private data is published through const observers. Identity records layer,
electronic step, SCF iteration, source version, physical time in fs, state A in
atomic units (existing A_state_ha convention) and local sewing generation. The generation must match current sewing;
shared identity and frozen occupation weights must agree across the AO communicator.
Nonfinite/negative weights, invalid metadata and stale sewing are collectively
rejected before restoration. Original full-k order is retained within each spin.

Trial snapshots rebuild DMK/weights but deliberately omit WFC; accepted snapshots
also rebuild coefficients. `require_accepted` rejects a trial passed to an
observable. An old accepted snapshot retains its owned data and identity after a
later trial is built. There is no shared mutable physical-result cache and no
implicit occupation refilling. DMK weights are divided once by star size by the
restoration operator; returned frozen weights are independently divided once for
full-WFC consumers. Coefficient amplitudes are unchanged.

The caller must supply representative DMK and WFC from the same propagated
source/frozen occupations and prove static field/center sewing conditions. A/time
metadata does not magically make static M valid for an arbitrary changing field.
This function does not yet create a full K_Vectors/Psi view, fold DMR/EDMK, choose
field-preserving operations, or replace any ESolver/Berry/current/force call.
The source is linked into tddft production objects; existing distributed complex
restoration tests link it directly to verify actual service arithmetic without
copying a numerical implementation or creating material jobs.

Tests cover nspin1/2 accepted WFC/DMK/weights agreeing with existing independent
products, time/A/version retention, trial rejection, snapshot isolation, stale
sewing rejection, a negative weight on rank0 and mismatched source version on
rank0. Initial compile found a test local name collision with its existing
identity matrix and was corrected; no production algorithm was relaxed.
Headers require full K_Vectors for its nested map type and full matrix for owned
weight storage; vector/complex includes declare owned coefficient buffers.

Fresh full PBE build, CTest3/3 and11 restoration tests np2/np4 pass; assertions
extend the existing nspin1/2 full-order tests. Persistent commands/exit codes/logs
are in analysis/symmetry-main-integration-20261007/full-state-snapshot/.
Governance has no errors; required complete-type header dependencies are explained
above. No scientific trajectory, material response or end-to-end speed is tested.

## Owning full-grid and CPU Psi consumer adapters

`K_Vectors::set_full_unitary_view` constructs a separate owning full-BZ grid
from the shared broadcast map. It preserves original full order, MP dimensions,
keyword and offsets, reciprocal coordinate conversion, spin-major expansion and
normalized grid weights, and initializes KPAR1 pool/global index metadata for
the full count. Self-aliasing with the representative grid is collectively
rejected. The representative propagation grid is never replaced. The caller
must supply the same broadcast map/settings and valid reciprocal vectors on all
ranks. LCAO ngk placeholders are zero; this is not a PW basis initialization.

The first np4 adapter test exposed root-only is_mp/k_kword/k_nkstot values:
existing mpi_k broadcasts nmp and offsets but not those fields. Restricted setup
now explicitly broadcasts them. Default setup remains unchanged. Expanded cubic
grid tests check both spins, full coordinate/weight order, offsets/dimensions,
pool and spin/global-index metadata, and unchanged representative size.
The fixture currently uses zero offsets; nonzero offset numerical strings remain
a separate coverage gate, not inferred from copying the private offset fields.

`make_unitary_psi` converts accepted snapshot coefficients into an owning CPU
Psi with the existing AO-row/band-column contiguous layout. The five-argument
constructor does not borrow a temporary ngk array. Snapshot stores the exact
coefficient descriptor/local shape; a changed descriptor is rejected, including
equal buffer sizes with a different block descriptor. Trial and incompatible
views are collectively rejected before allocation. Zero local bands are allowed;
zero local AO rows remain rejected consistently with the existing Psi constructor.
No snapshot or representative buffer is modified. Psi/unique_ptr includes are
required by the public owning return type, and the test links existing Psi library.

Tests inspect actual Psi dimensions/data, including np4 zero local band columns,
trial rejection and descriptor mismatch, using the snapshot's independent complex
arithmetic checks. No ESolver/Berry/current/force consumer is redirected yet;
DMR/EDMK conversion and consumer cache ownership still remain. Grid weights are
geometry metadata, not an extra factor to multiply snapshot occupied weights or
DMK by. No INPUT parameter or scientific trajectory is introduced.

Fresh full PBE build, CTest3/3, all39 serial klist tests, complete parallel
klist executable np1/2/4 and11 restoration/snapshot/Psi tests np2/np4 pass.
Persistent commands/exits/logs: analysis/symmetry-main-integration-20261007/full-grid-psi/.
Governance has no errors; required public owning-type includes are documented.
No material or end-to-end performance acceptance is inferred.

## DMR allocation workspace and existing folding adapter

Typed UnitaryDmrWorkspace<double/complex> owns existing DensityMatrix/HContainer
allocations with a fixed trial or accepted layer. Its cache key includes scalar
type (template), ParaV object identity, full AO descriptor/local shape, atom
traces, exact IJR ordering/block dimensions/NNR, spin and full-point order. Every
refresh replaces DMK and calls existing cal_dmr or cal_dmr_td. Phase maps must be
finite and cover local R keys; no additional A/star/k/MPI factor is inserted.
The caller still owns correct phase construction from the current geometry/A.
Changing A/phase/density updates physical values without necessarily reallocating.

Trial and accepted use distinct owners; a wrong-layer snapshot is collectively
rejected. Returned const DensityMatrix references are scratch views valid until
the next refresh/invalidate of that same owner, not permanent owning snapshots.
Successful folds update source identity; rejected metadata leaves the previous
valid state intact, and fold exceptions invalidate partial state. Local cache
miss is collectively propagated before allocation. An exact AO-layout key is
now retained in source snapshots to reject rebinding a differently distributed DMK.

Three tests cover real/complex folds and distinct spin occupations. Independent
phase-sum oracle checks R=(1,1,0), k=(+/-1/8,0,0), phase exp(i*.2): the canonical
sum yields cos(pi/4), then the caller's sHG phase multiplies once. DMK x3 and
phase change on allocation hit overwrite rather than accumulate; changed IJR
at equal NNR reallocates, missing phases/layer mismatch reject, and accepted
owner remains unchanged by subsequent trial refresh. This is synthetic algebra
and allocation validation, not physical propagation or material response.

First complete legacy np2 DMR suite exposed heap corruption: four old fixture
loops passed local(row,col) into the legacy col-major setter indexing(col,row).
Square serial layout had masked the out-of-bounds writes. The four test calls
now pass col,row; production setter/folding and expected numerical values are
unchanged. Only the failed local MPI test was terminated; initial failure logs
remain in dmr-workspace/. Final reruns are retained separately.

The workspace source is explicitly linked into tddft; tests reuse the existing
DMR fixture/mocks and link actual restoration/workspace implementations, not a
copied formula. Complete owning state is required by header; map and unique_ptr
declare the phase interface and DensityMatrix ownership. No new INPUT or solver
consumer is enabled. EDMK/full-force and material validation remain open.

Final full PBE build, CTest2/2 (snapshot/restoration11tests and DMR7tests), and
complete DMR suite7/7 np1/np2/np4 pass, including rectangular np2 after the
fixture correction. Final accepted/trial isolation receipts are under
analysis/symmetry-main-integration-20261007/dmr-workspace-isolation/;
dmr-workspace-final/ predates only the extra accepted-owner assertion.
Governance no errors; required ownership/type header includes are documented.

## Production stored-DMK convention correction

The actual `module_dm::dm_from_psi` producer stores
$Q=\overline{C}fC^T$, the transpose of the physical coefficient density
$CfC^\dagger$. Consequently the restricted RT reconstruction
$C_{full}=M^T C_{rep}$ requires
$Q_{full}=M^\dagger Q_{rep}M/m$, with star size $m$.
The previous toy WFC/DM consistency checks used the physical-density convention;
they did not establish compatibility with the production DMK producer and are
superseded for that claim. A separate private two-GEMM stored-DMK kernel now
serves only `restore_unitary_dm_full_order`. Generic crystal `restore_dm` and
`rot_matrix_ao`, main and existing scientific binaries are not changed.

Two regressions link and call the real `dm_from_psi`, restore actual Psi and
compare its regenerated full-grid DMK to the restored stored DMK. Complex sewing
and complex coefficients detect conjugation mistakes; unequal fractional weights
and two spin channels check occupation handling. Both tests failed before the
fix. Afterward full PBE build, both CTest targets (restoration11 and DMR9 tests)
and the complete DMR suite at np1/np2/np4 pass. Receipts retain both stages under
analysis/symmetry-main-integration-20261007/dm-convention-before/ and
dm-convention-fixed/. These are algebra/interface tests, not material acceptance.
No INPUT behavior is changed; generated parameter documentation is unaffected.

The production EDMK formula must likewise use stored-matrix conventions:
$Q_E=[(HS^{-1})^T Q+Q(S^{-1}H)^T]/2$.
Transporting it with the same stored-DMK kernel additionally requires verified
H/S covariance for the selected static unitary subgroup. It is not generally
equivalent to multiplying the density by ground-state band energies during RT.
Actual EDMK, total-force and ESolver consumer integration remain open.

## Actual EDMK producer covariance gate

`test_edm_tddft.cpp` now links and calls the production `edm_tddft`, not a
copied implementation. A matrix-only Hamiltonian supplies independently
constructed endpoint matrices to its existing interface. Complex positive S,
noncommuting Hermitian H, complex Hermitian stored Q and two distinct spin
channels are compared to an independent 2x2 inverse/product oracle. For
$T=M^T$, $H_k=TH_rT^\dagger$, $S_k=TS_rT^\dagger$ and
$Q_k=M^\dagger Q_rM/m$, direct full-grid production EDMK equals restored
representative production EDMK. No ground-state band-energy assumption is used.

Full PBE build, both CTest targets and complete DMR/EDMK suite11/11 at np1/2/4
pass; logs are in analysis/symmetry-main-integration-20261007/edmk-covariance-final/.
The first attempt had a test-only compile error from the mutable-pointer legacy
DMK setter; it is retained separately in edmk-covariance/, and is not numerical
evidence. Tests now copy through the existing owned DMK vector interface.
Production EDMK implementation and default behavior are unchanged.

This proves conditional matrix covariance, not actual material H/S covariance
or total-force correctness. In `td_stype=2`, `Force_Stress_LCAO` skips the ordinary
EDMK overlap force and calls `cal_foverlap_rt`, which directly consumes DMK,
current H/S, overlap derivatives and sHG phases. `after_scf` sets TD_info A to
the accepted endpoint before consumers, despite the historical `A_prop` name.
A full-grid force consumer cannot call `updateHk(full_index)` on a Hamiltonian
bound to the representative grid. Both force routes still require an explicit
compatible endpoint provider and real consumer integration; no guard is removed.

## Owning accepted full-grid endpoint Hamiltonian interface

`ModuleRT::UnitaryEndpointHamilt` implements the existing Hamiltonian matrix
interface for observable consumers. It owns copied full-order H/S buffers and
binds their explicit matrix-source identity to an accepted full-state snapshot:
layer, electronic step, SCF iteration, source version, sewing generation,
physical time and endpoint A. Exact full-k/spin order and AO descriptor/local
shape are checked collectively. Trial, wrong source, wrong grid, non-finite
matrix entries and incompatible block sizes are rejected before allocation.
The matrices are supplied by the caller, not inferred from representative
band energies or silently assumed covariant.

`require_source` rejects a different snapshot source/order/layout. Both
`updateHk` and `matrix` reject later layout rebinding collectively, including
a descriptor change on only one rank. The referenced layout and communicator
must remain alive; this view cannot detect destruction of either object.
Zero local matrix buffers are padded for non-null BLAS input pointers.
It is a matrix-only observable adapter, not a propagation Hamiltonian;
consumers must check `require_source` at their entry boundary. The inherited
matrix interface does not prove that a separately supplied DM belongs to it.
No consumer outside the tests or INPUT switch is enabled yet.

The actual EDMK regression now consumes this adapter instead of the full-grid
test Hamiltonian. Independent oracle/restored-representative comparisons remain.
Tests cover input-buffer mutation isolation, source version/A changes, trial,
invalid indices, rank-local k/NaN rejection and later descriptor rebinding in
all three methods. Full PBE build, both CTest targets, complete 11-test suite
np1/2/4 pass; reviewed receipts are in
analysis/symmetry-main-integration-20261007/endpoint-provider-collective/.
Valid but rank-inconsistent full-k indices are also collectively rejected before
returning matrices, preventing mixed-k distributed GEMM inputs. Empty local
H/S padding exists but is not exercised by this 2x2 np4 fixture; actual EDMK and
force consumption of zero local AO blocks remain a separate validation gate.
Earlier endpoint-provider/ compile failure was test-only use of a deleted
K_Vectors copy constructor; no numerical result came from that attempt.
Standalone non-MPI C++11 syntax check of the new provider also passes, not
a complete serial runtime build. Hamilt header is needed for inheritance;
full-state header provides the owned identity value's complete definition.
No INPUT behavior change requires generated parameter documentation.
Real ESolver/total-force/current/Berry integration and actual H/S provenance
remain separate open gates; no main merge or material acceptance is implied.

## Full-grid H/S from chronological real-space data

`fold_unitary_endpoint` now constructs the owning endpoint provider from the
existing `RealSpaceHSHistory<double/complex>` and its existing folding kernel.
It folds every original full-k/spin point directly; it neither queries a
representative Hamiltonian with full indices nor infers H/S covariance. Phase
coverage comes from the owned H(R)/S(R) topology and is generated from the
accepted snapshot A and supplied cell. The phase factor is applied once.

A new explicit history capture overload records source version and the exact
AO-layout key. The legacy overload retains source0 and previous behavior.
This new factory requires a nonzero source version, matching electronic step,
spin count, layout owner/captured descriptor and accepted-state descriptor.
Replacing a history at the same electronic step cannot satisfy an older
snapshot's version. Image transport preserves the tag/layout metadata; no
moving-ion acceptance follows. Tagged capture requires all spin H(R) layouts
to match S(R). Captured keys are values, not aliases of mutable ParaV descriptors.

Finite lattice-phase components must agree across ranks before folding.
Rank-local folding errors are collected before entering the provider's
collective constructor. Buffers are freshly zeroed by the existing fold on
every call; these physical H/S values are not cached or accumulated.
The caller must still supply the same geometry/frame as the captured history
and sewing, and must capture HR from the correct accepted density/field layer.
Source version is a provenance contract, not proof of matrix origin.

New tests use actual HContainer capture/folding with R=0,+/-x, an independent
cos(2pi*kR+A.R) oracle, original full order, separate spin values and real/complex
storage. They cover owned endpoint isolation, same-step changed source version,
legacy untagged rejection, captured descriptor isolation/rebind, and one-rank
non-finite or inconsistent finite lattice phases. They are synthetic algebra
tests, not a symmetry-reduced physical evolution.
Full PBE build, CTest3/3 including the existing history suite, and complete
DMR/EDMK/endpoint14tests np1/2/4 pass; final receipts are in
analysis/symmetry-main-integration-20261007/endpoint-fold-collective/.
An intermediate verification script selected only two CTest targets because
of an argument-index error; endpoint-fold-final/ does not support a three-target
claim. The corrected full selection is retained in the final receipts.
No INPUT behavior or actual ESolver/observable consumer hook is enabled yet;
those hooks, zero-local-AO runtime and material/net-speed gates remain open.

## Actual solver accepted-source capture

The actual sHG `ESolver_KS_LCAO_TDDFT::iter_finish` accepted-history call now
passes an instance-local nonzero source version. The counter is advanced only
after successful capture inside the existing true `conv_esolver` branch, after
all k/spin H/S buffers have been refreshed by `store_h_s_psi`. The separate
max-iteration force-save path does not advance it. Overflow is rejected instead
of allowing version0 or reuse. This is provenance, not a workflow switch.

`before_all_runners` clears chronological H/S values on solver reinitialization.
The counter itself stays monotonic throughout the instance lifetime; resetting
it at reinitialization would allow old and new snapshots to share a version.
Ordinary MD blocks enter `runner` and do not clear history or reset the counter.
No persistent restart format, propagation formula, occupations, INPUT switch
or representative k selection is changed.

Full PBE build, CTest3/3 and existing 14-test DMR/EDMK/endpoint suite np1/2/4 pass
under analysis/symmetry-main-integration-20261007/endpoint-fold-solver-source-final/.
These validate compilation and existing source/folding contracts, not execution
of a real solver acceptance/reinitialization trajectory. No scientific run is
authorized or performed. Actual reduced solver configuration, trial-density
restoration and accepted observable consumption remain open; this change only
connects the history's source tag to the real acceptance event.

## Pre-allocation solver k-grid initialization hook

`ESolver_FP::before_all_runners` now calls protected virtual `setup_k_points`
after actual symmetry analysis and before parameter printing and subsequent
k-dependent allocations. Its default implementation contains the existing
K_Vectors set call unchanged in behavior: the same Berry/symmetry use_ibz rule,
gamma flag, KPT, nspin, G/lattice, kspacing/koffset and output streams/directory.
The INPUT object is the same object already bound to inp_. Output-directory
dependency is passed explicitly; the global-reference budget does not increase.
This extraction lets a TD-derived override choose the conservative map before
allocation instead of replacing an already live grid under H/S/Psi/Berry owners.
No override, INPUT mode or new k selection is activated by this commit.

Fresh full PBE build, CTest3/3 (klist/field/restoration), all39 serial klist tests,
and complete parallel klist suite np1/2/4 pass. Receipts are in
analysis/symmetry-main-integration-20261007/ksetup-hook/.
The standard string include is required by the new explicit output-path type.
Existing tests cover unchanged k setup machinery; no new runtime test of full
solver initialization/virtual dispatch or material behavior is claimed.
This is a small mechanical integration refactor; no generated INPUT docs change.
Next is the TD override/configuration and actual trial/accepted consumers, not
completion of the complete symmetry feature.

## Actual TD static-unitary initialization configuration (evolution locked)

New INPUT `td_kpoint_symmetry` defaults False. False uses the existing base
setup and clears only the private restricted map. True is explicitly an
initialization-only development configuration: CPU LCAO RT-MD/sHG, nspin1/2,
kpar=bndpar1, symmetry1 and MP grid. The TD override collects actual analyzed
direct operations, original atom permutations/positions and all configured
Cartesian field axes. The combined FieldSymmetry selector intersects field
and static-center predicates, validates permutations/finite metadata and checks
identity/closure/inverses. Original operation IDs are passed to the existing
restricted K_Vectors setup; time reversal is not added. Selection failures are
collected before entering distributed k setup. The crystal table is not mutated.

The base configuration helper carries explicit operations/map together or
neither and reuses the same output-stream/gamma dependencies; no new global
reference budget is introduced. The INPUT bool, not a hidden mutable solver
switch, controls selection. The solver still deliberately throws before SCF
evolution when enabled, because trial-density and full accepted observable
consumers are not connected. Removing this guard before those integrations
would silently expose the old reduced-density/force/Berry paths and is unsafe.

The old symmetry reset forced all MD/TDDFT/Berry to0/-1 even when1 was explicitly
requested. Only this LCAO RT-MD opt-in now bypasses those resets. Its Berry
configuration accepts symmetry1 for crystal-group analysis; static NSCF and
ordinary Berry still require-1. These exceptions do not enable a reduced Berry
calculation. Other existing reset rules, including static electric-field/qo
restrictions, remain unchanged. Full force/rho symmetrization must be given the
conservative subgroup or disabled appropriately before evolution is unlocked;
analyzed full crystal symmetry must not be blindly applied under the field.

Tests cover bool/default/parser/eligibility, Berry opt-in versus ordinary/static
rules, actual reset callbacks, combined field-axis intersections, center
restriction and invalid permutation. Final full PBE build, CTest4/4,
all39 serial klist tests and complete parallel klist np1/2/4 pass. CLI parameter
help and actual --check-input on generated off/on fixtures pass; the frozen
historical INPUT hash is unchanged. --check-input exits before solver creation,
so it does not execute real symmetry analysis or prove the runtime stop guard.
Source inspection proves the guard placement; no material trajectory is run.
Final receipts: analysis/symmetry-main-integration-20261007/td-unitary-config-reset/.
Earlier test-only const-view compile error, missing-MD test fixture failure,
and actual CLI reset conflict are retained in their separate stage receipts.

Parameter YAML and input-main.md are mechanically regenerated from the built
registry; no hand-edited metadata. Required standard vector include supports
the explicit configuration interface. Next must connect actual trial rho and
accepted full-grid force/current/Berry, cache reset/time layers and material
gates, not mistake this initialization stage for completion or speed acceptance.

## Actual trial-density call sites and DMR-only import

The restricted solver now owns separate sewing and trial-DMR workspaces, cleared
at reinitialization. Its trial source clock stays instance-monotonic and carries
explicit electronic step/iteration/time/A/sewing generation into restoration.
`restore_trial_density` is called from block initialization, ground-state SCF
and propagation density assembly. It restores current representative stored DMK,
folds full-grid DMR with accepted coefficient-frame A, then imports only DMR into
the existing density holder. Representative DMK/k count and saved mixing history
are not replaced. Existing dm2rho therefore consumes restored values, while
propagation/H-S history still refer to the representative grid.

For initial SCF, HSolver skips its intermediate charge integration; its generated
DMK is restored and integrated once afterward. RT weight_dm_rho still regenerates
DMK from the current Psi/weights before restoration. Restricted mode skips the
old full-crystal ground/first-step rho averaging rather than imposing operations
broken by the field. Default-off follows the original assembly/averaging paths.
Accepted full-force/current/Berry and EXX-specific consumers remain separate
gates. The pre-evolution lock is NOT removed; no actual SCF trajectory executes
this new path yet, so source wiring is not runtime or material acceptance.

DensityMatrix::import_dmr_values takes an explicit live AO layout/communicator.
It collectively validates ready unswitched source, spin/layout owner, exact IJR,
NNR, block sizes and row/column offsets, allocated buffers and finite values
before writing. It changes only DMR values/readiness. Trial workspace keys now
also include block offsets and reject nonempty blocks outside the local AO bounds
before folding, closing a same-NNR/IJR-but-different-offset gap.

Existing real/complex/spin workspace tests now exercise full-grid-to-representative
DMR import, preserved DMK/k counts/readiness, unready/switched rejection,
same-size shifted layouts and one-rank NaN rejection with unchanged target.
Full PBE build, CTest3/3 and complete14-test suite np1/2/4 pass; final receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-trial-density-comm/.
No INPUT changes or generated parameter-doc updates are needed for this step.
Actual reduced SCF, conservative force/rho behavior, accepted views, unsupported
backends/zero-local-AO runtime, material correctness and net speed remain open.

## Actual accepted snapshot and Berry call-site wiring

Restricted setup now owns a separate original-order full K_Vectors view. On true
sHG SCF acceptance, after tagged chronological H/S capture, the solver collects
current representative Psi coefficients and DMK/weights into an accepted full
snapshot. The source Psi's distributed shape is collectively checked before
copying and its active k index is restored by a scoped guard, including exceptions.
Full Psi, a separate accepted DMR workspace and full-grid endpoint H/S provider
are built from the same source version/time/A/sewing generation. Trial owners
remain independent and cannot overwrite accepted physical values.

The actual Berry initialization/cache check now uses the full grid count and
metadata in restricted mode. The actual accepted-step output call uses owning
full Psi/full grid and the snapshot endpoint A, rejecting missing or wrong-step/
version snapshots. Coefficients retain their amplitudes; star division belongs
to weights/DMK only. Default mode still uses its original Psi/grid/A path. The
existing insulating Berry algorithm is not made fractionally occupied by this
adapter; that eligibility remains an independent gate.

Reinitialization clears full grid/state/Psi, trial/accepted DMR and endpoint
owners, plus Berry integral owner and output stream. Ordinary MD blocks retain
the existing geometry/basis/layout-qualified integral reuse. This also prevents
a formerly enabled Berry owner/stream from surviving disabled/reconfigured input.
The pre-evolution lock remains: source call-site wiring is not evidence of an
executed reduced solver, actual H/S covariance, polarization accuracy or speed.
Full force/current/EXX consumers and conservative force handling are still open.

Fresh full PBE build, CTest6/6 including Berry moments/determinant/overlap,
Berry overlap/cache components np2/4, and complete14-test DMR suite np1/2/4 pass.
These reuse actual producer/restoration/Psi/folding/Berry component tests, not a
new end-to-end trajectory test. Final receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-accepted-berry-checks/.
No INPUT behavior changes or generated parameter updates in this step. Required
forward declarations avoid additional header includes. No material/science job
or main merge is performed; full acceptance/runtime/backend gates remain open.

## Accepted conventional-current call site and explicit weights

The actual restricted after_scf path now passes owning full Psi, original-order
full grid and the accepted snapshot's split occupation weights to explicit-weight
current writers for out_current1, including per-k output. It requires convergence,
current accepted step/version and matching operator endpoint A. Unconverged
restricted states do not emit current. Existing full-k controller/writer signatures
remain wrappers using the original ElecState weights; no fake ElecState or swapping
of propagation objects is introduced.

The writers still use the existing actual dm_from_psi and complex-DMR phase fold
and velocity contraction. Full coefficients are not star-scaled; weights already
contain the one star division. The restricted total-current call explicitly sums
the two physical spin DMR channels. Source inspection found that the old total
writer contracts only get_dmr_ptr1 without summing spin2; its old wrapper preserves
that legacy behavior to avoid a silent default change in this migration. Historical
spin2 total-current results therefore need a separate audit. Per-k output already
loops both spin channels and remains unchanged mathematically. No new global refs.

Out_current2 (direct commutator) is explicitly rejected in restricted mode until
its spin-resolved H(R)/EXX consumption is connected; it must not silently fall back
to representative states. Total-force and EXX consumers remain open. The global
pre-evolution lock remains, so no actual new current file or material trajectory
has been produced or accepted. Profiler labels now identify the explicit-weight
kernel function names, not the old wrapper names; physics/output units are unchanged.

Full PBE build, CTest3/3, complete14-test suite np1/2/4 pass, including added checks
that the complex/real two-spin DMR total equals the separate channels without
extra weighting. Existing actual-producer tests cover full-Psi/weight regeneration;
these are components, not end-to-end current-writer/solver tests.
Receipts: analysis/symmetry-main-integration-20261007/endpoint-fold-accepted-current/.
No INPUT behavior or generated docs changes in this source-wiring step. Actual
current/force material accuracy, commutator/backend support and net speed are open.

## Accepted total-force views and band-metadata isolation

The restricted TD force override now builds a temporary full density owner from
the current accepted DMK and separately cached accepted DMR topology. Values are
always refolded at the accepted endpoint A; only allocation/topology is reused.
Actual edm_tddft consumes the full-grid endpoint H/S provider. The base force
kernel accepts explicit density, Psi, grid and Hamiltonian views; its default
wrapper retains the original objects. Shared charge/potential remain the solver's
trial-restored, converged real-space fields, not a fabricated ElecState.

The restricted call supplies a null symmetry pointer to skip full-crystal force
averaging: the supplied density is already full-grid and the field breaks the
discarded crystal operations. Existing net-force removal is unchanged and still
requires a physical trajectory gate. Stress and HSE forces explicitly reject this
restricted path. DFT+U/DeepKS and other optional consumers require separate
eligibility review before releasing the global pre-evolution lock.

CalEDM's complex explicit-EDMK branch no longer constructs WG*EKB from representative
band metadata. It validates the EDMK count against the supplied full grid. A focused
test calls the actual producer with null band metadata, full-grid explicit EDMK,
and empty real-space topology; the copy and wrong-count rejection pass. Empty
topology isolates metadata access, not physical overlap-force accuracy. A narrow
friend test accessor retains the private producer interface without access macros.

Full PBE build, CTest3/3 and the complete15-test DM suite at np1/2/4 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-accepted-force-final/.
No INPUT behavior changes. Temporary force density/EDMK allocations have not been
optimized or timed. The pre-evolution lock remains: actual reduced SCF, total
force curves, net-force physics, material accuracy and speed are not accepted.
No science submission, remote job change or main merge is performed.

## Commutator-current dependencies: explicit weights and owned real-space values

The existing commutator-current producer is now a compatibility wrapper over
cal_current_comm_k_with_weights. The underlying contraction receives weights
explicitly; its formula, factor1/2 and output accumulation remain unchanged.
Grid/weight/output shapes reject collectively before matrix work. The old caller
still supplies ElecState::wg, so default full-k behavior is retained. Both real
and complex overlap instantiations are linked in the actual PBE executable.

RealSpaceHSHistory can provide owning spin-resolved H(R) and S(R) copies only for
a nonzero matching source version and electronic step. Values are unphased;
consumers must fold at the same accepted A, with no double phase or EXX addition.
Copies retain the distributed layout owner, which must outlive them. Regression
checks both spin values, overlap, independent mutation, stale step/version,
missing history, legacy untagged source and invalid spin rejection.

Full PBE build, CTest3/3 and complete15-test DM suite np1/2/4 pass; receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-current-comm-source/.
The new history-copy regression runs in its existing serial test target. It is
not a commutator-matrix/current numerical regression. Profiler labels now name
the explicit-weight kernel. No INPUT changes or added global dependency budget.

Remaining actual integration must select the accepted H(R) for each physical
spin in the velocity-basis loop and wire full Psi/grid/weights into the writer.
The old writer still feeds one H(R) to all spins. Neither restricted current2
nor the global pre-evolution lock is released by this preparatory interface step.
Actual current numerical agreement, solver/material accuracy and net speed remain
open; no scientific run or main merge is performed.

## Spin-resolved accepted commutator-current wiring

Restricted out_current2 now obtains version/step-qualified owned H(R)/S(R)
copies from accepted history, converts each H(R) scalar buffer to complex once,
and supplies full Psi/grid/weights to the explicit commutator writer. The
accepted endpoint provider independently checks snapshot provenance. History
already contains EXX, so no sum_HR or extra EXX/velocity term is appended; actual
sHG folding applies endpoint phase once. EXX backend eligibility remains open.

The velocity-basis loop selects spin_hr[kv.isk[k]] when two Hamiltonians are
supplied. Legacy scalar interfaces wrap one H(R), retaining old behavior for
default full-k calculations. Pointer/count and spin-index validation is
collective before matrix work in the current producer. Position-integral setup
is spin-independent; the existing setup function does not consume H(R) values.
Full weights enter the existing factor1/2 contraction, with no extra star weight.
Writer output filenames, sample numbering and volume normalization are unchanged.

PBE build and CTest3/3 plus complete15-test DM suite np1/2/4 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-current-comm-spin/.
These compile/link the real/complex producer and solver wiring, but do not yet
numerically exercise the new commutator matrix/writer. Existing history-copy,
full-state and endpoint tests do not substitute for that test. No new INPUT
behavior or generated parameter changes; profiler scope follows new writer name.

The specific current2 missing-hook rejection is removed after wiring, not a
production release: the global pre-evolution lock is retained. Next gates include
actual commutator spin/phase/weight numerical regression, runtime eligibility,
cache/geometry/occupation consistency and separately authorized material tests.
No scientific run, remote job action, main merge or speed claim is made.

## Direct commutator velocity-matrix oracle

The actual velocity-basis kernel now takes explicit hybrid mode, endpoint A and
phase map; compatibility wrappers provide the original TD values. Its matrix
dimension comes from the distributed layout instead of global PARAM. The actual
ScaLAPACK inversion/GEMMs and folding routines are retained, not mocked. Invalid
spin metadata rejects collectively before those operations.

A four-orbital diagonal H(R)/S(R) fixture includes R=0,+/-x, distinct spin
Hamiltonians, two opposite k points and nonzero A. With zero position matrices,
the independently calculated oracle is v_x=dH/dk_x-H/S*dS/dk_x; other components
vanish. Every local element agrees within2e-13 at MPI1/2/4. A one-rank invalid
spin rejects on all ranks. This tests actual spin selection, phase and the
nonorthogonal derivative term; diagonal matrices do NOT test noncommuting r/H/S,
band contraction, explicit occupation weighting or writer output.

The test links the production current and folding sources, using section GC only
for unused orbital-integral builders/writers. UnitCell initialization uses the
existing mock; its geometric lattice values are real fixture inputs. The existing
MPI test entrypoint is reused; no new direct MPI calls are introduced. Additional
Berry tests linked by that entrypoint are not counted in the filtered receipt.

Fresh full PBE build, CTest3/3, complete15-test DM suite and the new filtered
current oracle at MPI1/2/4 pass. Final receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-current-comm-matrix-complete/.
Earlier missing-target and missing-link-dependency attempts are preserved; neither
was a numerical oracle failure. Global pre-evolution lock remains. Next numerical
gate: noncommuting matrices, occupation-weighted band contraction/writer, then
runtime eligibility and authorized material accuracy/net-speed validation.

## Noncommuting matrices and actual occupation-weighted contraction

A second oracle now supplies noncommuting symmetric H/S/position matrices in
two dense2x2 blocks, distinct spin Hamiltonians and complex coefficients. Direct
dense arithmetic independently evaluates i(H*S^-1*r-r*S^-1*H), then C^dagger*v*C
and -sum_b(weight_b*Re(v_bb))/2. The actual production velocity, band-GEMM and
weighted contraction kernels agree within2e-13 at MPI1/2/4. Four orbitals and two
bands exercise distinct AO/WFC/Eij layouts, including padded leading dimensions.
Coefficients are arbitrary matrix-test vectors, not self-consistent physical
orbitals. R=0 isolates the noncommuting term; effective nonzero lattice phase is
covered by the preceding R=+/-x derivative oracle, not this second fixture.

The band-GEMM kernel derives dimensions from the actual WFC descriptors instead
of global INPUT metadata. The actual contraction/reduction is extracted into
contract_current_comm_weights with collective shape validation; formula and
factor1/2 are unchanged. Production calls the same function exercised by tests.

The new sequential tests exposed an early-rejection timer leak: invalid spin
rejection left the velocity scope active, making the following valid call throw
at timer::start. Both velocity/current metadata rejection paths now end their
timer scopes before throwing. The first linked weighted attempt stopped on this
timer error before its numerical oracle. Final fresh receipts are
analysis/symmetry-main-integration-20261007/endpoint-fold-current-comm-matrix-weighted-final/:
PBE build, CTest3/3, complete15-test DM suite and both current tests at MPI1/2/4
pass. Initial test linkage failure lacked the actual Psi library; linked explicitly.

Still open: writer files/units/sample numbering integration, real orbital-position
integrals, runtime eligibility and full solver/material accuracy/net speed.
No INPUT changes, pre-evolution lock release, scientific run or main merge.

## Commutator-current file interface

Actual production writer delegates its value-output part to an explicit directory/
writer-rank/step/volume/spin/per-k interface. Filenames, scientific precision16,
append behavior, step+1 sample index, volume division and spin-local k numbering
are unchanged. Invalid shapes/spins/nonfinite values/volume reject collectively
before files; root file-open/write failure is propagated collectively. Partial
append on a filesystem failure is not transactional and is not rolled back.

Temporary-directory tests use interleaved spin indices and check all four per-k
files, total sums, two appended samples, total-only suppression and non-writer
suppression. Zero volume and unavailable output directory reject on all ranks.
The writer role is injected from BLACS coordinates in tests, not read from
GlobalV; each rank has a separate mkdtemp directory, so this is a real file-format/
role test, not a shared-filesystem contention or production-GlobalV-rank test.
Only the explicitly created fixture files/directories are removed afterward.

The outer writers end timers on exceptions; the legacy full-HR temporary is now
owned by unique_ptr. These exception-cleanup paths compile but are not exercised
through full orbital-integral construction by this test. Full PBE build,
CTest3/3, complete15-test DM suite and all3 filtered current tests np1/2/4 pass;
final receipts: analysis/symmetry-main-integration-20261007/endpoint-fold-current-comm-matrix-output-final/.
Final post-test edit only adjusts indentation. No INPUT behavior changes.

Actual orbital-integral construction, runtime eligibility, cache/geometry/
occupation consistency, full solver/material accuracy and speed remain open.
The global pre-evolution lock is retained; no science or main merge performed.

## Actual field-state eligibility

The restricted runner now validates actual coefficient endpoint A, propagation
stage A and direction-summed E after preparing each interval, before publishing
the propagation A and entering SCF. Configured INPUT axes alone do not prove
that file-supplied vectors or restart values preserve the selected subgroup.
Every selected original operation must preserve the actual vectors and equal
field projections of mapped atom centers. Invalid subgroup/map/finite/lattice
metadata rejects; exact zero fields remain valid. Directions are normalized by
their largest component to avoid norm underflow/overflow at tiny/large amplitudes.

The pure runtime validator has tests for zero/valid fields, independently invalid
endpoint/stage/E directions, NaN, tiny incompatible and large compatible vectors,
center-projection violation, malformed atom permutation, invalid operation and
singular lattice. Full15-test field suite, PBE build, CTest3/3 and complete15-test
DM suite MPI1/2/4 pass. Final receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-runtime-fields-final/.
Runtime rejection is collective at the actual solver hook; that hook is compiled,
not exercised by a new trajectory while the pre-evolution lock remains.

This checks field/center compatibility, NOT crystal invariance of changed atomic
geometry, basis or occupations. Existing static sewing key detects changed
geometry/layout, but rebuilding sewing does not itself rebuild or validate the
initial k-star selection after motion. That remains a separate next gate, alongside
optional consumers/EXX, occupation/Berry eligibility and real solver/material
accuracy/net speed. No INPUT changes, run, lock release or main merge.

## Current geometry eligibility before sewing refresh

The runtime gate now also checks the actual affine atom map using ABACUS row
vectors: tau*g+translation-tau_mapped must be a lattice integer. It requires
same-type bijective maps, identity fixing each atom, finite metadata, and a
Cartesian isometry under the current lattice metric. Type equality uses the
current UnitCell type identity, so same-type atoms share its radial AO/species
definition; this does not certify occupations or atom-specific potentials.
Symmetry-preserving motion and periodic wrapping remain allowed. Broken symmetry
fails closed: it does not silently change representatives or rebuild allocations.

Besides the interval gate, trial and accepted restoration validate before any
sewing refresh, including initial MD-block density preparation. This closes a
gap where return-lattice construction rounded a noninteger displacement in
Release builds and a geometry cache rebuild could reuse a stale atom map.
The general full-k Symmetry::set_atom_map behavior is not changed.

Pure tests cover affine translations, symmetric/broken motion, periodic images,
type changes, invalid/identity permutations, distorted and nonorthogonal lattice
metrics, and nonfinite/missing translations. Solver hooks require a future
authorized trajectory; the global pre-evolution lock remains. Occupation,
optional-consumer, physical/speed and main-integration acceptance are still open.

Verification: full PBE build, CTest3/3, complete15-test DM suite MPI1/2/4,
and field/geometry17/17 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-runtime-fields-geometry-final/.
No INPUT behavior changes or full-k atom-map modifications.

## Occupation compatibility of the existing insulating Berry consumer

Restricted accepted-state Berry output now validates actual restored weights
against the full-grid k weights before calling the existing determinant method.
ABACUS already includes spin degeneracy in wk; a fully occupied band has wg=wk,
not an additional factor2. The existing consumer uses nelec/2 leading columns
for nspin1/2, so this count must be integral and available at every k/spin.
All leading columns must have unit normalized occupation (relative tolerance
1e-12), and every remaining column must have exactly zero weight. Even tiny
positive smearing tails are rejected rather than silently discarded. Failure
is collectively propagated before determinant evaluation.

This check does not change frozen propagation, orthogonalization selection,
density or current weights: arbitrary nonnegative fractions remain supported
by those restoration interfaces. Non-prefix excited states, unequal spin band
counts and fractional occupation require another Berry observable/subspace
interface; the current insulating algorithm does not calculate those correctly.
Passing the occupation check is not proof of an energy gap or adiabaticity.
Default full-k Berry behavior is unchanged, not certified by this new gate.

Tests cover valid nonuniform k weights/spin channels, fractional spin weight,
non-prefix excitation, positive1e-300 tail, noninteger electron count,
insufficient bands, malformed weight shape and NaN. Full PBE builds, CTest3/3
and complete16-test DM suite MPI1/2/4 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-berry-occupation/.
Solver gate compiles but remains trajectory-unverified; no lock release,
INPUT change, material run, remote mutation or main merge.

## MD-block preparation and additional density consumers

Audit at25a7920d3 found another full-crystal charge average in
ESolver_KS_LCAO::before_scf, called at every MD block by the TD runner.
Its initial-density preparation now has an explicit nullable symmetry view:
the ordinary virtual wrapper passes the existing cell symmetry, while restricted
RT passes null. Only this density average is skipped; no global symmetry table,
Hamiltonian initialization or default wrapper behavior is changed. The existing
before_scf timer label is retained for timing-report compatibility. TD trial
restoration still runs after initialization. The runner branch and real solver
helper require an authorized multi-block trajectory for runtime acceptance;
component regression tests do not exercise that initialization chain.

Additional consumers are NOT certified by restored DMR alone:

- Base iter_finish passes representative DMK and kv to finish_dftu_lcao and
  deepks.delta_e. A future explicit density-view adapter must preserve paired
  full-DMK/full-grid and the same trial endpoint H/S where projections need it.
- ctrl_iter_lcao additionally passes representative Psi, band metadata, density,
  grid and Hamiltonian to EXX iteration completion and DeepKS label generation.
  Changing just its grid would create mismatched band/Psi/H dimensions.
- EXX prepare_exx_density calls full-crystal symrot_.restore_dm when symmetry=1;
  its startup builds crystal AO/ABFS rotations and real-space irreducible sectors.
  Thus injecting already restored full-DMK is insufficient: it could be restored
  again or receive forbidden crystal averaging. Density conversion, accepted
  first-iteration history, mixer layout and real-space EXX symmetry must be
  adapted together. Existing restricted HSE force remains explicitly unsupported.
- ctrl_scf_lcao receives representative state for optional end-of-step outputs;
  each requested observable/restart export needs a representation audit, rather
  than blanket substitution of accepted full-grid into the base solver.

The global pre-evolution lock remains while these support boundaries and real
solver integration gates are resolved. PBE four-observable and optional backend
acceptance are separate; none of these findings changes default full-k operation.

The PBE build and existing CTest3/3 plus16-test DM suite MPI1/2/4 pass after
the MD-block helper isolation. Those tests do not exercise before_scf runtime;
the branch is compile/code-review evidence only, with multi-block integration
verification still required. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-md-density-symmetry/.

### Tested density-symmetry view

The base preparation helper now calls module_charge::symmetrize_rho_with_view,
whose explicit null view leaves density untouched without changing symm_flag
or the crystal table; a nonnull view delegates to the unchanged original
reference interface. A production charge-module test uses actual serial PW FFTs
and a two-operation C2 crystal group for nspin1/2. Null view with even a null
basis preserves asymmetric rho and kinetic-density data while global symmetry
is enabled. Nonnull view really changes the asymmetric density and agrees with
the original reference interface within1e-12. The test is not a fake symm_flag0
only comparison and checks that group state stays enabled.

Full charge suite5/5, full PBE build, existing CTest3/3 and16-test DM suite
MPI1/2/4 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-md-density-symmetry-tested/.
This supersedes the prior missing focused-interface test boundary, not the
still-open full before_scf/multi-block/material runtime acceptance.

## Failed SCF is not a chronological propagation source

Restricted iter_finish now checks acceptance collectively before the legacy
force_save path can overwrite last-step Psi/H/S. An unconverged max-iteration
or density-oscillation exit throws; ordinary nonterminal trials continue.
The runner also guards after the SCF loop, before after_scf and field restart
output. This prevents silent propagation from an unaccepted endpoint even if
all physical output switches are disabled. Default full-k force_save behavior
is unchanged. Base iteration diagnostics may already exist when the guard
throws; it does not roll back all trial calculations or disk diagnostics.

The guard uses the AO-layout communicator and collective max reduction, not a
local early throw. Invalid iteration counts and rank-divergent acceptance are
rejected consistently. Tests cover continuing/accepted/terminal/max1 trials,
early oscillation, invalid counts, single-rank oscillation/invalid metadata and
rank-divergent convergence (MPI2/4). Complete17-test DM suite MPI1/2/4,
CTest3/3 and full PBE build pass. The first MPI test build missed an explicit
parallel_reduce include; fixed without changing references, failed receipt kept.
Final receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-scf-acceptance-consistent/.
Solver hooks compile; this does not exercise a real failed material SCF or
certify optional consumers. Global evolution lock/main unchanged, no science.

## New-run initialization clears propagation selection and owned history

before_all_runners now additionally resets the fixed occupied set, electronic
step and restart-done flag, current density frame, diagnostics stream, old
last-step Psi/H/S and common-phase tensors, owned TD/moving-gauge/current
operators and tensor backend defaults before selecting the new backend.
The TD static published pointer is cleared only if it points to this owner's
old TD object. The normal runner clears its velocity pointer after deletion,
so later reinitialization cannot double-delete a completed-run operator.
Ordinary MD blocks do not enter this reset boundary; accepted/trial source
version clocks remain monotonic. Existing startup restart-step translation is
retained (TD_info sets estep_shift from the new field manager's restart step).

Previously resetting only the new restored-state caches left an old ready
occupied selection and physical step active across runs. FixedOccupiedSet now
has an explicit reset, tested for old non-prefix/tiny-weight selection removal,
new k/band layout capture, rejection of old layout, repeated resets and recapture.
This repairs repeated initialization for both modes; a first ordinary full-k
initialization and ordinary per-block propagation use the same initial values.

Full PBE build, CTest3/3, complete17-test DM MPI1/2/4 and occupied-selection3/3
pass. Receipts: analysis/symmetry-main-integration-20261007/endpoint-fold-reinitialize/.
The focused test verifies occupied-set lifecycle, not full repeated solver,
GPU-to-CPU transition, restart trajectory or operator-destruction runtime.
These remain explicit integration gates; no scientific run or main merge.

## Experimental basic-consumer runtime gate

The unconditional pre-evolution lock described above is now replaced by an
explicit consumer-support gate. This supersedes those historical lock statements,
not their unverified material and optional-backend boundaries. The opt-in basic
semilocal path can enter electronic evolution with trial full-grid density and
accepted full-state Berry, force and current consumers connected. The default
td_kpoint_symmetry=false path does not enter this gate and retains its choices.

The gate rejects actual enabled EXX, DFT+U, DeepKS, RDMFT/DeltaSpin, stress,
unsupported restart or matrix/wavefunction initialization, unsupported current
selectors and the listed optional physical exports lacking full-state adapters.
It checks actual EXX enablement after base initialization, not just a functional
name. Rejection is collective; it does not supply any missing backend adapter.
Geometry, occupation and SCF acceptance checks remain active at their runtime
boundaries. A null consumer rejection means implementation support only, not
an insulating gap, adiabaticity, covariance or physical accuracy certificate.

Full PBE build, CTest3/3, complete18-test DM suite MPI1/2/4 and INPUT metadata
tests pass in endpoint-fold-basic-runtime. The new support test covers the
basic positive path and representative incompatible choices, not every optional
export or an actual solver trajectory. Generated INPUT descriptions now state
this experimental availability instead of the unconditional development stop.
Receipts: analysis/symmetry-main-integration-20261007/endpoint-fold-basic-runtime/.

Full solver initialization, multi-block propagation, material F/J/P accuracy,
current-polarization closure and net speed remain required acceptance gates.
No new material calculation, HSE adaptation, production binary or main merge
is authorized or implied by removal of the development lock.

## Nonfinite restoration sources are rejected before distributed multiplication

The shared full-order restoration validator now checks real and imaginary parts
of every local input block and sewing matrix. It rejects NaN/Inf collectively
before either density or wavefunction distributed GEMM. Dimensions and finite
occupation weights alone did not previously exclude corrupted matrix values.
This applies only to the new unitary restoration interface, not legacy full-k
propagation or the ordinary crystal restoration algorithm.

The new two-spin production-DM fixture injects NaN in density or Inf in a
coefficient on one BLACS rank. Both assertions fail against the previous code
(no exception), and pass after the fix on MPI1/2/4. It additionally rejects a
single-rank stale sewing generation and negative weight. Full PBE build,
CTest3/3 and complete19-test DM suite MPI1/2/4 pass. Receipts:
analysis/symmetry-main-integration-20261007/endpoint-fold-finite-source-before/
and endpoint-fold-finite-source-fixed/. These are matrix/interface contracts,
not evidence that a material evolution remains finite or physically accurate.

## Rank-local sewing invalidation uses a collective generation on rebuild

A local cache invalidation increments that rank's generation. Previously the
collective rebuild then incremented each local clock separately, so matrices
were rebuilt on all ranks but generation tags differed. The real geometry/cache
test reproduces this on MPI2: rank0 reports3 and another rank reports2 after
one local invalidation of generation1. Its strengthened assertion fails before
the fix and passes after it on MPI1/2/4.

The restricted rebuild now advances the maximum generation across its existing
world communicator and publishes that one value on successful construction,
with a generation overflow check. Cache hits retain the clock; failed builds
still invalidate the hit key. Ordinary cal_Ms/full-k behavior is unchanged.
Full PBE build, CTest3/3, DM19 MPI1/2/4 and actual sewing11 MPI1/2/4 pass.
Receipts: analysis/symmetry-main-integration-20261007/endpoint-fold-sewing-clock-before/
and endpoint-fold-sewing-clock-fixed/. No material or main acceptance follows.

## Production geometry/Fourier eigenproblem corrects restoration orientation

The first authorized MoS2 short pair failed material acceptance: full-k completed
32steps, but restricted initial GS differed by -0.7754417eV and Berry rejected
Gaussian smearing tails before propagation. Neither issue is resolved by a
successful build. Raw runs are preserved; no retry or main merge is implied.

A new regression constructs real sewing from two s centres at0 and.5 with x
reflection, distinct return lattices0 and-1, no atom exchange, and no TR. It
builds an independent reflection-invariant real hopping H01(R=0,-1)=1 and
Hermitian reverse pairs in actual HContainer, plus nonorthogonal S=I+.15H,
then calls production folding_HR at k=.23 and -k. The restored wavefunction
must satisfy the target generalized eigenproblem, not just regenerate its own
density consistently. Previous M^T restoration fails with element residual3.08537;
the failure receipt is endpoint-fold-covariance-before/ctest.log.

Under these production phase signs, C_full=M^dagger C and thus the stored
conj-first Q transforms as M^T Q conj(M)/m. Restricted wavefunction GEMM now
uses dagger; restricted stored-density kernel uses transpose and conjugated
sewing. Generic crystal restoration, default full-k and INPUT behavior remain
unchanged. The test also checks restored Q against an independently constructed
target-k eigenstate. Previous synthetic DM oracle/complex wavefunction expectations
and synthetic EDMK H/S endpoints are updated from this physical covariance
contract, not merely to force numerical agreement. The intermediate fixed stage
retains failures showing that old EDMK tests assumed the superseded orientation.

Full PBE build, CTest3/3, complete DM19 MPI1/2/4 and actual sewing12 MPI1/2/4
pass in endpoint-fold-covariance-aligned/. Historical sections using T=M^T
are superseded for their interpretation of geometric sewing, not for the
general algebra that a compatible T transports H/S/EDMK together. EDMK's
stored-density formula itself is unchanged.

The physical regression covers fixed-atom two-centre s orbitals and complex
return phases with nonorthogonal S; it does not verify arbitrary p/d rotations,
atom permutations, inverse operation routing or actual MoS2 H/S covariance.
The MoS2 energy difference has not yet been shown to disappear. These gates and
Gaussian/Berry occupation handling remain open before material/main acceptance.

## p/d Cartesian hopping and production star routing

Two further independent covariance fixtures use Cartesian real p/d polynomials
in the production harmonic ordering and build real hopping blocks proportional
to v(d)v(-d)^T, with a radial distance cutoff and l-dependent onsite terms.
They do not generate expected H from the sewing matrix. Production atom maps,
AO spherical rotations and Fourier folding are used on both k endpoints.
The first fixture exchanges y/z and swaps two atoms; the second is a four-centre
90-degree rotation around x with distinct return phases and non-self-inverse
operations. Both preserve the configured x-field/atom-centre condition.

The second fixture initially assigned its forward operation to a forward target
member and failed covariance by.056016; the diagnostic inverse operation gave
3.33518e-16. Source audit then confirmed KListIO::build_kstars and
FieldSymmetry::build_static_star_map both encode member*operation=representative,
not representative*operation=member. Therefore this was a fixture routing error,
not evidence requiring another production orientation change. The final fixtures
call actual build_static_star_map, assert the quarter-turn target's inverse ID3,
and use its generated IDs to construct stars and select sewing.

Full PBE build/CTest3/DM19 MPI1/2/4/sewing14 MPI1/2/4 pass in
endpoint-fold-covariance-pd-production-map/. Intermediate failures and routing
probe receipts are preserved. This extends independent H covariance coverage
to p/d mixing, atom permutations and this non-involutive operation with complex
phases. It is not exhaustive all-space-group, SOC, nonsymmorphic translation,
general-lattice, force/current covariance or material acceptance. No production
source formula, default full-k, INPUT or main change is part of this test extension.
MoS2 GS discrepancy and Berry/smearing gates still require actual validation.
