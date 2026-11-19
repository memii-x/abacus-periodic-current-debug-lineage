# Private RT baseline integration

This candidate starts from upstream `ebc79913134f314888b44c78e27edcac4555b5b4`.
It does not merge the legacy private branches or the experimental compensation
worktree. Existing scientific commits and their run identities remain unchanged.

## Occupation review fixes (2026-10-07)

With occupied orthonormalization enabled, the initial accepted GS previously
froze its occupations before LCAO TD's manual `ocp_set` was installed after the
first propagation. That could put an unpropagated newly occupied band in the
first density, then fail the next frozen-weight check. The solver now previews
the requested RT weights on a copy at GS acceptance and freezes that selection;
it installs the actual weights before every RT propagation trial. The density
builder no longer changes occupations after propagation. Default `ocp=false`,
the GS density, and the accepted GS H/S/EXX history are unchanged. This retains
the legacy occupation-quench convention, not a self-consistent excited-state
preparation; occupation labels remain attached to the propagated orbitals.

The selector accepts noncontiguous occupied columns without changing `nbands`.
All requested orbitals must already be present. Manual values must be finite
and nonnegative, checked both in INPUT and before fixed-weight writeback.
Negative smearing tails are incompatible with positive-weight orthogonalization;
the runtime capture rejects them rather than discarding them silently.

The propagation entrance rejects empty full H/S local blocks consistently on
the basis BLACS grid before solver endpoint folding. A selected CPU RHS block
may still be empty. Optional endpoint presence and invalid per-rank endpoint
metadata are also checked collectively. This is a fail-closed guard, not new
support for empty full-basis blocks, GPU configurations, or restart equivalence.
Gram/eigen/SVD distribution and the weighted-polar formula are unchanged.

Focused tests cover RT-only weight changes, excitation across an intervening
empty band, noncontiguous local/global k mapping, GS-copy preservation, negative
and NaN rejection, full-basis/endpoint collective rejection, and complex unequal
weights with feasible-unitary objective comparisons and density spectral moments.
These matrix/helper/entrance tests do not replace a full excited-state material
trajectory or a continuous-vs-restarted solver acceptance test.

## Local integration acceptance (2026-10-03)

### Material-input gate: missing RT Berry caller (2026-10-06)

The first MoS2 check-input exposed that only Berry serialization precision had
been ported; the upstream parameter gate still allowed only NSCF, and this
candidate had no RT caller. The user-approved P/J/F validation therefore adds
the narrow LCAO RT-MD exception and ports the owned Berry object, per-MD-block
integral initialization and accepted-step macroscopic-polarization call from
`2693557cc789028e89132a2824ccab817d790194`. Output uses the existing high-precision
running-log formatter and arrives after the solver selects endpoint A. Static
NSCF behavior, occupied-band Berry mathematics and link order are unchanged;
no Berry order-2/cache exploration is imported. Ordinary MD and PW RT remain
rejected by the new gate. Geometry-dependent integrals rebuild per MD block.

Five focused ReadInpTDDFT GTests pass, including the allowed/denied Berry cases.
An exploratory two-step 2x2 MoS2 run with 2 MPI x 3 threads exits zero and emits
three Berry/current/force frames and occupied-Gram diagnostic rows. Its source
was the uncommitted Berry patch on `8800d31565d9fa8de4e90f4c2f22cc2898bb5bc5`;
it is wiring evidence, not material accuracy acceptance. The initial attempt
failed before SCF because INPUT tokenized a resource path containing spaces;
the second uses no-space symlinks to the same hash-verified resources. The
separate ca5f reference lacks an RT Berry caller and is consequently a force/
current reference only; it must not be represented as a polarization baseline.

The original five migration units have local implementation and focused evidence:

| Unit | Authoritative source/evidence | Acceptance boundary |
| --- | --- | --- |
| Berry precision | `berryphase.cpp`; `test_berryphase_output.py` passes on the current formatter | Serialization only |
| Official HR/EXX foundation | `op_exx_lcao.cpp`/`.h` unchanged from pinned base; official `contributeHR` retained | No duplicate private EXX insertion or HR/Hk restructuring |
| HSE common density frame | `exx_lri_interface.hpp`, explicit `ExxDensityFrame` and owned snapshots; seven hybrid phase tests and HSE local smokes | Complex sHG RI; no new real-EXX or k-star feature |
| Common-phase endpoint average and endpoint H/S | Solver's owned per-spin history/refold, `prepare_arrival`, explicit EndpointMatrices through CPU/tensor; field/history/evolve entrance tests | `middle_hamilt.cpp` unchanged: endpoint average, not strict midpoint |
| Optional occupied-only normalization | Default-false registration, FixedOccupiedSet/compact RHS/Lowdin; parser, tiny-weight/empty/non-prefix tests and on/off smokes | Initial positive weights retained unchanged; weighted-threshold repair deferred |

## Exploratory fractional-occupation cadence and diagnostics (2026-10-04)

This uncommitted candidate extends the default-off `td_orthonormalize` path. It
still propagates the fixed set of columns whose initial accepted weights are
strictly positive; it does not impose a threshold or change density weights.
`td_orthonormalize_every` defaults to 2 and counts global electronic propagation
steps, not SCF trials or MD blocks. Selected-column propagation continues on
intervening steps without per-band normalization. The orthonormalization decision
is fixed for all SCF trials at the same electronic step.

For trial columns $C$, endpoint overlap $S$, $G=C^\dagger SC$ and fixed positive
weights $F=\mathrm{diag}(f_i)$, unequal weights use
$Q=C G^{-1/2}UV^\dagger$, where $UV^\dagger$ is the unitary polar factor of
$G^{1/2}F$. This minimizes the weighted metric displacement of columns subject
to $Q^\dagger SQ=I$; equal weights retain ordinary Lowdin. Scaling all weights
at one k point changes neither the transform nor the selected set. No inverse
occupation is taken, so arbitrarily small positive smearing tails remain in the
subspace, though the additional SVD adds cost.

### Distributed occupied-matrix decomposition (2026-10-05)

For the 2026-10-06 material validation, solver diagnostics reuse the existing
world-root/output-directory reads shared with field-file preparation, reducing
the global-reference count by two. Propagation receives the diagnostics stream
only on the process that owns its open file; no extra rank lookup is needed.
The `fstream` header owns the solver's file stream and the occupied-kernel header
defines the value diagnostics/settings passed through evolution. These are the
necessary header dependencies reported by the staged governance check.

The MPI selected-column adapter now follows the legacy distributed Lowdin
design (`41d110bfe4e430e7e8c87df514cd71b2bf584a8d`, `norm_psi.cpp`): its
selected Gram matrix stays block-cyclic throughout Hermitian symmetrization,
`PZHEEVD`, spectral reconstruction and coefficient correction. The legacy
grid-global workspace maxima are retained. Unequal occupations keep the same
weighted polar formula above and use `PZGESVD` with distributed singular
vectors, followed by distributed GEMMs. The selected Gram and transform are
no longer gathered onto a BLACS root. Diagnostic extrema and sums use the
same BLACS grid, including reversed grids whose root is not world rank zero.
Exactly zero local row/column blocks are valid. Serial/tensor-LAPACK paths
continue to use their dense kernels; the GPU host adapter has no fresh device
validation. Packing and scattering arbitrary selected columns still use
per-column redistribution. No end-to-end performance result is claimed.

Fresh local np4 tests compare distributed results against the LAPACK reference
on reversed row, column and 2x2 grids, including block size larger than the
selected set, one selected column, tails of `1e-30` and `1e-300`, diagnostic
agreement and collective rejection of a nonfinite Gram without writeback.
The six full selected-propagation entrance tests pass on basic np4 and HSE np2;
the four distributed-kernel tests pass on np4 in both builds. Both full
executables build successfully, and the occupied-kernel, distributed-kernel,
fixed-selection and selected-propagation CTests pass 4/4 in each build. Tests
use `OMP_NUM_THREADS=1`; only the legacy unit-test MPI launches use
`--mca orte_allowed_exit_without_sync 1`. `git diff --check` and the governance
checker (`python -X utf8 tools/03_code_analysis/agent_governance_check.py`) pass.
No INPUT behavior changes in this slice, so its generated parameter documents
remain those from the preceding diagnostics update.

These local WSL Release builds use GCC 11.4.0 and OpenMPI 4.1.2. Basic disables
LibRI/LibXC/OpenMP/ELPA; HSE enables LibRI/LibXC/OpenMP and disables ELPA. Both
report `v3.11.0-beta10`. Source is the dirty/uncommitted candidate
`codex/official-rt-baseline-20261002` based on
`ca5f80908b05fcd681ebf44d73d58a96f4b36f1c` in the private lineage repository.
There is no new remote branch SHA verification, material run or INPUT identity
for this slice. Preceding binary hashes and material outputs remain associated
with their earlier source.

| Local executable | SHA-256 after this slice |
| --- | --- |
| `/tmp/rt-official-baseline-20261002-cmake/abacus_basic_para` | `d42348ce7750e72d813bec1ccbc902f7bf318eadd61108a9d2f3ee87c816e8d9` |
| `/tmp/rt-official-baseline-20261002-hse-cmake/abacus_std_para` | `889aca5e785b33a80dad9ed5f20e943d9c73c529f0ca12436a103f401a6921ba` |

`td_orthonormalize_diagnostics` is default false. When enabled, only world rank
zero writes `OUT.<suffix>/td_orthonormalization_diagnostics.tsv` with one
tabular `raw` row per nonempty selected k point and SCF trial, including skipped steps; corrected
steps also write a `repaired` row. Fresh runs truncate the diagnostic file;
MD restart appends. `max_diag`, `max_offdiag` and `fro` refer to
$G-I$; `weighted_fro` weights each element by $f_i f_j/f_{\max}^2$;
`delta_electrons` is $\sum_i f_i(G_{ii}-1)$ using the frozen ABACUS k-weighted
occupation. The diagnostic uses the same arrival-endpoint $S$ as correction in
sHG. It adds Gram construction and BLACS communication; it does not alter the
coefficients on skipped steps. This measures numerical defects, not force/Berry
accuracy or optimal correction cadence. The previous binary hashes and smokes
below predate this candidate and cannot be rebound to it.

Fresh current-source basic/HSE full executable builds pass. HSE RT/RI CTests
pass 11/11; basic RT/field/MD pass 12/12. Input help/parser passes separately in
both builds, HSE field tests also pass. EvolveSelected's six tests pass on basic
np4 and HSE np2 with real BLACS grids and tensor-LAPACK gathers. The shared
legacy MPI fixture lacks Finalize; only these unit launches use its documented
OpenMPI exit-without-sync option. Production launchers do not use that option.
CLI version, default-false help and a fresh valid HSE `--check-input` pass.

The unrelated full `MODULE_IO_input_test_para` fails at its unchanged ParaRead
fixture because INPUTs requests genelpa and these builds disable ELPA. This is
not reported as a passing full IO suite; fixture/reference and build options were
not relaxed. The independent new switch parser test is passing. Whole-candidate
governance has no blockers; necessary owned/header-template dependencies and
the net-zero legacy global-reference move are explained in the slices below.

Binary identities after the help-only rebuild (not new material outputs): basic
`906b08f8731c4f20fe9a8c6c1ae61622dd8904309c9003d583639b651783ced9`, HSE
`c21dff2da88a843592913051bb2b014b8db25faf6c24580edd56b27008436265`.
Earlier material output identities are retained separately in the project
submission README; never rebind those outputs to these rebuilt executables.
Help/YAML/Markdown now explicitly distinguish sHG arrival-endpoint S from
current Hamiltonian-frame S in other gauges; this is a documentation correction,
not an algorithm/default change. Generated docs differ only in this description.

This accepts local candidate integration, not a formal scientific release,
all-backend/all-INPUT compatibility, timestep accuracy, connection-free physical
band energy or F/P invariance. GPU/moving-lattice/file-stage-A/EXX symmetry
crossings and full restart extension remain the explicitly documented boundaries.
Experimental compensation, occupancy-threshold changes and remote science were
not imported. The candidate must stay separate from main; push/remote full-SHA
verification, formal binary provenance and promotion require a separate gate.
Historical slice notes below are chronological receipts; their superseded
"not yet wired" statements are not the current local implementation status.

## Current image-sewing integration status

This section supersedes the historical no-production-caller/crossing-guard
statements below. The sHG runner now prepares owned history, current/saved C,
conjugate-first DMK and accepted EXX buffers before `before_scf`. It restores
psi cursors after preparation, collectively rejects failures, then commits the
prepared state. Each source uses its own accepted endpoint A; history keeps its
own chronological E. CPU fixed-lattice analytic-field crossings are implemented;
GPU, changed lattice, stage-only file A and EXX symmetry reduction fail closed.
This does not certify physical moving-ion accuracy or restart restoration.

The official MDCell path wrapped positions without populating UnitCell's legacy
`boundary_shift`, so the initial crossing-working-001 runs never exercised sewing.
`MDCell::wrap_owned_positions` now records exact signed integer translations
indexed by global atom identity before wrapping. Repeated output synchronization
retains the same event without accumulating it; the next position update clears
it. CommunicationDomain's explicit communicator sum wrapper joins rank-local
events without assuming MPI_COMM_WORLD. This is geometry metadata, not a hidden
RT workflow switch. Existing MD displacement/velocity synchronization is retained.

Local exploratory crossing-working-002 PBE np1 and HSE np2 both emit
`RT_IMAGE_SEWING accepted_step=4 nks=1`, terminate with exit 0, and have nine
converged SCFs and nine finite current records. The event occurs after nonzero A
has accumulated (analytic y-field 0.016 V/angstrom). Input, binary and log identity
receipts are in the project submission README; these binaries were not pushed or
released. Basic full build and HSE full build pass; basic CTest image/history/
endpoint/MD_verlet passes 4/4. The new MDCell test checks signed multi-cell wraps,
exact boundary, repeated sync and clearing at the next update. Additional pure
image invariance, multi-k material, unsupported-path failure and restart tests
remain gates; finite current and exit 0 are only engineering acceptance.

Header utility is needed for the explicit move commit; no INPUT behavior/default
or metadata changes are introduced by this slice. MPI is used only inside the
communication wrapper, not by new cell/solver orchestration.

The coupled history regression now calls both production H/S folding and C/DMK
transport on a complete two-atom nonorthogonal model with two distinct occupied
weights. Six history GTests pass in both builds. Matching endpoint and stage A
are tested separately: the Gram matrix, directly reconstructed weighted DMK and
connection-removed density-weighted H expectation are invariant. Keeping the
connection term produces a detectable different expectation (negative control).
This tests a pure image at one state, not full time-discrete gauge covariance,
atomic forces, Berry polarization or material accuracy.

Restart inspection: field/WFC input loading does not restore accepted HR/SR,
its chronological E or FixedOccupiedSet. On the first propagation,
`hamilt2rho_single` validates occupations and requests preceding accepted
history before an SCF could capture it. No restore/bootstrap entry exists for
that state. Restoring field/WFC alone therefore is not accepted sHG restart.
Any follow-up must bind source step, source A/E, ion representative/topology,
weights and EXX snapshot together, then compare split/uninterrupted trajectories;
do not silently synthesize zero/arrival-stage H as preceding accepted H.

An additional HSE np2 local smoke changes only KPT to Gamma 2x1x1, with
confirmed k=(0,0,0)/(0.5,0,0), weights 0.5. It emits accepted_step=4/nks=2
sewing, exits 0, and records nine converged SCFs/nine finite currents.
The runtime executable is unchanged from the 36bb1dd production build; the
subsequent coupled-invariant commit changes tests/docs only. This expands
nonzero Bloch phase/multiple-k call-path coverage, not trajectory accuracy.

## Integration slice 1: Berry output precision

Ported from private commit `b1d30274342b788d7483f58a3689db5e9980951c`.
The upstream formatter still uses seven fixed decimal places, which rounds
sufficiently small nonzero polarization components to zero in textual output.
Use scientific notation with fifteen fractional digits for polarization, modulus
and all three Cartesian components. Delimiters and units are unchanged.

This changes textual serialization, not the Berry algorithm, current, propagation
or INPUT behavior. Parsers limited to fixed-decimal numbers need to support
scientific notation. No INPUT documentation regeneration is needed.

Verification: run `python3 tools/03_code_analysis/tests/test_berryphase_output.py`
with a C++11 compiler. The test compiles the production formatter body in an
isolated harness using the real Vector3 header. It checks signed small values,
modulus, zero, delimiters and numerical round trips. It fails on the unmodified
upstream formatter and passes after this port. This is not a full ABACUS
translation-unit build, Berry integration test or material validation.

The test is a standalone tooling script, so it adds no CMake source target or
header dependency to production code. It does not duplicate the formatter body.

## Remaining gates

### Explicit EXX density metadata and accepted snapshots

The LCAO solver now passes `ExxDensityFrame` explicitly through each-iteration
EXX initialization, `ctrl_iter_lcao`, EXX iteration finish and outer-loop updates.
Ordinary SCF supplies a disabled frame. RT sHG records the field-manager phase
used by its current DM reconstruction and the electronic step; no EXX routine
has to infer that source tag from the requested Hamiltonian stage.

The accepted RT EXX snapshot owns a deep vector copy of DMK plus its source tag.
It is captured only after the final EXX-adjusted SCF acceptance, never from the
max-iteration force-save path. Invalid/nonfinite/backwards frame captures leave
the existing snapshot untouched. A focused GTest verifies independent data and
frame ownership; the helper suite now has six passing GTests.

This interface/snapshot slice intentionally does not switch EXX to common-frame
mixing yet. Its tag follows the existing stage-frame density reconstruction;
physical endpoint frame tagging must change with the later endpoint H/S and
wavefunction-frame repair, not by relabeling unchanged coefficients. The old
`dm_last_step` route remains active until the common-frame path consumes the
independent snapshot. There are no new INPUT defaults or switches in this slice.

Verification: the HSE+OpenMP full executable build passed before this interface
slice (SHA-256 `e8effb1b76bafd3e3497a9380f80a36292756d1139a7d99a56f68641593bd595`).
The modified HSE executable then rebuilt successfully (SHA-256
`18736b724df304c69f1995a7d0b38db7e4c93869d79854c07828f8a701c6b0f5`), and
the focused CTest passed 1/1 with six GTests. These are local exploratory builds
with the previously documented WSL embedded-Git limitation, not material or
runtime call-path acceptance. The modified non-HSE executable also rebuilt
successfully, SHA-256
`0828669d12d2ea679ad9e4531d9a50530862739960554fb37c4f95dec6a6171d`.

Header rationale: the snapshot owns a concrete frame and nested vectors; its
template needs the complete data definitions. The base solver and I/O entry
headers only forward-declare the frame. No new `.hpp` is introduced; the existing
EXX implementation header is updated because that is the upstream template path.

### Selected-column Lowdin kernel (historical preparatory slice)

The new occupied_lowdin dense kernel ports the positive Hermitian inverse-square
root algorithm used in the legacy occupied-subspace implementation (5a96e82e),
with explicit S, coefficients, selected column indices and safety floor. It
computes C_occ <- C_occ (C_occ^dagger S C_occ)^(-1/2), supports non-prefix column
sets and commits corrected coefficients only after successful validation and
diagonalization. Unselected columns remain bitwise unchanged. Singular/nonfinite
metrics or duplicate/out-of-range selections throw without modifying coefficients.

Two GTests verify a complex nonorthogonal metric with multiple selected states,
non-prefix selection, unchanged empty-band columns, empty selection and invalid
metrics. Non-HSE focused CTest passes1/1; HSE kernel/storage/history/phase CTests
pass4/4, and both complete executables rebuild. This kernel is not yet called by
propagation; no INPUT switch/default or smearing/occupation semantics change.
It is a reusable numerical unit, not occupied-only runtime acceptance. The
previous Si2 smoke used the previous binary hashes, not these new builds.
The new exploratory HSE executable SHA-256 is
`41e2bba65916242c2127800c55cd44c7e242a6eb027269096c84e5b7c514ca54`;
the basic executable SHA-256 is
`37fa38c424668adf5089fd05d544744b58e41e036aee9cd849183e91f295f2e5`.

Next route explicit fixed per-k occupied index sets through the solver/propagator,
implement the distributed/GPU adapter without silently falling back to diagonal
normalization when enabled, and register a default-off INPUT with generated docs.
No weighted occupation threshold is introduced: truncating tiny smearing weights
remains deferred, and freezing a set must not silently alter density weights.
Normalization must also use the verified endpoint metric, not merely the
propagation-averaged metric. These integration requirements remain open.

Header rationale: public inputs are vectors of complex numbers and indices only;
LAPACK, validation and matrix operations stay in the cpp. No solver/parameter or
MPI dependencies are introduced.

### Distributed selected-column adapter (historical preparatory slice)

The gathered small-matrix implementation below is historical; the
2026-10-05 distributed occupied-matrix decomposition above supersedes it.

occupied_lowdin_parallel uses the existing BLACS/ScaLAPACK interfaces to pack
only selected columns, form their Gram matrix, gather that small matrix on grid
coordinate (0,0), distribute its inverse square root, and transform/scatter the
selected columns. Full S and full C are never gathered. The dense kernel is
reused with an identity coefficient matrix to construct the inverse square root.
Selection and descriptor metadata must be consistent across participating ranks.
Failure status is broadcast on the BLACS grid before coefficient writeback;
world rank zero is not assumed to be its root. Ranks with no local elements
retain sentinel storage. Parallel_2D::set's return value flags zero local size,
not a descriptor failure; the adapter must not reject such ranks.

Two GTests compare local results against the dense kernel on reversed row and
column grids, including non-prefix selection, bitwise-unchanged unselected
columns, empty selection, duplicate rejection and collective metric failure.
Non-HSE four-process and HSE two-process runs pass; reversing the map places the
BLACS root on the last world rank. Single-process CTests pass in both configs.
The shared historical fixture's gridexit is now conditional on a valid context:
its 1x1 grid excludes other ranks, which previously aborted after assertions.
The first four-process attempt also exposed the misread set() return flag; it
was stopped and corrected before the successful rerun. Neither failed attempt
is counted as acceptance.

Reproduce the multi-rank checks with OMP_NUM_THREADS=1 and
`mpirun --mca orte_allowed_exit_without_sync 1 -np 4
<basic-build>/source/source_lcao/module_rt/test/MODULE_LCAO_occupied_lowdin_parallel_test`.
The MCA option accommodates the existing harness's commented MPI_Finalize;
no production MPI lifecycle or new direct MPI calls are introduced. This is a
test-harness limitation, not a license to bypass runtime exit errors.

Both complete executables rebuild, but this adapter has no propagation caller
or GPU runtime acceptance yet. No INPUT behavior or default changes here.
Exploratory executable SHA-256: HSE
`634bd1ea5a5e7985f6ac2b7c59fae7e59473ad245b6a99094ca08ba4e78f48f1`;
basic `49d41d47890305175c68d62968e7ee513732a3f2c5df1c56b57395e9b324134f`.
Header rationale: complex/vector declare explicit inputs; Parallel_Orbitals is
forward-declared. BLACS, layouts, gather helpers and validation remain in cpp.

### Opt-in production wiring (current incremental state)

The default-false td_orthonormalize INPUT now reaches Evolve_elec and both CPU
and tensor evolution functions explicitly. False calls the original normalization
with its propagation-averaged metric unchanged. True calls selected-block Lowdin
with the current Hamiltonian-frame S before band-energy evaluation. The CPU path
uses distributed selected-column Lowdin. Device tensors use an explicit host
adapter; this is not a device-native speedup. LAPACK tensors verify the existing
single-world-grid/root constraint and broadcast diagonalization failure before
writeback. CUDA execution is not tested by these CPU builds.

FixedOccupiedSet captures only on true initial SCF acceptance, keeps all strictly
positive weights (including 1e-300 in its test), excludes exact zero weights,
and validates identical weights/layout before each propagation. No weighted
threshold, density-weight replacement, nbands override or smearing change is
introduced. Empty local k occupations are valid. Changing weights is an explicit
error; this is not a silently refreshed selection at an MD boundary.

The subsequent selected-RHS slice packs only the fixed occupied columns into
temporary descriptors on the same basis BLACS grid, calls the original CPU or
tensor propagator with that smaller RHS count, then scatters only those columns
and their energies. Arbitrary non-prefix selections are supported. Empty sets
return without propagation or writeback. Excluded columns/energies and the
previous-state coefficients are preserved; compact-block failures do not scatter
partial results. CPU propagation temporaries now have automatic ownership on
exception paths. False still uses the original all-band path.

Distributed tensor execution is rejected without initialized GPU/cuBLASMp
resources; empty local occupied device RHS blocks are also rejected consistently
on all grid ranks. Those existing device kernels are not silently replaced with
normalization-only execution. CPU/LAPACK tensors are tested; CUDA is not.
Current Hamiltonian-frame S is not called a verified physical endpoint metric:
endpoint coefficient/source-frame repair remains a separate outstanding gate.

Both complete executables build. Basic fixed-set/kernel CTests pass3/3 and the
input-help suite including the new real registration/parser test passes1/1.
HSE fixed-set/kernel/source-phase CTests pass4/4. The broad input fixture still
requires genelpa and fails on this ELPA-disabled configuration; it was preserved,
not relaxed. The dedicated test checks default False, metadata and true/0 parsing
through public registered Input_Item callbacks without access hacks. CLI help and
--check-input pass for the new valid Si2 input. Generated YAML/Markdown contain
only the new parameter (regenerated from HSE binary and existing docs script).

Exploratory binary SHA-256: basic
`d2240a49554a4f54115f957dace120c1b70a5ebff90caa2a0dc39c99a73c5785`;
HSE `939ecb9c490304039e0bf502ae6ea03535cf102f6723b3712d4633e3e8b93ad6`.
At clean source 71f47177b1e0cc4383c22751ffaed323eca740a0, local Si2 on/off
smokes (nbands6, fixed smearing, four occupied/two empty) completed with five
accepted SCFs and five finite current records each: PBE np1, HSE np2, all CPU
ScaLAPACK. Enabled logs report selected4/bands6/current_HS_frame; disabled logs
have no Lowdin marker. Each on/off pair differs only by td_orthonormalize.
These smokes do not establish tensor/GPU, timestep accuracy, empty-band
nonpropagation or physical endpoint-frame acceptance. Canonical outputs are
project data/official-rt-baseline-local-smoke-20261002/*-ortho-*-71f47177-001;
INPUT/output identities are in the associated submissions README. Older Si2
outputs remain bound to their original source and binary identities.

Header rationale: the solver owns a concrete FixedOccupiedSet; its header owns
vector data, and evolve_psi declares a vector selection. No new PARAM/GlobalV
control, direct MPI call, default argument or .hpp dependency is introduced.

Selected-RHS verification: both complete executables rebuild; basic selected-set,
Lowdin, history, storage and propagator CTests pass 7/7. The new actual
evolve_psi/evolve_psi_tensor entrance suite has three single-process GTests:
non-prefix selection, current versus averaged S, empty/invalid selections,
unchanged excluded columns/energies and failed occupied Gram with no compact
writeback. The two distributed CPU cases also pass on reversed BLACS row/column
grids with basic np4 and HSE np2, including zero-local RHS columns on np4.
The dense tensor test runs on one process only, not on those MPI reruns.
The shared legacy test harness still uses its documented OpenMPI exit-without-
sync option; no production MPI lifecycle change is made. H=0 is intentionally
used for the exact coefficient oracle, so these are call-path/selection tests,
not nonzero-field material-accuracy acceptance. New local material smokes,
endpoint/sewing repair and GPU validation remain outstanding.

Exploratory selected-RHS executable SHA-256 (built before this local commit,
not a published scientific build): basic
`dc9e72abaa2fdc615024b1dac71231c5cb2ac936dede2a13d82b8956d3e67d12`;
HSE `a439a28530557c323db086a6104cb7897668a55cc13410807c4db012c117c29c`.
The regenerated INPUT documents and CLI help describe selected-only propagation;
only td_orthonormalize description changed. Older run hashes above are unchanged.

At clean f466f498a8593eb8cb96faa1336820289af6cbe5 the same four Si2 on/off
inputs were rerun in fresh canonical data directories. Each returned exit zero,
five accepted SCFs and five finite current records. Enabled cases report20
CPU compact RHS4/total6 calls; disabled cases report none. Each current file
matches its corresponding 71f hash exactly for this short engineering trajectory.
The source-entry tests, not the markers alone, establish excluded-column
preservation. Full run/binary/input/output identities are in project
submissions/official-rt-baseline-local-smoke-20261002/README.md, section f466f498.
No scheduler/remote job or scientific accuracy acceptance is implied.

### Endpoint migration contract: inspected, not yet wired

The existing local stable snapshot is d862dd86693234f7e3bbf51e2961cbaa44702fb3;
its endpoint H/S repair source commit is
da4918481ee7ad1589ebe644eae74318974eff5c. That repair folds current bare HR/SR
at the arriving endpoint phase before CPU normalization and band-energy
evaluation. Its EndFoldArgs carries only double HR and is passed only by the
CPU caller; it is not a complete portable endpoint implementation.

Current candidate evidence: TDFieldManager integrates an interval and supplies
its endpoint-average A_prop (or a file-provided stage sample). Overlap folds
SR at A_prop; weight_dm_rho and current_density_frame_ also use A_prop.
TD_pot_hybrid adds the E-dependent connection contribution to HR. Therefore
current HR must not be casually renamed a physical GKS Hamiltonian, and current
S must not be casually renamed endpoint S. A sample-only A file does not define
the missing endpoint values. Also runner calls prepare_interval(totstep,totstep)
including the ground-state slot: the relation between field interval, propagated
coefficient index and output time must be verified before changing source tags.

Migration requirements already within the approved baseline scope:

1. Keep propagation H/S at the common propagation phase; supply a separate
   explicit endpoint matrix pair to post-propagation normalization/energy.
   Fold from current HR/SR without changing the propagation operator's buffers.
   Support real and complex HR, per-spin storage and local/global layouts.
2. CPU and tensor consume the same declared endpoint pair, including recursive
   occupied-RHS calls. Avoid the old double-only dynamic cast and default pointer
   argument. Invalid/missing endpoint metadata must not silently use stage S.
3. Build DMR and accepted EXX source-density history using the phase belonging
   to accepted coefficients, not merely the phase used to assemble propagation
   H/S. Keep source and destination phase maps independently owned.
4. Verify the moving-basis generator convention first. Midpoint evaluation of
   its ODE can already return endpoint coefficients; do not add a separate
   coefficient remap simply because the generator was evaluated at a midpoint.
   If an actual additional representation change is required, specify its map
   and density/metric covariance before inserting it. Lowdin normalization alone
   does not prove representation equivalence.
5. Resolve field/sample time labels and file-A/restart semantics explicitly;
   test distinct stage/end metrics and nonzero Hamiltonians, both normalizers,
   occupied packing, accepted-density tags and forward chronological history.
   Old trajectories are not retroactively certified by a helper test.
6. Periodic-boundary sewing remains a separate acceptance gate; retain its
   existing fail-closed guard until HR/SR/density/coefficient transformations
   and both storage backends are checked together.

These are implementation/verification boundaries, not a claim that endpoint
handling has been completed or that a new coefficient-transport algorithm is
approved. Next port the known endpoint matrix separation through explicit
interfaces and test it, then wire the matching density/frame/time semantics.

### Explicit post-propagation matrix interface (implemented intermediate slice)

EndpointMatrices now borrows a local block-cyclic H/S pair with the same complete
descriptor and local shape as the propagation basis. Evolve_elec accepts an
explicit optional per-k vector, validates its cardinality and forwards each
pair through CPU/tensor and compact occupied-RHS recursion. All arguments are
explicit; there is no default argument, new global read or Hamiltonian dynamic
cast. The existing solver calls deliberately pass nullptr in this intermediate
commit: construction from arriving-endpoint field/density metadata is not yet
wired, and no physical endpoint acceptance is claimed.

When a pair is provided, CPU Lowdin or original per-band normalization consumes
its S, and band energies consume its H. Tensor propagation keeps its stage
temporaries until U has been applied, then uses the pair for normalization and
energy; LAPACK gathers the local endpoint matrices separately to the compatible
world-root BLACS grid. Partial pairs or descriptor/shape mismatches are errors,
not a fallback. Null pairs preserve the existing behavior. Borrowed matrix
storage must outlive the call and be supplied consistently across the grid.

The entrance suite now has six GTests, all passing on basic np1/np4 and HSE
np1/np2. The endpoint oracle uses a distinct end S=3*S_stage and nonzero
H_end=2*S_end, with zero propagation H and distinct previous S; it checks both
Lowdin and per-band normalization, energies, non-prefix compact writeback,
empty selections, invalid endpoint layouts and failed occupied Gram. CPU uses
reversed BLACS row/column grids. Tensor LAPACK now also runs on the full MPI
grid, directly exercising endpoint gathers rather than skipping multi-rank
cases. Both complete executables rebuild; HSE occupied CTests4/4 pass. CUDA
device execution and physical field/density semantics are still unverified.

Exploratory precommit SHA-256: basic
`0fa1220f823d36b58e3df3f209503793e4a0e5866fda2d068ce49a1a8c229b3f`;
HSE `0b7748e56c572262d6faf2f01d364860d4bc984a1898af6994cab95f91d45527`.
No INPUT behavior is changed in this interface-only slice, so no generated
parameter-document change is required. Next wire an independently owned endpoint
pair provider and the matching accepted-density/source phases together, then
run fresh local smokes; the preceding f466 outputs keep their original hashes.

### Arrival-field timeline provider (implemented, solver wiring pending)

TDFieldManager now has an explicit prepare_arrival(q) entry, matching the local
stable td_field_time::make_interval contract: q=0 samples the initial state
without integrating A, q>=1 integrates [(q-1)h,qh], and td_tstart/td_tend gate
the arriving step q. The existing prepare_interval API and its left-step gating
are unchanged for other callers. Both entries share the integration implementation;
callers must use one timeline convention consistently. The LCAO runner is not
switched in this isolated slice, so its existing behavior is still unchanged.

A_state_ha returns the integrated right endpoint for generated fields. File
stage samples use an explicitly documented legacy alias A_state=A_prop, as in
the inspected stable snapshot; no independent physical endpoint can be inferred
from those samples. Raw A_left/A_right getters still reject file samples.
Restart validation now accepts the initial arrival state (q=0,left=-1) while
preserving the existing three-row format and other consistency checks.

Two new tests cover initial no-integration, first/subsequent arrival increments,
idempotence, end gating, initial and running restart continuation, and explicit
file-sample aliasing. Basic and HSE full executables build; each field/potential
and endpoint-entrance CTest pair passes2/2. The solver/density provider patch
attempt did not apply due to context mismatch and changed no solver files.
Next connect this timeline with independently owned endpoint H/S and density
phase maps as one validated solver change; do not mistake this API for completed
physical endpoint handling. Discontinuous-profile event-side integration and
nonzero-field material acceptance remain additional gates.

### Solver arrival/endpoint wiring (supersedes the provider-pending slice)

#### Atom-image transport contract (history adapter; production crossing guarded)

The compiled image_transport module now supplies source-q atom phases,
explicit local-basis atom mapping (including non-prefix/repeated/empty maps),
column-major coefficient transport and both-layout conj-first DMK transport.
All numerical kernels return new owned buffers and validate finite unit phases,
values, layout, extent and multiplication overflow before returning. They do
not infer endpoint/stage A, read global state, change occupations, or mutate
source data. The public header needs Vector3 for the explicit phase/image
contract, plus complex/vector/cstddef for its declared value types; numerical
implementation lives in the .cpp. No header-only workflow is introduced.

Four new image GTests check phase/inverse, metric Gram invariance for multiple
coefficient columns, stored DMK against independent reconstruction with fixed
weights, real ExxDensitySnapshot recapture preserving step/A and failure state,
rectangular layouts, empty local blocks, non-prefix atom maps and invalid/
nonfinite/overflow inputs. Both full executables rebuild and image/history/
endpoint CTests pass3/3 each. This is the numerical component of the coupled
adapter, not a production runner call, actual distributed collective, GPU
test or full image-crossing material run. Production integration remains next.

RealSpaceHSHistory capture now explicitly saves the old field projections
$2E\cdot a_j\,lat0$ with the accepted HR/SR. transport_images implements
R relabelling and the ket connection on owned copies of every spin HR and SR;
the whole replacement commits only after every matrix has been constructed.
It keeps chronology and source buffers unchanged, preserves local atom-block
offsets/descriptors and rejects missing images, incompatible H/S blocks,
nonfinite field/connection and R-index overflow. The connection draws from
saved E only; no later field getter is consulted. Standard limits/utility
headers are required by inline checked integer arithmetic and unique_ptr moves.

The previously independent translation oracle now compares the real adapter
against its separately constructed target in both dense layouts, with two
distinct spin values, reverse-image round trip, unchanged borrowed source and
failure-without-writeback checks. A fifth history GTest covers zero row, zero
column and fully empty local blocks. Both full executables and the related
field/endpoint/history CTests pass3/3 each. The first overflow test mistakenly
used an in-range INT_MAX shift; it failed as expected from that incorrect
assertion and was corrected to an actual overflow before fresh successful
reruns. No threshold was relaxed. This API is not yet called by the production
crossing path. Saved/current coefficients, accepted EXX and mixer state must
be transported together before the runner's crossing guard can be removed.

The source convention in periodic_boundary_adjustment is
$\tau_i^{new}=\tau_i^{old}+b_i$, where $b_i$ is an integer lattice image.
Write $B_i=b_{ix}a_1\,lat0+b_{iy}a_2\,lat0+b_{iz}a_3\,lat0$.
Preserving pair separation requires $R^{new}=R^{old}+b_i-b_j$.
td_folding uses $\exp[i(2\pi k\cdot R+A\cdot B_R)]$, so define
$U_i=\exp[i(2\pi k\cdot b_i+A\cdot B_i)]$.

For a pure image change (not a finite ionic displacement), the necessary
coefficient/metric transformations are $C^{new}=UC^{old}$ and
$S^{new}=US^{old}U^\dagger$. The actual TD_pot_hybrid HR term is
$2E\cdot(\langle r\rangle-B_RS)$ in Ry. Translating the bra centre and
its paired ket image by $B_i$ changes $\langle r\rangle$ by $B_i S$;
changing R contributes $-(B_i-B_j)S$. Thus the *total generator*, unlike a
connection-free physical Hamiltonian, must obey

$$
H_{Ry}^{new}=UH_{Ry}^{old}U^\dagger+2S^{new}\operatorname{diag}(E\cdot B_j).
$$

The connection acts on ket columns. Its sign also follows independently from
$\dot A=-E$ and $iS\dot C=H_{Ry}C/2$: $i\dot U_j/U_j=E\cdot B_j$.
The E for old chronological HR must be its own saved field time, not the
new arrival's E. U for a saved coefficient uses its own endpoint A; U for
refolding the history uses the requested common stage A. Do not conflate them.

dm_from_psi stores $\widetilde D=C^*fC^T$, hence its transport is
$\widetilde D^{new}=U^*\widetilde D^{old}U^T$. RI's tensor view transposes
the column-major buffer and Fourier-transforms with negative k phase.
For the relabelled R, the raw RI block gains $\exp[iA\cdot(B_i-B_j)]$;
apply_hybrid_input_phase then cancels this factor, leaving ordinary-frame
values unchanged at their relabelled keys. Mixing histories must either be
transported consistently or restarted after the image change.

The new history oracle constructs independently translated position and R
blocks and directly invokes production folding_HR_td in both layouts. It
checks the formula above, rejects k-only/connection-free alternatives, and
checks the derivative sign by a centred numerical derivative. It passes in
both basic/HSE builds (history suite now four GTests). The new HSE RI oracle
checks conj-first DMK transformation, RI Fourier cancellation, ordinary-frame
conversion on a nonorthogonal lattice and unchanged source Tensor storage;
the phase suite now passes seven GTests. These are algebraic oracles, not
production adapter, MD trajectory, or arbitrary moving-lattice validation.

Production implementation must jointly update saved/current coefficient
frames, accepted EXX density, chronological HR/SR and field metadata before
any new-frame EXX/DMR consumption. Merely deleting the guard or transforming
cached Hk is insufficient. R-key relabelling and deferred atom-diagonal
transport at folding are alternative representations of the same contract;
neither can omit the ket connection. Restart must preserve the same accepted
state and chronology, rather than restoring A alone.

Chronological phase coverage is now generated by RealSpaceHSHistory from its
owned union of all spin HR and SR R keys. The solver explicitly passes the
current lattice and stage A to obtain A dot a_j * lat0. It no longer assumes
that current HR neighbours cover the preceding accepted operators. The new
history GTest replaces all source topologies after capture, supplies distinct
spin/overlap R keys, checks their phase signs and numerical fold, and rejects
nonfinite/uninitialized phase requests without changing accepted chronology.
Both full executables rebuild and field/endpoint/history CTests pass3/3 each.
This removes a missing-key failure under changing neighbour topology; it does
not perform atom-image relabelling or certify moving-ion physical dynamics.

The sHG runner now calls prepare_arrival. Each propagation SCF owns per-k
local endpoint H/S buffers folded from the current spin HR and SR at A_state;
their complete basis descriptor is passed to both CPU/tensor consumers.
Propagation still uses the stage generator and common-phase chronological
history. No additional coefficient remapping is inserted. Accepted DMR and EXX
density source metadata use A_state, with independently built R phase coverage.
After chronological history capture, the existing observable phase is switched
to A_state; the next arrival restores the stage phase before SCF. The accepted
history is a deep snapshot and is not mutated by output phase changes.

HR retains the existing E-dependent moving-basis connection. Endpoint folding
does not prove that its band-energy expectation is a connection-free physical
Hamiltonian. File stage/state aliasing, discontinuous-field event conventions,
restart restoration and periodic sewing remain separate outstanding gates.

Both full executables build. Existing field and endpoint entrance CTests pass
2/2 in each build; the consumer oracle has distinct stage/endpoint metrics.
Fresh local Si2 PBE np1/HSE np2 on/off cases all return ABACUS_RUN_EXIT=0,
five accepted SCFs and five finite current records. Enabled cases have twenty
metric=endpoint markers. Canonical outputs and exact precommit binary/source
identities are recorded in the project submissions README, under the
endpoint-working-001 cases. These are short CPU engineering regressions, not
material accuracy, tensor/GPU runtime or scientific acceptance. No INPUT
parameter registration changes occur in this solver-wiring slice.

### Local fixed-Si2 call-path smokes

At clean source d034512f16bef226b810064ca93c6498422a9784, local CPU sHG CN3
Si2/Gamma/nspin1 tests completed ground state and four electronic steps (dt
0.01 fs). PBE np1 and HSE np1 both passed input checking and reported five
accepted SCFs, nonzero propagation A and finite current outputs. HSE np2 with
LAPACK correctly rejected distributed 26x13 blocks before ground-state solving;
the fresh retry changing only ks_solver to scalapack_gvx completed all five SCFs
and emitted ABACUS_RUN_EXIT=0. No remote/scheduler run or formal binary used.

Inputs/output identities are recorded in workspace
submissions/official-rt-baseline-local-smoke-20261002/README.md; canonical outputs
reside under data/official-rt-baseline-local-smoke-20261002/. Resource hashes match
tests/PP_ORB. The upstream field parser lacks private erf/occupation/compensation
parameters, so this test uses its supported constant Heaviside segment, not erf
accuracy validation. These runtime smokes exercise EXX common mixing and the
CPU common-phase history reader, not tensor/GPU, crossings, occupied-only or
endpoint metric/scientific accuracy. The full objective remains incomplete.

### Gather lifetime fix and real single-process BLACS regression

The analogous gatherPsi arrays/descriptors now use array deleters as well as
gatherMatrix. The storage test links the existing MPI/BLACS test harness and
executes a real 2x3 global gather on its 1x1 grid. It checks stored values,
gatherMatrix and gatherPsi values, and the concrete array deleters returned by
get_deleter. This tests the actual gather calls/lifetime contracts, not a mock
copy of the production body. Two storage GTests pass; HSE storage/history/phase
CTests pass 3/3 and both complete executables rebuilt. Binary SHA-256:
HSE `03b4fe8d873553c8b727f94e689a771f92c21cb13c50b55fc07438e86afa75f7`;
non-HSE `4687b91e9693a1eb6f98ab50c51569243734947ac79f7ff1105e002a75b8d77f`.
This does not validate a multi-process grid, GPU or a complete RT trajectory.

Boundary audit: boundary_shift_mat multiplies columns by exp(-ik.b) and rows by
exp(+ik.b); boundary_shift_c multiplies coefficients by exp(+ik.b). In contrast,
overlap.cpp builds bare SR from two-center integrals and folding_HR_td multiplies
exp(ik.R) by the supplied A phase. Therefore simple R relabeling changes the
folded factor through both k and A; a k-only history transplant cannot be assumed
correct without deriving the matching coefficient/gauge frame. The temporary
boundary guard remains. Finish this explicit frame derivation before removing
it; no material or sHG boundary acceptance is claimed.

### Common-phase propagation reader (local builds; runtime acceptance pending)

The sHG propagation reader now folds preceding accepted per-spin HR/SR at the
current common propagation phase and passes those tensors to solve_psi for both
CPU and tensor paths. Chronology must be exactly the previous electronic step;
missing/nonaccepted history fails explicitly, not by silently falling back to
stale folded Hk. Ordinary gauges retain their previous Hk/Sk reader.

The existing save path and new reader share store_hs_matrix: local copies preserve
layout; tensor LAPACK gathers to the descriptor's BLACS (0,0) owner. Dependencies
are explicit, with no new global reads or direct MPI calls. Matrix gather arrays
and descriptors now have array deleters; standalone compilation exposed a missing
memory include in the historical header, now supplied explicitly.

The new storage GTest covers local values, independent storage and buffer/descriptor
rejection. Non-HSE CTests passed 5/5, HSE storage/history/phase CTests passed 3/3;
both full executables rebuilt after the include correction. SHA-256: HSE
`b38ed47d3d449f3a98b31cdaac5a2e0b0d87258ea64d0caa509c331883c4ab5e`,
non-HSE `3a426372b3e066b9fcf2736431ef8297a24482f43f54ef40852c4289815440ae`.
Global gather, MPI grid/root ordering, tensor GPU and material RT are not covered
by those unit tests. The existing tensor solver still assumes world rank zero;
its compatibility with the BLACS owner must be checked, not presumed.

Periodic-boundary crossing currently fails explicitly: the old Hk sewing cannot
substitute for saved HR relabeling. This is a temporary candidate limitation,
not the final accepted behavior. Next implement/review HR and density history
sewing, finish endpoint coefficient/metric time-layer handling, and test real
call paths. The analogous gatherPsi array ownership still needs correction and
runtime testing. No INPUT change; no scientific release or main promotion.

Header rationale: the new declaration uses only a base matrix layout and scalar
buffer types; gather implementation stays in the cpp. The memory include is
required for existing shared_ptr ownership in gather_mat.h.

### Chronological real-space H/S history (historical capture slice)

`RealSpaceHSHistory` captures every spin HR and shared SR only after true SCF
acceptance, after the existing Hk save has visited every k/spin. Max-iteration
force-save does not advance this history. HContainer's copy constructor copies
structure but not values; capture explicitly adds the source values into owned
storage. The two spin buffers are never collapsed into whichever spin was last
active. Replacement validates chronological step and all input pointers before
swapping the accepted state.

Its explicit-phase fold uses the existing folding_HR_td and validates both
HR/SR phase-key coverage and output-buffer bounds before any writes or OpenMP
work. Two GTests cover independent spin values, source-buffer mutation, row and
column layouts, requested-phase refolding, rejected backward/null capture,
missing phase keys and undersized output. The new non-HSE CTest and the existing
middle-Hamiltonian/normalization/propagator CTests passed 4/4. HSE history and
source-frame CTests passed 2/2 (eight GTests combined); both complete executables
rebuilt successfully after the final source edit. Binary SHA-256:
HSE `5deff771f5c9c7d2a814b7cb43f5a677ef5ed395cda9e9f7cfe845e09ff077f6`;
non-HSE `4fcbb73b1e69795398a1c4cdef3110d6f40ec80fe8b5d3c0c227e975a422e222`.

At this capture slice the propagation reader still used Hk_laststep/Sk_laststep.
The reader described above supersedes that limitation. The planned step was to extract
the existing local/global H/S storage adapter and fold this history at the
current common propagation phase for both CPU and tensor paths. Do not silently
switch only one backend. Subsequent coefficient/endpoint-metric and boundary
sewing validation is still needed; captured HR is chronological stage-assembled
data, not an independently verified physical endpoint Hamiltonian.

Header rationale: the solver owns the concrete history value; the history owns
HContainers and defines template copying/folding operations. It needs their
complete types and the existing folding declaration, not EXX or PARAM. No new
INPUT behavior or defaults occur in this slice.

### Production common-frame density mixing (local validation only)

The EXX interface consumes the explicit frame in both each-iteration and
separate-loop paths. Ordinary SCF retains DMK mixing followed by RI splitting.
For sHG, the interface restores/splits raw DMK, applies exp(-i A_source.R), then
mixes real-space blocks in a common frame. The production transaction checks
spin/atom/R/shape topology before touching history. The first electronic
iteration uses the independent accepted snapshot; a later charge-mixing engine
restart uses the current density and frame. Both borrowed mixer pointers are
refreshed after engine replacement.

The dH/dR path uses the same latest common density as the EXX Hamiltonian instead
of stale ordinary-mixer DMK. Real RI tensors explicitly reject sHG (use
`exx_real_number 0`); no imaginary phase is silently discarded. No INPUT default
is changed. The transaction regression calls the same helper as production,
including topology rejection without history mutation and an explicit restart
with a new layout. Nonfinite source A is rejected before mixing.

Full HSE and non-HSE executables rebuilt successfully. HSE focused CTest passed
1/1 (six GTests); independent non-HSE middle-Hamiltonian, normalization and
propagator CTests passed 3/3. HSE binary SHA-256:
`fee3bbc49a358f946ca5e7c914121f0d83584be9b5f50ce088ba9f44003bb068`;
non-HSE binary remains
`0828669d12d2ea679ad9e4531d9a50530862739960554fb37c4f95dec6a6171d`.
These tests do not exercise a complete material trajectory, borrowed-engine
replacement or EXX dHs at runtime. Runtime smokes and endpoint H/S/coefficient
frame repair remain required. Source labels still mirror the existing stage-DMR
convention; this wiring does not establish physical endpoint accuracy.
Cross-MD basis changes and field-file time layers remain acceptance boundaries.

Header rationale: the existing EXX template includes the concrete density layout
for persistent mixing state; the phase helper now explicitly depends on the
existing Mix_DMk_2D engine because the tested production transaction calls it.
The existing PARAM.inp.nspin read moves to the shared preparation call (net
global-dependency delta zero); no new configuration read is introduced.

### HSE source-frame helper (historical preparation slices)

`source/source_lcao/module_ri/hybrid_gauge_phase.h` ports the complex-density
phase convention from `a6f77e44bf225ed835c2d88836274cae8d780321` and the
source-time-layer requirement from `d742e1ca8a96c79951a69d8af4ede1631d2b250e`.
Unlike the legacy interface, lattice geometry and source A are explicit inputs;
the helper reads no TD_info singleton or INPUT state. RI uses exp(-ik.R), so its
source-density phase is exp(-i A_source.R). It allocates the phased tensor rather
than mutating shared LibRI storage. Real EXX density is not silently supported by
this complex-only helper.

The focused `MODULE_RI_hybrid_gauge_phase_test` covers the sign, inverse map,
nonorthogonal lattice, spin blocks, unchanged shared source storage and mixing
equal physical densities expressed in different source frames. The latter is a
synthetic algebraic test, not proof that production density source times have
been identified correctly. At that preparation slice the helper was not called
by production SCF. The production wiring above supersedes that limitation;
endpoint-state plumbing remains required.

Fresh verification: built `MODULE_RI_hybrid_gauge_phase_test` in the independent
LibRI/LibXC-enabled build and ran its CTest with OMP_NUM_THREADS=1: 1/1 passed
(three GTests). This does not certify the full EXX translation units or solver.

The follow-up packing helpers preserve a deterministic spin/atom/R/shape layout.
Assignment validates all keys, tensor shapes and lengths before writing, and
copies tensor storage to avoid mutating accepted snapshots through LibRI aliases.
Five GTests now pass with OpenMP enabled and OMP_NUM_THREADS=1, including the
actual production Mix_DMk_2D plain mixer and rejection of equal-size but changed
R or tensor-shape layouts. Empty tensors and null mixed buffers are rejected.
The production SCF caller must also validate its input layout before mixing;
post-mix assignment checks alone do not validate a mixer history.

The first full HSE build with ENABLE_OPENMP=OFF compiled but failed at linking:
LibRI's path referenced omp_unset_lock without the OpenMP runtime being linked.
The independent HSE configuration now enables OpenMP. No upstream CMake source
was changed, and this configuration issue is distinct from SCF convergence.
The initial packing test also exposed a const-map access typo; the corrected
test uses .at() and the fresh build/test passes. Full HSE executable verification
under the new configuration is still required.

Header dependency rationale: the inline numerical helper needs concrete Vector3
and Matrix3 operators and RI Tensor multiplication; the public density alias
needs array/map/pair/vector/complex. There is no UnitCell, PARAM or solver include.
The new test is registered in the existing LibRI-gated module CMake file. No
INPUT behavior changes or generated parameter documentation updates occur.

The independent non-HSE build at `/tmp/rt-official-baseline-20261002-cmake`
completed and reports v3.11.0-beta10. Middle-Hamiltonian, normalization and
propagator CTests passed 3/3 before this helper was introduced. Its executable
SHA-256 is `e97c5b015e59831b8808a5b1d709cc95f93f7b72910d1e827b214e0966d7e35e`.
This build has LibRI/LibXC off and does not validate HSE. WSL could not resolve
the Windows worktree Git pointer, so it is not a formal embedded-commit binary.

The independent HSE test build uses installed LibXC 5.1.7 and the exact archives
selected by upstream CMake: LibRI b0eff7a (SHA-256
`bee9df54e0d827942524640897c3a57c0c738d2db6b2d73a09ab6c054bef94ea`)
and LibComm 965bf90 (SHA-256
`d7b991465d98d7b715b484d86880bf3525b9bf0cc62c3e5d38b0f6d140f6b9d4`).
Sources: https://codeload.github.com/abacusmodeling/LibRI/tar.gz/b0eff7a
and https://codeload.github.com/abacusmodeling/LibComm/tar.gz/965bf90.
They reside in system temporary storage, not this source repository.

Review full HR/EXX phase keys and common-frame density mixing, then migrate
common-phase endpoint history and endpoint H/S handling with focused tests.
Occupied-only orthogonalization must be optional, retain upstream behavior when
disabled, and define a fixed propagated occupation set before implementation.
The old weighted-occupation threshold behavior is not imported automatically.
Experimental compensation, k-star functionality, projection exports and restart
extensions are outside this common-baseline slice.

### Shifted-erf compatibility migration

The field formula is taken from physical-time commit
`6459467a0b16566c67eaabd1e1a1a611f9bea214` (also present in
`2693557cc789028e89132a2824ccab817d790194`), not the older step-valued
interface or the c-input variant. Type 5 uses
$E(t)=F[\operatorname{erfc}(r(t_0-t))/2-c]/(1-c)$,
$c=\operatorname{erfc}(rt_0)/2$. It is zero at time zero and tends to F.
Canonical names are `td_erf_rate` (fs^-1), `td_erf_t0` (fs), and
`td_erf_amp` (V/Angstrom); defaults remain 0.3, 5.0, and 0.5.
Legacy `td_error_k`, `td_error_t0`, and `td_error_amp` alias the same
canonical vectors. Specifying both names for any one quantity is rejected.
An old electronic-step t0 is NOT automatically detected or converted.
The c-input interface is not accepted. Positive finite rate, nonnegative
finite center, finite signed amplitude, and occurrence counts are validated.

The official profile/factory interfaces perform conversion to Hartree atomic
units and sample at each Simpson node's physical time. No legacy mutable
field counters or additional global dependencies are introduced. Existing
sHG arrival integration and endpoint/stage A handling remain unchanged.
Focused tests cover zero/center/plateau, signed field, tail underflow, aliases,
name conflicts, invalid values/counts, two summed ramps and ten arriving
intervals with independently calculated Simpson-node values. These are local
engineering checks, not material/timestep accuracy acceptance.

Local verification (2026-10-03): both complete basic/HSE builds pass;
the selected RT/field/parser/MD basic suite and RT/field/parser/RI HSE suite
each pass 12/12 CTests. Real CLI INPUT checks pass for canonical and legacy
names and fail as expected for duplicate naming. Generated parameter YAML
and input-main documentation are regenerated from the executable metadata.
The basic binary SHA-256 is
`a5763662dc442286e9ea53ae48a6cc4bd0c61535fbef68150c974bc3461bd296`;
HSE is `e4c3171a80613cbd46d430a755a0be254aca23d80c429dc6cb85015fd9714598`.
They are local exploratory builds; the pre-existing material outputs are not
reassigned to these binaries. Full generic IO and GPU/restart acceptance
remain outside this verification record.

No formal scientific release is established until the candidate has the required
tests, a pushed commit with verified remote SHA, and a separately identified
binary. Remote scientific jobs require separate authorization.

### Moving-ion periodic boundaries and finite-temperature runs

The MD drift stores the net integer image with the wrapped fractional coordinate.
A subsequent lattice dilation preserves that image until the electronic update.
The non-hybrid path updates distributed wavefunction blocks by k and treats gathered
H/S as full matrices on their owning rank. The private sHG path continues to
transport its real-space history and coefficient/density frames together.

These changes concern image changes. The velocity-dependent moving-basis
connection is a separate feature under test. It is disabled in this version.
