# Fixed-ion HContainer time-jet reference

2026-10-09. Exploratory reference following `rt-overlap-root-jet-development.md`.
No production caller or INPUT has been added. Stable main is unchanged.

## Contract

`fixed_ion_folding_jet` takes a const real or complex HContainer, direct k,
explicit lattice/positive scale, A/E/Edot/Eddot, local row/column counts and
native layout (0 row-major, 1 column-major). All field derivatives must use the
same time unit and satisfy Adot=-E. It returns four owned local buffers with
the value and first three TRUE time derivatives, not Taylor coefficients.
Real-space blocks and lattice are fixed. The phase is

$$\phi_R=\exp(i\,2\pi k\cdot R)\exp(i A\cdot R_{cart}).$$

The existing scalar phase-jet primitive supplies the time derivative factors;
native libm supplies the A phase, and four calls to the existing
`folding_HR_td` supply the k phase and local-block placement. Zeroth order
retains the native folding arithmetic rather than introducing a new packing
implementation. No gather, collective, cache, history or global configuration
is added. This four-pass implementation is a correctness reference, not a
performance optimization or a distributed root provider.

The adapter rejects invalid dimensions/layout/scale, nonfinite lattice/fields/
blocks, unallocated nonempty blocks, blocks outside the explicit local extent,
native integer-index overflow and nonfinite folded results. Caller source is
never written. Empty local matrices are allowed if their blocks also fit.
Buffers have no padding. A distributed caller must supply its actual local
extents; descriptor ownership/communicator validity is not checked here.

## Evidence and limitations

Two rectangular 2x3 fixtures (real and complex, R=(1,-1,0) and its negative,
nonorthogonal lattice and nonunit scale) compare zeroth order exactly with
native folding for both layouts. Independent five-point time differences of
native folds along cubic A(t) check the first three derivatives. Source block
values are compared before/after. Additional tests cover constant A/zero E
and rejection without modifying the source. The first two tests were run with
a zero-result scaffold and failed on the expected value/derivative assertions
before the implementation was added; raw red log is preserved.

Fresh standalone C++11 gate: four actual GTests pass. Prior six focused kernel
targets (38 GTests) also pass in a separate fresh regression receipt. The
standalone fixture links actual native HContainer, folding, libm, BLAS and
support sources; linker section GC excludes unrelated unused entry points.
Full-project AddTest registration is present, but native full-project configure,
full ABACUS build, MPI/layout decomposition and runtime caller are not verified.
Receipts outside source Git:

- `analysis/quasistatic-defect-theory/cpp-folding-jet-20261009/`
- `analysis/quasistatic-defect-theory/cpp-kernel-20261009-folding-regression/`

For a fixed-ion overlap, constant real-space S blocks are the relevant phase
contract. For time-dependent H blocks, these outputs contain ONLY the phase
contribution: full derivatives additionally require product-rule terms from
Hartree/XC/EXX, density and any explicit field-dependent connection blocks.
They must not be advertised as full Hamiltonian derivatives or used as such.
Moving ions require lattice/basis/real-space derivative terms too. No force
helper was changed or interpreted as Sdot.

Next gates: nonzero-offset/multiple atom-pair and distributed local layout
tests, true HContainer overlap-to-root pipeline, full-project build/MPI gates,
then physically sourced Hamiltonian jets, accepted-history/startup/noise and
SCF closure. Mathematical/kernel tests do not establish material improvement,
stability at useful time steps or a cost benefit.

Header array/vector/complex includes supply complete owned result types;
geometry and HContainer dependencies are forward declared. No INPUT behavior
changed, so parameter metadata regeneration is not required.

## Actual overlap/root/defect/endpoint reference pipeline

A second fresh gate adds four atom pairs with nonzero local offsets, each with
R=0,+R,-R, and Hermitian S_R(-R)=S_R(R)^dagger. Full native column-major folding
feeds the production root-jet and actual-map defect extractor. Independent
analytic S(A(t)) and the closed-form principal 2x2 root check the folded value
and all root derivatives. The extracted K feeds both actual-map dense and
low-rank corrected-endpoint solvers. The reference target is exact evolution
under an explicitly prescribed constant physical F; the coefficient L0 is
constructed with the moving-root connection.

For h=0.16,0.08,0.04 in consistent synthetic time units, tests require each
halving to reduce raw single-step density error by 7--9 and corrected error by
25--40, respectively. This establishes local O(h^3)/O(h^5) behavior for this
specified map, NOT global fourth-order material dynamics or a useful fs step.
Dense/low-rank densities agree, returned closure/Gram/CN residual gates pass,
the physical CN factorization count is one per fixed-generator call, and all
source block values remain unchanged. A mismatched root first derivative is
rejected by the actual-map leading-order gate. Broken conjugate translation
is rejected by the root Hermitian gate without modifying the source.

The test explicitly uses true-midpoint frozen coefficient L0 and L2=0. This
is NOT production arithmetic endpoint-H/S averaging and does not verify its
L2 coefficient, physical H response or self-consistency. No runtime API changed
in this stage. The standalone gate now runs six actual GTests. The fresh
receipt is `cpp-folding-jet-20261009/overlap-pipeline-final/verification.json`;
raw output includes the measured errors at each h. Previous receipts remain.

The next missing scientific interface is the physically sourced coefficient
stage L2 and Hamiltonian response jets. MPI/local-layout and full-project build
gates also remain open. Neither the old force helper nor stable main changed.
