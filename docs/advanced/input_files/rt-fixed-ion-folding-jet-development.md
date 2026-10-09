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
