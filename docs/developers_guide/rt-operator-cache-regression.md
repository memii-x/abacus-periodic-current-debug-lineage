# RT endpoint potential and operator-cache characterization

The focused `MODULE_LCAO_operator_cache_test` links production
`OperatorLCAO::init`, HContainer and folding implementations. Only the grid
potential integration callback is controlled. It does not link the operator
test directory's `tmp_mocks.cpp`, which substitutes a different `init`.
The HContainer test's geometry-constructor stubs remain linkage-only; this
fixture uses a single serial-layout atom pair, not a material cell.

Both real and complex tests establish the existing cache contract:

1. Initial integration of potential 5 produces HR/Hk=5.
2. Changing the supplied potential to 7 without invalidating `hr_done` keeps
   HR/Hk=5 and does not call the integration callback again.
3. Explicit invalidation followed by `init` produces HR/Hk=7, not 12; old HR is
   cleared before re-integration.
4. Repeated `init` with no further invalidation reuses HR=7.

This is a characterization test, not a changed default or a new propagation
scheme. There are no INPUT, global-control, or production-algorithm changes.
The default zero-field folding route is tested; this test does not prove sHG
phase timing, two-spin Hamiltonian switching, MPI distribution, Hartree/XC
integration, or end-to-end SCF convergence.

Why it matters: accepted SCF `cal_converged` calls `Potential::get_vnew`, which
updates the effective potential from the output density while computing the
new-minus-old potential for the force correction. A later `updateHk` alone is
not evidence that HR was integrated from that output density. The same path
exists for default full-k and the restricted subgroup. The final generator HR,
output-density endpoint HR, and accepted density should have explicit stage
semantics before changing chronological history. No root-cause claim for a
material instability follows from this unit test alone.

The current consolidated LCAO CMake flow does not traverse
`module_operator_lcao/test`; this target is registered in `source_lcao/test`
without enabling all historical operator tests.

Verification on GNU/OpenMPI PBE Release, ELPA/LibRI/LibXC off:

```text
cmake -S <source> -B <existing-build>
cmake --build <existing-build> --target MODULE_LCAO_operator_cache_test -j4
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ctest --test-dir <existing-build> -V --output-on-failure \
  -R '^MODULE_LCAO_operator_cache_test$'
```

Configuration/build/CTest exited 0, one CTest target with two passing GTests.
Earlier attempts had no registered target; they did not compile or run the
fixture. No scientific executable was rebuilt and no material run was launched.
