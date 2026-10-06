# RT Berry migration candidate (2026-10-06)

This migration was developed on `codex/berry-integration-20261006`, based on
96a41ec97cad5fe896b4f0da5f573ad727210166. It is not a material-accuracy release.
The selected historical implementation is a3bedadca; later order-3 and full
exact-link diagnostic machinery are deliberately excluded.

## Correctness before performance

The earlier validation binary restored the RT Berry caller but omitted the
historical endpoint-vector-potential term in its link operator. Its polarization
outputs are diagnostic only. This omission does not by itself establish an error
in the independently evaluated current or force.

The translated NAO link uses the historical positive field-phase convention:

$$p_R=\exp[i(2\pi k\cdot R+A_{\mathrm{state}}\cdot R\,a_0)].$$

`TDFieldManager::A_state_ha()` supplies the physical endpoint associated with
accepted coefficients. The propagation midpoint `A_prop_ha()` is not substituted.
The solver passes the endpoint explicitly before every accepted Berry output;
other gauges pass zero. No old global TD_info endpoint state is read.

The second-order local overlap is $S-iq\cdot r-q^TQq/2$. Order 1 remains the
default; `berry_link_order 2` in INPUT opts in. The original migration used
`ABACUS_BERRY_LINK_ORDER=2`; the subsequent INPUT-interface change removes that
environment selector, so legacy launch scripts must now set INPUT explicitly.
Auxiliary second-moment channels
and their orbital partners share the selected Fourier mesh. The mesh-factor
default remains 1. Stable determinant phase/log-magnitude accumulation avoids
overflow and underflow of products without modifying propagation.

## Reuse boundaries

Fixed-ion Berry objects survive MD blocks only while cell geometry, orbital
object identity and discretization/cutoffs, k-count, basis dimension and local
distributed layout remain identical. The solver treats the orbital contents and
k-mesh topology as immutable within this lifecycle; changing either in place
requires explicit reinitialization. Ionic/cell movement or a changed per-species
orbital/angular/radial-count mapping invalidates reuse.
Endpoint A refreshes field phases; exact k/A/geometry keys govern phase reuse.

Order-2 contraction reuse additionally keys q, link order, overlap generation,
layout epoch and entry count. `ABACUS_BERRY_Q_CACHE=0` disables it. Order 1 never
populates this contraction cache. Legacy matrix construction remains available
for comparison. Reuse is not a license to omit invalidation tests.

## Required gates

- Full PBE and HSE builds, diff/governance review.
- Endpoint sign/time-layer and independent moment/Taylor kernel regression.
- Actual distributed LU/pivot/invalid-phase regression on multiple MPI layouts.
- Same coefficients, nonzero endpoint A: cached versus legacy link parity,
  including changed q/field/layout/geometry invalidations.
- Only after source publication and binary identity, separately authorized
  matched material runs; inspect P, J, force and integrated J versus delta P.

Kernel tests alone do not prove the complete gauge/basis contract or material
precision. Performance acceptance must use end-to-end timings independently of
scientific precision. Main adoption does not change the order-1 default or
certify material accuracy. The full `Macroscopic_polarization` function has a
named ABACUS timer for future end-to-end timing; no speedup factor is claimed.

## Local evidence at this checkpoint

PBE/OpenMP and HSE/OpenMP full executables build. The three endpoint-phase,
Taylor-order and Cartesian-moment kernel tests pass in both configurations.
HSE also passes the eight historical determinant/moment tests at np=1, 2 and 4,
covering real distributed LU pivots, singularity, extreme determinant magnitude
and collective invalid-phase propagation. These are mathematical regressions,
not material runs. Actual production matrix construction also passes an
independent dense oracle for order 1/2, zero/nonzero endpoint A, zero/mixed q,
two k points and cache-disabled/legacy comparisons. The full production
occupied-link determinant passes an independent fixed-WFC bilinear oracle.
Changed layout (including zero-local-element ranks), geometry, orbital mapping,
moment generation and real orbital-owner/cutoff properties are tested. Empty
ranks use valid dummy buffers without referencing nonexistent Psi elements;
collective participation is retained. A mock UnitCell constructor/destructor is
used only for the synthetic fixture, not for functions under test.

The initial empty-rank fixture wrongly treated Parallel_2D's zero-local-size
return flag as an error, causing asymmetric test returns; this was corrected
without relaxing numerical tolerances. Initial header-only C.orb was also
replaced by the existing complete H orbital fixture. These fixture failures do
not establish a failed production trajectory.

The final diagnostic-enabled engineering suites pass 16/16 PBE and 17/17 HSE
CTests, including field/profile, fixed occupations, weighted orthonormalization,
selected propagation, endpoint/history, image transport, Berry and HSE RI phase.
This is a focused suite, not all CTests or GPU/material acceptance. Legacy
matrix comparison is compile-time opt-in via ENABLE_BERRY_DIAGNOSTICS (OFF by
default); its low-level timing sink is injectable, not automatically owned by
the solver. No INPUT metadata/default/parser behavior changes in this migration,
so generated INPUT documentation is unchanged.

Staged governance reports no blockers. Global-reference budget decreases by 2;
remaining references preserve orbital-table force configuration, dimensions and
legacy log/rank infrastructure. Header additions supply actual value members
(containers, complex values, arrays and Vector3) and the moment helper type;
the diagnostics class itself remains forward-declared. No direct new production
MPI call is introduced outside the existing parallel utility layer.
