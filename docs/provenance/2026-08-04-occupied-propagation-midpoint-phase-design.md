# RT-TDDFT occupied-state propagation and exact sHG midpoint phase

Date: 2026-08-04  
Status: design approved; implementation pending

## 1. Provenance

The implementation target is the ABACUS beta7 scientific branch at commit
`270d5fb94`, which already contains:

- the distributed full-band Loewdin implementation;
- current1 operator-component output;
- erf/logistic electric fields and three-direction Berry polarization;
- the HSE/sHG input-density phase correction.

The reference implementation supplied by the user is a complete `source/`
snapshot based on upstream commit
`30db3a4c7b526d7bf19dce62090f3a0e09650ebb`. The archive SHA-256 is:

```text
b01847396544ea84e6c270fdd00f2a689519b0db0820d417d03594c60fc689a0
```

Only the occupied-state and hybrid-gauge time-layer algorithms are used as
references. The archive must not overwrite the beta7 source tree because it
also contains older APIs, temporary audit output, unrelated input changes and
a backup source file.

## 2. Scientific objective

For an insulating real-time Kohn--Sham calculation, the dynamical objects are
the initially occupied Kohn--Sham orbitals. Excitation is represented by the
motion of those orbitals in the complete AO Hilbert space; it does not require
propagating a separate set of initially empty orbitals.

The new implementation shall therefore:

1. keep the existing full wave-function allocation and initial SCF behavior;
2. determine the active orbital columns after the initial SCF;
3. propagate only those active columns during RT-TDDFT;
4. apply distributed Loewdin orthogonalization only in the active subspace;
5. construct the sHG propagation midpoint by averaging the slow real-space
   matrices and restoring the fast phase exactly at the midpoint;
6. retain endpoint phases for endpoint physical observables.

This removes the empty-state Schur-complement stage of the reference `v5b`
algorithm. Empty states are not reorthogonalized after the RT propagation
starts.

## 3. Active-band definition

For each k point, inspect the converged initial occupation weights
`pelec->wg(ik, ib)`. Let

\[
N_{\mathrm{active}}(k)
=1+\max\{i_b: |w_{k i_b}|>\epsilon_w\}.
\]

The tolerance is only a numerical-zero threshold. A fractionally occupied
state is treated exactly like a fully occupied state and is included. The
current implementation will not reject smearing or branch according to the
size of a nonzero fractional occupation.

If occupied columns are not contiguous, all columns up to the highest
occupied index are propagated. This keeps the block-cyclic wave-function
layout unchanged and avoids reordering band columns. For the insulating test
systems in scope, the active columns are the leading occupied block.

The active counts are fixed after the initial SCF. They are not recomputed
from instantaneous eigenvalues during time propagation. Real-time excitation
changes the orbitals and their projections, not their fixed Kohn--Sham
occupation labels.

## 4. Data layout and propagation

The allocated wave-function object remains

\[
C_k\in\mathbb C^{N_{\mathrm{local}}\times N_{\mathrm{band}}}
\]

for restart and interface compatibility. Only the leading
`N_active(k)` columns are updated:

\[
iS_k\dot C_{k,\mathrm{active}}
=H_k C_{k,\mathrm{active}}.
\]

The AO-space matrices `H`, `S` and the propagator remain
`N_local x N_local`; restricting the active bands does not reduce the cost of
their factorization or construction. It does reduce:

- application of the propagator to wave-function columns;
- the number of right-hand sides in direct CN solves;
- the construction and eigensolution of the Loewdin metric;
- active-band energy and verification work.

PBLAS/ScaLAPACK calls shall operate on the leading active submatrix while
retaining the existing descriptors and full storage. Copies must not use
`pv->nloc_wfc` blindly when only the active columns have been written; local
columns shall be selected by their global band index.

Inactive columns keep their initial values. Since their occupations are zero,
they do not contribute to the density matrix, current, force or band energy.
They must not be interpreted as instantaneous empty eigenstates after RT
propagation begins.

## 5. Occupied-subspace Loewdin transform

For each active k-point block, form

\[
M_{\mathrm{active}}
=C_{\mathrm{active}}^\dagger S C_{\mathrm{active}},
\]

and compute the distributed symmetric inverse square root

\[
X_{\mathrm{active}}=M_{\mathrm{active}}^{-1/2}.
\]

The updated orbitals are

\[
C'_{\mathrm{active}}
=C_{\mathrm{active}}X_{\mathrm{active}}.
\]

No `M_ou`, empty-state Schur complement, ordinary `M_oo^{-1}`, or
`M_uu^{-1/2}` is constructed. The post-transform verification is restricted
to

\[
C_{\mathrm{active}}'^\dagger S C'_{\mathrm{active}}=I.
\]

The existing configurable full-post verification frequency is retained, but
"full post" now means a complete distributed verification of the active
metric, not a check of inactive empty columns. NaN/Inf, eigensolver failure
and loss of positive definiteness remain fatal numerical errors. Fractional
occupation itself is not an error.

When `N_active == N_band`, the implementation must reduce to the current
distributed full-band Loewdin result within roundoff.

## 6. Exact sHG midpoint phase

The reference implementation separates the slowly varying real-space
matrices from the exactly known hybrid-gauge phase. The intended midpoint is

\[
\bar H_{R,m}=\frac{\bar H_{R,n}+\bar H_{R,n+1}}{2},
\qquad
H_{k,m}=\sum_R e^{i[\mathbf k\cdot R+\mathbf A(t_m)\cdot R]}
\bar H_{R,m}.
\]

The same construction is required for the overlap matrix:

\[
\bar S_{R,m}=\frac{\bar S_{R,n}+\bar S_{R,n+1}}{2},
\qquad
S_{k,m}=\sum_R e^{i[\mathbf k\cdot R+\mathbf A(t_m)\cdot R]}
\bar S_{R,m}.
\]

Implementation sequence:

1. cache the converged bare `H_R(t_n)` and `S_R(t_n)` once per electronic
   endpoint;
2. at the next electronic step, fold the cached matrices using the exact
   current midpoint phase;
3. fold the current endpoint matrices using the same midpoint phase;
4. pass both same-phase endpoint matrices to the existing midpoint average;
5. use a separate endpoint phase table for endpoint density matrices,
   current, force and Berry polarization.

The cached containers are persistent and reused. They are reallocated only
when their atom-pair/R structure changes, and are released by the solver
owner. Temporary tensors are reused when their shape is unchanged. The
formal implementation shall omit the reference archive's `AUDIT_TIMELINE`
and large diagnostic logging.

## 7. Commit and branch structure

The two scientific changes remain independently reviewable:

1. `occupied propagation + distributed active-subspace Loewdin`;
2. `exact sHG midpoint phase + endpoint observable phase`.

Both feature commits are based on this design commit and are merged into the
integration branch
`codex/beta7-occupied-propagation-midphase-20260804`. Historical scientific
commits are not rewritten.

## 8. Verification

### Unit and small-matrix tests

- active-count selection for integer, fractional and zero occupations;
- a non-contiguous occupation pattern includes the prefix through the last
  occupied column without reordering;
- active Loewdin restores the active metric to identity;
- inactive wave-function columns remain byte-for-byte unchanged;
- `N_active == N_band` agrees with the existing full-band transform;
- one-rank and multi-rank distributed results agree;
- midpoint folding agrees with folding the arithmetic mean of bare `H_R/S_R`
  using the exact midpoint phase;
- endpoint observables use the endpoint phase, not the propagation phase.

### Integration checks

- compare an insulating calculation with `nbands == nocc` against the same
  calculation with extra zero-occupation bands;
- compare current, polarization, total energy and active-metric diagnostics;
- run repeated electronic steps while monitoring resident memory and cached
  container sizes;
- retain the existing beta7 regression tests for current components,
  electric fields, Berry polarization and HSE/sHG input-density phase.

### Acceptance criteria

- active metric post-error satisfies the existing numerical tolerance;
- extra zero-occupation bands do not change physical observables beyond
  numerical roundoff/tolerance;
- no per-step memory growth is observed;
- the exact-midpoint phase version is separately switchable/comparable to the
  native time-layer baseline;
- source commits and the integration branch are pushed to the private
  scientific-lineage repository before formal compilation or calculation.

## 9. Out of scope

- dynamic reassignment of occupations from instantaneous eigenvalues;
- a general smearing policy or occupation cutoff study;
- using frozen empty columns as instantaneous excited eigenstates;
- CFM4 or higher-order Magnus propagation;
- changing the AO basis dimension or the underlying propagator family.
