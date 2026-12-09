# Distributed full-BZ imaginary-time solver

The full-BZ objective and Wilson branches are unchanged. Each closed spectral string has a fixed MPI owner. Different strings on one axis run concurrently in OpenMP; axes execute in order because their gradients share k points. MPI callbacks execute after worker threads join. Recoverable domain failures and fatal errors are classified collectively so empty-work ranks take the same path.

Each material H(k) is reduced only to its k owner, which computes H(k)C(k). Only occupied gradients are summed to all ranks in the iterative material path. Preconditioner construction, metric inverses, retractions, projected gradients, BB secants, directional slopes, electron counts and density-change work are distributed over k. Static S, dipole/link geometry and occupied vectors remain replicated (the production caller moves geometry into the operator to retain only one copy) in this first implementation; this is not a distributed-memory representation of every static matrix. Per-string frames are owner-local. Full geometry adjoints and link outer products are skipped during optimization and computed once for the final accepted force evaluation.

A safeguarded Barzilai–Borwein secant uses the same preconditioned projected tangent as the search direction. A nonpositive/degenerate secant falls back to the bounded previous step. Armijo backtracking, Wilson-cut rejection, true unpreconditioned orbital residuals and consecutive physical convergence checks remain active. `shg_imag_debug` enables the expensive directional finite difference and Hermiticity diagnostics, off by default.

`shg_imag_field_unit=au` preserves existing input. `V/Angstrom` shares `ModuleBase::electric_field_vangstrom_to_ha` with the RT field manager. Seed metadata always records the converted Hartree field. The existing second-order AO overlap kernel is retained.

Binary seed export now accepts fixed-cell relax. At each accepted electronic geometry, the canonical g1 WFC snapshot, high-precision `STRU_RE`, and seed metadata are refreshed. The g2 and later ionic files remain per-step outputs; g1 is overwritten as the latest canonical snapshot. A `STRU_RE` snapshot alone does not certify ionic convergence: the run must meet the configured force threshold. Incomplete relaxation may leave the final proposed geometry different from the last evaluated geometry; `STRU_RE` deliberately follows the evaluated state. Fixed-ion RT requires zero mobility flags and the same Cartesian geometry.

## Validation

Exploratory incremental application build and five focused CTest targets passed on 2026-12-09: imaginary-time core (14 tests, serial and two OpenMP threads), actual AO overlaps/seed metadata in serial and 4 MPI, and INPUT/help tests. The core tests independently sum four owner partitions, including a three-axis grid and empty-owner error classification, and check the full gradient, geometry adjoint and orbital-only evaluation against serial; it does not replace actual MPI material regression. Final code commit: `bd9063a4992b23f9f7cf006d60feac658d97b38a`. Its remote SHA and clean build tree were verified before/after the incremental application build; binary SHA-256 is `3186b95c453deb8281234fe366543e05870a349023c996f1abb4673bb0262680`.

### Native regressions (2026-12-09)

NaCl 5³, +0.005 V/Å, identical INPUT/STRU/KPT and 2 MPI × 1 OpenMP: old 492.41 s / 39 accepted steps; final 297.58 s / 22 steps, **1.655× end-to-end speedup**. Both exited 0. Timings include the whole native application and MPI startup/shutdown, exclude output transfer, and are single measurements. At the user's request, final negative bias used 2 MPI × 6 OpenMP and finished in 198.73 s; this is not a same-resource speedup denominator.

| Observable | Old default thresholds | Final default thresholds | Final 1e-9 thresholds |
|---|---:|---:|---:|
| Z*zz(Na), e | 1.059826893 | 1.059782665 | 1.059754179 |
| Z*zz(Cl), e | -1.059324051 | -1.059279885 | -1.059251790 |
| epsilon_inf,zz | 2.458629274 | 2.458423510 | 2.458341603 |

The default responses differ by at most 0.0084%; the quoted last digits are **not** certified as invariant. The old 2×2 tight comparison first failed in zero-field ScaLAPACK (`info=1`); an exact-input retry passed SCF but reached 240 imaginary-time iterations with residual 3.78782e-8 Ha and exit 134. No successful tight old reference is claimed. Final tight +/- runs exited 0 with residuals 5.59e-10 / 6.67e-10 Ha. Diagnostic concurrency excludes their times from speedup claims.

Si2 PBE+SOC+U, 3³, 0.02 V/Å, first atom fixed: seven ionic configurations reach maximum movable force 5.653382e-5 eV/Å below the 1e-4 threshold, and the native log explicitly reports ionic convergence. The 27 canonical g1 WFCs equal final g7 files byte-for-byte. STRU_RE is used directly for RT with only mobility frozen. At q=0, all occupied projectors are elementwise identical, density relative difference is 1.293e-12, charge difference 2.31e-14 e, and 72 Hubbard entries match eight-decimal text within 4.89e-9. Native q=0,1,2 H/S/+U records exist, initial propagation A is zero, and RT exits 0. The q0→q1 energy change is -1.223e-5 eV; this two-step engineering seam does not certify a stationary finite-field RT platform.

The complete local run identities, INPUT hashes and measurements are under project `data/shg-imagtime-parallel/` and `analysis/rt-code-maintenance/shg-imagtime-parallel/REPORT.md`. Static full-grid S/link/occupied buffers remain replicated; no CoF2 production-scale performance or symmetry implementation is claimed.

The INPUT and WFC checks validate engineering continuity. Existing Si2 and NaCl finite-grid platform limitations in `sHG_Imaginary_Time_Gate_1.md` remain in force. Symmetry is design-only in `sHG_Imaginary_Time_Symmetry_Design.md`.

Header review: `<memory>` supplies owner-local frame handles, `<array>` defines the converted Cartesian field return type, and the units helper needs the repository's existing constants. The helper is header-only and needs no new CMake source entry.
