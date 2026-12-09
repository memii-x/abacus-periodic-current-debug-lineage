# Distributed full-BZ imaginary-time solver

The full-BZ objective and Wilson branches are unchanged. Each closed spectral string has a fixed MPI owner. Different strings on one axis run concurrently in OpenMP; axes execute in order because their gradients share k points. MPI callbacks execute after worker threads join. Recoverable domain failures and fatal errors are classified collectively so empty-work ranks take the same path.

Each material H(k) is reduced only to its k owner, which computes H(k)C(k). Only occupied gradients are summed to all ranks in the iterative material path. Preconditioner construction, metric inverses, retractions, projected gradients, BB secants, directional slopes, electron counts and density-change work are distributed over k. Static S, dipole/link geometry and occupied vectors remain replicated (the production caller moves geometry into the operator to retain only one copy) in this first implementation; this is not a distributed-memory representation of every static matrix. Per-string frames are owner-local. Full geometry adjoints and link outer products are skipped during optimization and computed once for the final accepted force evaluation.

A safeguarded Barzilai–Borwein secant uses the same preconditioned projected tangent as the search direction. A nonpositive/degenerate secant falls back to the bounded previous step. Armijo backtracking, Wilson-cut rejection, true unpreconditioned orbital residuals and consecutive physical convergence checks remain active. `shg_imag_debug` enables the expensive directional finite difference and Hermiticity diagnostics, off by default.

`shg_imag_field_unit=au` preserves existing input. `V/Angstrom` shares `ModuleBase::electric_field_vangstrom_to_ha` with the RT field manager. Seed metadata always records the converted Hartree field. The existing second-order AO overlap kernel is retained.

Binary seed export now accepts fixed-cell relax. At each accepted electronic geometry, the canonical g1 WFC snapshot, high-precision `STRU_RE`, and seed metadata are refreshed. Numbered ionic WFC files remain available. A `STRU_RE` snapshot alone does not certify ionic convergence: the run must meet the configured force threshold. Incomplete relaxation may leave the final proposed geometry different from the last evaluated geometry; `STRU_RE` deliberately follows the evaluated state. Fixed-ion RT requires zero mobility flags and the same Cartesian geometry.

## Validation

Exploratory incremental application build and five focused CTest targets passed on 2026-12-09: imaginary-time core (14 tests, serial and two OpenMP threads), actual AO overlaps/seed metadata in serial and 4 MPI, and INPUT/help tests. The core tests independently sum four owner partitions, including a three-axis grid and empty-owner error classification, and check the full gradient, geometry adjoint and orbital-only evaluation against serial; it does not replace actual MPI material regression. Material timing, response and relax-to-RT measurements will be appended after native runs finish.

The INPUT and WFC checks validate engineering continuity. Existing Si2 and NaCl finite-grid platform limitations in `sHG_Imaginary_Time_Gate_1.md` remain in force. Symmetry is design-only in `sHG_Imaginary_Time_Symmetry_Design.md`.

Header review: `<memory>` supplies owner-local frame handles, `<array>` defines the converted Cartesian field return type, and the units helper needs the repository's existing constants. The helper is header-only and needs no new CMake source entry.
