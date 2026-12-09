# sHG strong-field diagnostics and direct force contractions

This development follows the parallel implementation. The scoped validation below was completed on 2026-12-10; the BTO geometry-force gate did not pass.

With explicit `shg_imag_wide_branch=1`, the initial Wilson logarithm cut is recentered within its existing empty eigenphase gap, preserving the unwrapped phases. Only when that boundary gap is less than one tenth of the largest empty gap is the initial chart relocated to the largest gap. Trial states keep the selected branch. Unconditionally choosing the largest gap was rejected: nearly equal gaps allowed independent NaCl positive/negative runs to choose different branches. This prevents the initial cut from splitting an almost degenerate eigenphase group. It does not prove existence of a finite-field stationary state. The strict two-argument frame API retains its principal-branch semantics.

Debug accepted-state direction audits retain the accepted branch and compare several displacement sizes. Rejected trials report energy, residual-floor and domain categories when line search fails. Invalid geometric trials are rejected before material density and potential reconstruction. Energy rejections use safeguarded quadratic interpolation only when the predicted decrease exceeds 100 times the energy roundoff allowance. Near the numerical floor, ordinary halving and the existing unrestricted safeguarded BB estimate are retained: capping BB growth at twice the previous step stalled the NaCl residual just above tolerance. Every accepted trial still evaluates the full material objective.

Field forces contract local AO-block adjoints directly. All three Cartesian derivatives share one spatial integral evaluation, and locally present spin channels share that evaluation. Link adjoints are summed over k before evaluating radial derivatives. OpenMP workers never mutate the phase cache or enter MPI. The original full-matrix derivatives remain available as an independent debug reference; native constraint/EDM forces are not added twice.

Production convergence requires orbital residual and density change, plus Hubbard occupation change for +U, for the configured consecutive count. Dipole, charge, magnetization and Hermiticity auxiliary gates apply only with shg_imag_debug. Their diagnostics remain logged. Existing positive shg_imag_dipole_thr values set the debug dipole gate.

Non-owner ranks still hold distinct distributed H(R) blocks. Their updateHk calls are necessary in the current layout and are retained; removing them without redistributing H(R) would drop matrix entries. Later-ion zero-field SCF reuse and field continuation are not implemented here.

The production default is `shg_imag_wide_branch=0`, preserving the original principal-first chart selection. Automatic relocation was rejected by NaCl regression: at finite spectral grids, branch changes also changed the measured response, not only a harmless constant. The strong-field chart is therefore an explicit option requiring its own physical validation, not an unconditional replacement.

**Measured validation**

The tested code snapshot is `94e16ecb82996fc5a50892aff1a00b21151c7673`; its binary SHA-256 is `6fc9a8192f156a46fc05b84bf48398ccbc90cd34ad178666bd1958291047f982`. The project build receipt is `tmp/shg-imagtime-lean4-build/run_identity.json`. Five focused CTests passed, plus the real-orbital contraction test at 2 MPI x 2 OpenMP. The actual NaCl six-component direct-force/reference difference was at most 2.01e-17 Ha/bohr.

The NaCl negative-field comparison uses identical INPUT/STRU/KPT and 2 MPI x 6 OpenMP, with no concurrent scientific run. Whole-run wall time decreased from 198.73 to 62.28 s (3.1909x); allocated core-seconds decreased from 2384.76 to 747.36. Gint potential/density calls each changed from 53 to 56, so this default-case speedup is not a reduction in Gint count.

At 1e-9 orbital/density tolerance, negative-field Gint calls each decreased from 196 to 149 (47 to 44 accepted steps), but positive-field calls increased from 83 to 192 (37 to 51 steps). Both old and new tight timings have concurrent workloads and do not establish a wall-speedup ratio. Backtracking reduction is not universal; the positive-field result is a performance limitation, not omitted from acceptance reporting.

The tight NaCl response is Z*zz = +1.0597542294/-1.0592518382 e and epsilon_inf,zz = 2.4583417625. Against the previous bd906 tight results, the maximum charge difference is 5.03e-8 e and the dielectric difference is 1.59e-7. This does not certify exact agreement with every last digit of the older loose-threshold reference or establish static/RT plateau equivalence.

Si2 PBE+SOC+U repeated the full constrained relax with seven accepted geometries. Final movable force was 5.653308e-5 eV/angstrom, below the 1e-4 threshold. The 27 canonical g1 files equal the final g7 files. Constant-field, zero-ramp td_stype=2 accepted q=0,1,2 from that geometry/seed: occupied projectors were identical, density relative difference was 4.39e-12, and 72 Hubbard entries agreed within the 8-decimal static text precision. The earlier finite-grid RT-platform limitation remains.

BTO at 8x8x8, +z 0.10 V/angstrom, explicit shg_imag_wide_branch=1, and unchanged convergence tolerances completed in 60 accepted steps with residual 8.81e-8 Ha. It used 2 MPI x 4 OpenMP, concurrently with other regressions; elapsed time was 932.82 s, not a matched speedup against the previous failed run. Native exit was zero and all five final forces were present.

| Atom | Zero-field Fz (eV/angstrom) | +0.10 V/angstrom Fz |
|---|---:|---:|
| Ba | -0.291715297 | -0.002090673 |
| Ti | -0.529971562 | +0.002700660 |
| O1 | +0.450236656 | +0.010406325 |
| O2 | +0.181600136 | -0.009638747 |
| O3 | +0.181600136 | -0.009638747 |

These are raw native-plus-field forces, without subtracting a mean drift. The field cancels the dominant restoring force, but the maximum residual 0.0104063 eV/angstrom exceeds the 0.005 geometry criterion. Net Fz is -0.00826118 versus -0.00824993 eV/angstrom at zero field. Mean-drift removal still leaves a maximum 0.0120586 eV/angstrom. The external geometry is therefore not certified as equilibrated under this discretization; k-mesh, real-space grid, and external-method differences have not been separated. No BTO relax or 14x14x14 run was added.

The 4x4x4 failure trace classified the final rejected trials as geometric domain errors. Its distributed exception wrapper did not distinguish logarithm-cut from singular-link subtypes. Early diagnostic audits reinitialized the branch; accepted-state audits now retain it. Thus the evidence supports a branch-sensitive failure and a successful explicit-chart run, rather than a blanket claim that every gradient or strong-field state is certified.

Project evidence: `analysis/rt-code-maintenance/shg-imagtime-parallel/LEAN_REPORT.md`, `lean-measured.json`, `force-audit.json`, `si2-lean-measured.json`, and `bto-singlepoint/measured.json`. Original and rejected candidate runs are retained under project data directories with their source/binary/input identities.
