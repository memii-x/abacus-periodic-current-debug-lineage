---
id: 20260910-123705-berry-polarization-phase-1-baseline-and-handoff
project: abacus-periodic-current-debug
created_at: '2026-09-10T12:37:05+08:00'
base_ledger_commit: 499993a8a6ae13cb737ff3e77f09d453ebe87e5c
status: merged
source_session: 01a08722-15c8-7891-b889-89501345d6de
title: Berry polarization Phase 1 baseline and handoff
---

- [repro] Phase 1 used formal source commit `e7deb90d789d58c72a920ff0628deba1e56be7b0` on remote branch `codex/td-shifted-erf-physical-time`; current remote verification returned the same full SHA. The HSE phase-map fallback branch returned `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063`. The local formal source checkout at `E:/agent projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage` is a dirty, divergent `feature/rt-field-symmetry-response-pbe` tree at `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e` and must not be treated as a clean Berry baseline.
- [repro] The e7 HfAlO layout binary on host 125 is `/public/home/hlx/zya/opt/abacus-patched/td-e7deb90d-20260909/bin/abacus_td_e7deb90d_obs_125`, SHA-256 `2355e96c449a62bc85f1e2a7d4eb4d3860da00c7f486cf4d4232de9529c86aee`. The short layout evidence is under `/public/home/hlx/zya/work/hfoal_layout_perf_e7deb90d_20260909/`; the three micro INPUT SHA-256 values and common STRU hash are recorded in `studies/berry-polarization-phase1/README.md`.
- [evidence] Identical short microbenchmarks measured total wall times 747.67 s (64 MPI x 1 OMP), 735.79 s (32 x 2), and 756.77 s (16 x 4). Berry totals were 117.98, 190.59, and 355.04 s; the timer had two calls, so the corresponding per-call averages were 58.99, 95.30, and 177.52 s. The previous layout choice `32 x 2` is only a full-wall layout result, not a scaling certificate.
- [evidence] In e7, `after_scf` calls `should_sample_td_observable` and only sampled steps run `td_berry_phase_output` and `Macroscopic_polarization`; `out_freq_td` gates restart output only. `Macroscopic_polarization` loops all three directions. Each LCAO link constructs the midpoint matrix with `cart_At_end`, performs two ScaLAPACK GEMMs, distributed LU, determinant/pivot handling, and `MPI_Allreduce(MPI_PROD)`.
- [learning] Precision risks requiring matched controls are: unchecked LU `info`, unnormalized complex link-product before `log(zeta).imag()`, final wrapped branch mapping without time unwrap, one first-link `dk` reused across a string, endpoint field time layer, one-time NAO overlap table initialization for moving-ion scope, and MPI product-reduction order. `MPI_THREAD_MULTIPLE` does not by itself authorize outer k-string OpenMP parallelism because ScaLAPACK/BLACS descriptors and communicators are shared.
- [decision] Do not implement an optimization in Phase 1. The first reviewable Phase 2 gate is diagnostic instrumentation in the exact e7 path for allocation/zero, overlap construction, GEMM-1, GEMM-2, LU, determinant/pivot, and Allreduce, followed by fixed-physics 64-core layout and numerical A/B matrices.
- [handoff] The complete handoff is `C:/Users/15425/.codex/worktrees/47a8/abacus代码检查/studies/berry-polarization-phase1/README.md`. It records source/remote/binary identity, dirty state, INPUT/STRU hashes, timer interpretation, call-chain locations, formula-level precision audit, unresolved items, and stopping conditions. No source commit, build, or scheduler side effect was made.
