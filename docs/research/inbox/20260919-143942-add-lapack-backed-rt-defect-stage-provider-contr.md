---
id: 20260919-143942-add-lapack-backed-rt-defect-stage-provider-contr
project: abacus-periodic-current-debug
created_at: '2026-09-19T14:39:42+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: unrecorded
title: Add LAPACK-backed RT defect stage provider contract
---

- [evidence] Added the single-rank, full-matrix LAPACK-backed stage provider, independent finite-dimensional test, and stage contract: `worktrees/quasistatic-defect-compensation-20260918/source/source_lcao/module_rt/rt_defect_stage.{h,cpp}`, `source/source_lcao/module_rt/test/rt_defect_stage_test.cpp`, and `docs/advanced/input_files/rt-defect-stage-contract.md`. The provider forms `L`, `L_A`, `L_AA`, `V`, `V_A`, and folded `B''` action through Cholesky plus triangular solves, and computes Gram roots with `zheev_`; no explicit inverse or production material path is used.
- [evidence] WSL Ubuntu C++11 validation passed with `g++ -std=c++11 -Wall -Wextra -pedantic -Isource -I. ... -llapack -lblas`: `rt_defect_stage_test: PASS`; Address/Undefined sanitizer build and run also passed. Scope is algebra/contract only; no CMake edit, material calculation, remote compile, or job submission.
- [decision] The provider contract rejects Rydberg-labelled bare matrices and non-atomic time, reports `Sdot=-E*S_A` metric residual with an explicit Frobenius scale, preserves caller-owned adapter contracts/eligibility, and exposes `fold_weighted_r_matrix` as an explicit R-block phase/weight hook without modifying `td_folding`.
- [decision] Unit and provenance fields default to unspecified/empty and are rejected until the caller supplies Hartree, atomic-time, atomic-field, frame tag, and source identity; this prevents an unlabelled test matrix from being mistaken for an ABACUS fold.
- [handoff] Integration owner must add focused target `MODULE_LCAO_tddft_rt_defect_stage_test` with stage test/provider, adapter, and compensation-core sources plus project LAPACK/BLAS linkage; production HContainer/R-block packing, eligibility, and full-to-active column ownership remain outside this provider.
- [evidence] Added an independent all-term nonzero-`E`/`dot E` complete-`K` oracle, a non-diagonal Hermitian-SPD `S` solve/Gram oracle, and startup `D_R=(4D_f-D_c)/3` plus arithmetic-only `h`-halving Richardson cancellation checks. WSL C++11 stage/startup/compensation tests and stage ASan/UBSan passed; `fill_adapter_request` now rejects failed metric reports. Numeric `A`, endpoint time/secant, source identity, and production metric provenance remain explicitly open in the stage contract.
