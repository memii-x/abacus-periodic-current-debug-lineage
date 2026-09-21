---
id: 20260919-131314-quasistatic-defect-history-and-adapter-tests
project: abacus-periodic-current-debug
created_at: '2026-09-19T13:13:14+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: unrecorded
title: quasistatic defect history and adapter tests
---

- [decision] Accepted bare-history admission requires independent `converged` and `algorithm_accepted` evidence; `force_save` is recorded on accepted snapshots but cannot establish or veto acceptance. Evidence: `source/source_lcao/module_rt/rt_defect_history.{h,cpp}` and `test/rt_defect_history_test.cpp` in the exploratory worktree.
- [evidence] Reconfigured with WSL Ubuntu/GNU 11.4 and built the three C++11 targets; CTest passed `3/3` (`compensation`, `history`, `adapter`). Evidence: `/tmp/abacus-rt-defect-cmake` and `ctest --test-dir /tmp/abacus-rt-defect-cmake --output-on-failure -R "MODULE_LCAO_tddft_rt_defect_(compensation|history|adapter)_test"`.
- [handoff] Adapter and history remain disabled from production flow; CMake registration is exploratory only. No commit or push was made; parent agent must review and decide any later production wiring.
- [decision] Added an explicit provider workflow: startup commits exactly one initial plus two provider endpoints transactionally; each trial validates four-point curvature, calls the concrete stage provider through the adapter, normalizes a private corrected-psi copy, and commits only independent `converged && algorithm_accepted` evidence. Rejected startup/trials leave accepted history unchanged and never raw-fallback. Evidence: `source/source_lcao/module_rt/rt_defect_workflow.{h,cpp}`, `test/rt_defect_workflow_test.cpp`, and `docs/advanced/input_files/rt-defect-workflow-design.md`.
- [evidence] Unified CMake registration now includes startup, stage, and workflow sources/targets. WSL/GNU 11.4 CTest passed `3/3` for `MODULE_LCAO_tddft_rt_defect_(startup|stage|workflow)_test`; workflow test exercises concrete LAPACK startup/stage providers, adapter application, normalization, accepted commit, SCF rejection, adapter rejection, metadata rejection, and restart. Evidence: `/tmp/abacus-rt-defect-cmake`.
- [handoff] Existing production `evolve_psi`/TDDFT solver still lacks explicit complete K/KCs, stage Gram factors, bare four-endpoint accepted state, and independent algorithm-acceptance provider; no production hook or INPUT/PARAM switch was added. Strict provider compile required `-Wno-unused-parameter` only for pre-existing unused parameters in `source_base/module_container/base/third_party/lapack.h`; CMake/CTest passed without that override.
