---
id: 20260918-232612-history-implementation-validation
project: abacus-periodic-current-debug
created_at: '2026-09-18T23:26:12+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: unrecorded
title: history implementation validation
---

- [evidence] Added independent finite-dimensional validation script `analysis/quasistatic-defect-theory/history_implementation_validation.py`; it uses an analytic 3x3 bare-block signal and actual accepted node times, without importing the existing propagator or C++ core. Repro command: `python analysis/quasistatic-defect-theory/history_implementation_validation.py`.
- [evidence] Script PASS: generic variable-step history derivative fine order `2.0024`; nominal-h equal-step substitution under the same variable nodes deteriorates to about `-1.008`. For bounded adversarial accepted bare-block noise `eps_B=2e-9 Ha`, clean history-channel bound order is `4.0006`, noise accumulation order is `0`, with fine plateau `2.667e-9` over `T=2` atomic time. Startup budget gives order `3.0023` for fixed `O(h^3)` startup error and `4.0` for `O(h^4)` startup error.
- [decision] History acceptance schema keeps `scf_converged`, `accepted`, `force_save`, `iter`, and `maxniter` separate; `force_save = conv_esolver || iter == maxniter` at `source/source_esolver/esolver_ks_lcao_tddft.cpp::ESolver_KS_LCAO_TDDFT::iter_finish` is persistence only and cannot promote an unconverged maximum-iteration state into accepted history. Matrix snapshots additionally require shape/dtype/layout/unit/time/frame/source-id/hash-or-ref for B/S/C/K.
- [handoff] Future ABACUS evidence still missing: committed/pushed source and binary/input identity, accepted bare-block snapshots with ordinary-frame/source-target A labels, actual metric residual values and approved normalization threshold, SCF residual-to-`eps_B` calibration, startup implementation evidence, and separate Berry/F/J h,h/2,h/4/reference/cost gates. The finite model does not establish fourth-order production behavior.
