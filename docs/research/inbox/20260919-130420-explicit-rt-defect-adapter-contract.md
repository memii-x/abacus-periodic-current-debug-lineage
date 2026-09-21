---
id: 20260919-130420-explicit-rt-defect-adapter-contract
project: abacus-periodic-current-debug
created_at: '2026-09-19T13:04:20+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: unrecorded
title: explicit RT defect adapter contract
---

- [evidence] Added exploratory explicit adapter files in `worktrees/quasistatic-defect-compensation-20260918/source/source_lcao/module_rt/rt_defect_adapter.h`, `.cpp`, focused `test/rt_defect_adapter_test.cpp`, and contract `docs/advanced/input_files/rt-defect-adapter-contract.md`. Adapter has no GlobalV/GlobalC/PARAM dependency, accepts caller-supplied stage Gram factors and full K or packed K*Cs action, packs non-contiguous active global columns, scatters only active columns, and rejects row-major/local/distributed input.
- [evidence] Standalone C++11 WSL check passed: `wsl.exe --cd '/mnt/e/agent projects/codex/abacus代码检查/worktrees/quasistatic-defect-compensation-20260918' g++ -std=c++11 -Wall -Wextra -pedantic -Isource -o /tmp/rt_defect_adapter_test source/source_lcao/module_rt/test/rt_defect_adapter_test.cpp source/source_lcao/module_rt/rt_defect_adapter.cpp source/source_lcao/module_rt/rt_defect_compensation.cpp`; run `/tmp/rt_defect_adapter_test` returned `rt_defect_adapter_test: PASS`.
- [evidence] The same standalone test also passed under WSL AddressSanitizer/UndefinedBehaviorSanitizer (`-fsanitize=address,undefined -fno-omit-frame-pointer -O1`), returning `rt_defect_adapter_test: PASS`.
- [decision] Eligibility is explicit and narrow: fixed ions, CPU non-tensor, CN0, stype2, PBE/no EXX/DFT+U/nonlocal additions, equal active occupations, positive explicit k-point weight, constant dt/frame, accepted history, and one-rank global full column-major matrices. Disabled mode returns before validation/core and leaves C untouched; persistence `force_save` is not accepted history.
- [handoff] No CMake or production evolve_psi/evolve_elec wiring was changed. `luna_compensation_kernel` should add target `MODULE_LCAO_tddft_rt_defect_adapter_test` with `test/rt_defect_adapter_test.cpp`, `../rt_defect_adapter.cpp`, and `../rt_defect_compensation.cpp`; production integration still needs a caller-owned accepted-history token, full-matrix gather/ownership contract, Gram-factor provider, and real RT observable validation.
