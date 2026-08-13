---
id: 20260810-155727-root-artifact-script-reorganization
project: abacus-periodic-current-debug
created_at: '2026-08-10T15:57:27+08:00'
base_ledger_commit: c5486469280d0f50033073401fb22631a478bbf5
status: merged
source_session: 019fcd88-6701-72e3-91d5-6b9b528feb58
title: root-artifact-script-reorganization
---

- [repro] Seven stage-summary PPT files and their seven paired inspect records moved from the project root to `artifacts/presentations/stage-summary-202608/`; SHA-256 values were unchanged after the move. The final deck remains `ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx`.
- [repro] Eight July current/polarization analysis scripts moved from the project root to `analysis/scripts/current-polarization-202607/`; all eight passed Python AST parsing after relocation.
- [decision] Root navigation and tracked thread-digest links now point to the classified locations. Two scripts that derived output paths from `__file__` were adjusted to preserve their original project-level `results/` destination.
