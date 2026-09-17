---
id: 20260915-140411-berry-phase2a-wsl-review
project: abacus-periodic-current-debug
created_at: '2026-09-15T14:04:11+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: 01a08722-15c8-7891-b889-89501345d6de
title: berry-phase2a-wsl-review
---

- [evidence] Phase 2A shared LCAO determinant helper passed actual WSL ScaLAPACK tests with the same binary at 1 and 2 MPI; six pivot, near-singular, singular, overflow, underflow, and NaN probes passed the independent mpmath check. Dirty source identity: `0a404bd469732991422622758db1f158d0f54af305ba0391de56ddeae059e0ee`. Evidence: `E:/CodexData/.codex/worktrees/47a8/abacus代码检查/studies/berry-polarization-phase1/README.md`, rollout `01a08983-6d04-73e0-bbf4-3c0b8a9ec8e5`.
- [decision] Accept the Phase 2A diagnostic and small-matrix validation foundation only. This does not validate full ABACUS OFF/ON repeatability, HSE/LibRI, improved Berry accuracy, or OpenMP speedup. Review: `E:/CodexData/.codex/worktrees/9f35/abacus代码检查/studies/berry-polarization-review/README.md`.
- [handoff] Next stage is a matched-source, matched-configuration OFF/ON short-input regression with repeatability controls, followed by local `prepare_midmatrix_pblas` OpenMP work only after the regression closes. Any remote compilation or scheduler run still requires explicit authorization.
