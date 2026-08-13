---
id: 20260810-140401-occupied-only-absorption-runs-submitted
project: abacus-periodic-current-debug
created_at: '2026-08-10T14:04:01+08:00'
base_ledger_commit: c5486469280d0f50033073401fb22631a478bbf5
status: merged
source_session: 019fe233-ef48-7112-8825-a31527d5ce8f
title: occupied-only absorption runs submitted
---

- [repro] Built the formal 125 pure occupied-only beta7 binary from GitHub-verified branch `codex/beta7-occupied-propagation-20260804`, commit `5a96e82ee1505832898576d1ff0b873c9f4c37be`. Build Run 48277 completed `0:0`; executable `/public/home/hlx/zya/opt/abacus-patched/beta7-occupied-only-5a96e82-20260810/bin/abacus_beta7_occupied_only_5a96e82_125`, SHA-256 `aa026aecae03fce99a55ba6a0a36d863cae1bfd4b90778e7889eaee43209dcbb`, version `v3.11.0-beta7`. Build attempt 48276 failed before compilation because old Git checkout rewrote two binary example artifacts and is excluded.
- [evidence] By explicit user request, bypassed RT Studio and submitted the four MoS2 occupied-only absorption Runs directly to 125 Slurm under `/public/home/hlx/zya/work/mos2_absorption_occ_only_beta7_20260809`: dt 0.0024 -> 48278, 0.0048 -> 48279, 0.0096 -> 48280, 0.0192 -> 48281. Initial scheduler verification found all four `PENDING`; each uses 1 node, 4 MPI ranks, 16 OpenMP threads/rank and `I_MPI_PIN_DOMAIN=omp`.
- [repro] Each new INPUT/STRU/KPT is byte-identical to its mapped legacy/native Run 47722-47725; only the Slurm Job name and executable path changed in `omp_sub.sh`. Full hashes and mapping: `E:/agent projects/codex/abacus代码检查/results/mos2_occ_only_absorption_20260810_submission.md`; identical remote receipt: `/public/home/hlx/zya/work/mos2_absorption_occ_only_beta7_20260809/PROVENANCE.md` (SHA-256 `cd79f0573f4fc983548784c0bff023edc17b435b5dc5f2edf21479b8102d38ae`).
- [handoff] These bypass Runs are not registered in RT Studio. Monitor scheduler IDs 48278-48281 directly; after completion, verify active-band diagnostics and output completeness before applying the established absorption postprocessing against 47722-47725.
