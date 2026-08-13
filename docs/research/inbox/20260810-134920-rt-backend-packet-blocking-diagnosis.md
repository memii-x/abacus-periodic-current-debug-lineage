---
id: 20260810-134920-rt-backend-packet-blocking-diagnosis
project: abacus-periodic-current-debug
created_at: '2026-08-10T13:49:20+08:00'
base_ledger_commit: c5486469280d0f50033073401fb22631a478bbf5
status: merged
source_session: 019fe233-ef48-7112-8825-a31527d5ce8f
title: RT backend packet blocking diagnosis
---

- [evidence] Two active RT Studio Review Packets reproduce the recurring pre-submission blocks. Packet `9fe3b660f6b24ff7bb08858a83e94611` is a restored stale proposal blocked because `rt-mpop-negE/INPUT` was absent at review time but later materialized. Packet `44c8830b2f4240ec9b3f39268b0deb5f` contains three `fig1_w2p75` Jobs whose candidate validation fails because `W.upf`, `S.upf`, and the W orbital are outside the configured `slurm_125` central resource index. Evidence: live API `GET /agent/review-packets/project_4ac21aeef51bc44b` on 2026-08-10; persisted files under `E:/cc projects/abacus-preprocess-project/.abacus-workbench/review-packets/`.
- [learning] The repeated block is before SSH/Slurm: `validate_stru_resources` accepts only references represented by the Profile resource index, while these WS2 Jobs use job-relative `pseudo_dir ../` and `orbital_dir ../` resources under `/public/home/hlx/zya/work/WS2`. Refreshing the current index cannot discover them because `slurm_125.resource_root` is `/public/home/hlx/zya/my_pseudo_orbital`. Direct remote sweep cloning is also explicitly unsupported in `prepare_sweep` v1, forcing a blank/raw-patch path with inadequate resource provenance. Evidence: `master/core/stru_parser.py`, `master/core/workbench_service.py`, and 125 read-only file inspection.
- [conflict] The remote `fig1_w2p75_E1p00/E1p25/E1p50_pos` scheduler Jobs exist, but RT Studio still records the corresponding local Jobs as draft with no Run, proving that the eventual submissions bypassed the blocked backend Packet and cannot be used as backend lifecycle evidence.
- [handoff] The occupied-only absorption batch has an additional prerequisite gap: no enabled `slurm_125` Runtime is registered for commit `5a96e82ee1505832898576d1ff0b873c9f4c37be`; only the later `d10ab1b` and `da4918481` beta7 Runtimes are registered. Do not submit until the backend supports exact source/relative-resource provenance and the pure occupied-only Runtime is registered.
