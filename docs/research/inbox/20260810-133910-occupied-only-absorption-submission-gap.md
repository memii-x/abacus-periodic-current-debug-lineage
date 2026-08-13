---
id: 20260810-133910-occupied-only-absorption-submission-gap
project: abacus-periodic-current-debug
created_at: '2026-08-10T13:39:10+08:00'
base_ledger_commit: 8832e4d126a317f26f61bb14d4b585c6b15b478a
status: merged
source_session: unrecorded
title: occupied-only absorption submission gap
---

- [conflict] The four planned MoS2 `occOnly_beta7_r1` absorption Jobs were described in the 2026-08-09 design as authorized for submission, but no Run receipt exists and no completed result can be compared. Evidence: `docs/superpowers/specs/2026-08-09-mos2-occupied-only-absorption-design.md`; exact-name search of the RT Studio run registry under `E:/cc projects/abacus-preprocess-project/.abacus-workbench/runs` returned no matches; 125 Slurm accounting and `/public/home/hlx/zya/work` contain no corresponding Job or directory as of 2026-08-10 13:39 CST.
- [handoff] Do not treat `mos2_k881_dt00024/00048/00096/00192_abs25_occOnly_beta7_r1` as submitted or completed. The next action is to create and submit the four Runs under scientific Project `mos2_absorption_occ_only_beta7_20260809`, then compare them one-to-one with legacy/native Jobs 47722-47725.
