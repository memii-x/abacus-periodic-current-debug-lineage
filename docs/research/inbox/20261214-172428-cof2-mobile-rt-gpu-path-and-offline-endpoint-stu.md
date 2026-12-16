---
schema_version: 2
id: 20261214-172428-cof2-mobile-rt-gpu-path-and-offline-endpoint-stu
project: abacus-periodic-current-debug
created_at: '2026-12-14T17:24:28+08:00'
base_ledger_commit: a37ed64cf27e0d7211c8d334102cc6eadf733408
status: merged
source_session: 01a1da8e-8bdf-7e93-8b80-4d2c8118d647
title: CoF2 mobile RT GPU path and offline endpoint study
topic: rt-code-maintenance
---
- [evidence] @method 12/14 GPU 线完成只读研究。实跑 .177/.178 前 2000 步分别均摊 69.88/75.57 秒，10–15 fs 为 83.87/89.02 秒。每步电流窗口约 22 秒，每五步求力及收尾约 16 秒。移动分支强制 CPU，逐带电流未用现有 DMK 迹。20 fs 断点三点验证占据态解法与力的转置区别。先回放电流，再测按 k 分批的传播与跨 k 密度折叠。未实测 GPU，旧目标与队列继续暂停。Evidence: analysis/rt-code-maintenance/gpu-local/cof2-mobile-gpu/REPORT.md
