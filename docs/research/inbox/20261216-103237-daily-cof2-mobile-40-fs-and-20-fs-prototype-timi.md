---
schema_version: 2
id: 20261216-103237-daily-cof2-mobile-40-fs-and-20-fs-prototype-timi
project: abacus-periodic-current-debug
created_at: '2026-12-16T10:32:37+08:00'
base_ledger_commit: a37ed64cf27e0d7211c8d334102cc6eadf733408
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily CoF2 mobile 40 fs and 20 fs prototype timing
topic: research-ops
---
- [evidence] @run 12/16 10:29 CST，57638.177 的 40 fs 保存核 768 份 WFC、四个 H/S 块，MD800 对 q4000。两条生产轨均运行。原窗口提示运动基组连接项未开，不凭轨迹间微小磁差下结论。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/submission-receipt.json
- [evidence] @method 58733.0 对 .177 历史首 20 fs，32 物理核、4×8，原生计时 139764.84→8157.01 s，17.13 倍。cu05 另一插槽并行，cu06 独占，非同机严格对照。58735.0 运行及存盘成功，.1 仍跑。Hub 两次唤醒均遇同窗口已有写者，核实原负责人持续跟进，不重复派发。Evidence: analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p4/continuous/results.json
- [handoff] @run 737430 已有用户授权一次换节点后继 737579，10:29 仍在 Gold5120 排队，待原负责人核场力与磁序，不再自动重试。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/peer-dense/retry1/submission-receipt.json
