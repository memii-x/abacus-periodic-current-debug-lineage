---
schema_version: 2
id: 20261214-134924-daily-cof2-dense-grid-forces-and-paired-checkpoi
project: abacus-periodic-current-debug
created_at: '2026-12-14T13:49:24+08:00'
base_ledger_commit: f0f7e77ee945964c744102b1e833479605130128
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily CoF2 dense grid forces and paired checkpoints
topic: research-ops
---
- [evidence] @run 12/14 13:51 CST，737388.mu01|dense/application.out SHG_IMAG_FORCE_RY_BOHR atom5|01a23b3c 已派并核原负责人交付。与 57638.159 的 STRU_RE 和 KPT 一致，保留反铁磁序。两端原生 0，逐项复核六原子含场力。60×60×40 末步与 144×144×96 固定结构单点最大分量为 4.49e-5、3.83e-4 eV/Å，后者扣平均仍 3.24e-4，超过 1e-4。冷热初猜、运行环境、极化分支未隔离，不能单归因 FFT。Evidence: data/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/dense/force-comparison.csv
- [learning] @method Hub 两份窗口记录同分，原 owner_thread 未被解析。原负责人交付后只补该回执 source_session，原两份记录离线复验唯一指向 01a23b3c，未改历史唤醒记录。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/dense/submission-receipt.json
- [handoff] @run 12/14 13:48 CST，57638.177 与 .178 运行，双轨 10 fs 和 .177 的 20 fs 断点均核 768 份波函数、四个 H/S 分块与配套时钟。后续由原负责人核 .178 的 20 fs 和两轨 30/30.05 fs 释放对照。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/submission-receipt.json
