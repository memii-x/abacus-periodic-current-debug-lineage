---
schema_version: 2
id: 20261213-122632-daily-cof2-zero-control-and-mobile-handoff
project: abacus-periodic-current-debug
created_at: '2026-12-13T12:26:32+08:00'
base_ledger_commit: f0f7e77ee945964c744102b1e833479605130128
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily CoF2 zero control and mobile handoff
topic: research-ops
---
- [evidence] @run 12/13 12:26 CST，737364.mu01|zero/run.exit=0+GV99+768WFC@03:52:38|01a23b3c 已派原负责人并核独立回执。零场 GV99 残差 9.7451e-9，同轮直接含场 0.13833，737350 已按用户要求停止；不能据此单独归因或比较两个收敛态。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/initialization-check/zero/submission-receipt.json
- [handoff] @run 12/13 12:25 CST，实际生产采用 57638.159，.177 全程可动及 .178 延迟释放均运行中。由原负责人核各自 10 fs 存档、30/30.05 fs 释放和最终原生退出。旧 737313/737314 不重提。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/submission-receipt.json
- [decision] @run 12/13 12:28 CST，737350|run.exit和comparison.exit均0但application.out SIGNAL15且WFC为0|01a23b3c 已核原负责人补写 stopped-by-user-incomplete。两处 shell 退出记录不能证明收敛，保持用户取消决定。Evidence: submissions/cof2-bias-photomagnetism/rt-mobile-533/initialization-check/submission-receipt.json
- [learning] @method 12/13 12:30 CST，修正 restore_observed_jobs 用旧快照假零覆盖主动取消的问题，同一 PBS 退出提示刷新时替换；两次修改均先复现后修复。test_board_refresh.py 15 项、workflow validate 通过，实采 737350 与 736237 已取消，737364 已结束且仅一条退出提示。工具和测试保留工作区未提交。Evidence: tools/rt_run_monitor/board_data.py
