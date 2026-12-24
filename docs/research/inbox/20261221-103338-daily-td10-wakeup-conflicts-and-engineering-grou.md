---
schema_version: 2
id: 20261221-103338-daily-td10-wakeup-conflicts-and-engineering-grou
project: abacus-periodic-current-debug
created_at: '2026-12-21T10:33:38+08:00'
base_ledger_commit: 13d9a58ed6eef908f630e8ad24531a72f5cffa36
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily TD10 wakeup conflicts and engineering groups
topic: research-ops
---
- [evidence] @method 12/21 TD10 v0.5.4 的 125 58735.3412/.3415/.3417/.3419/.3422 五项唤醒失败均为原窗口 01a273d1 已有写者。核对原回执五项 program_exit 均为 0，发布回归已有批次报告，不重派。Evidence: analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v54/README.md
- [evidence] @method Hub 首批 904 项（125 的 492 条 TD10 登记及 391 条作业步、WSL 21 条缓存）均为工程验证或批内步骤，已关联 94 个报告入口，缓存核回 904 项，无待分析。lab 补查 262，WSL 未运行或不可用，未刷新其历史。并发新增的 58735.4506 留下轮。v0.6 时间片与续算对照仍由原窗口推进，保留 cu06。Evidence: analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/README.md
