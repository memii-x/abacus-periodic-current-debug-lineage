---
schema_version: 2
id: td10-v1-integrated-review-01a273d1-20261222
project: abacus-periodic-current-debug
created_at: '2026-12-22T19:50:03+08:00'
base_ledger_commit: 13d9a58ed6eef908f630e8ad24531a72f5cffa36
status: merged
source_session: 01a273d1-489c-7a00-b44c-ff5424d5fa22
title: TD10 v1.0 连续重构的独立复核与强场力归因
topic: rt-code-maintenance
---

- [handoff] @current 承接 td10-v1-review-01a273d1-20261222。用户要求原开发窗口开启目标模式、不中途停下。独立审查 aa335241c 到 d5dda2985，已指出 a02cc92c6 冲突判断函数漏接并复核修正 83fb814d2。候选包内二进制哈希与 b717 及运行记录一致，源码 7,577 个文件逐项同私库 git archive。实测范围仅 125，Si 极小正占据带的逐轨道量不能称为逐带等价。
  submissions/rt-code-maintenance/td10-integrity/v1-final/evidence717.tgz
  data/rt-code-maintenance/td10-v1-candidate/TD10-v1.0-rc-d5dda2985.tar.gz
- [handoff] @current AlN 4 原子 324 k、8×8、25–25.5 fs、每五步求力存档、原始力、无电流。50 步推进 v0.5.4 25.75 秒，本轮起点 18.53 秒，d5dda2985 18.86 秒。已独立核同档场及矢势，接缝后十个力帧最大差 8.60e−11 eV/Å 对本轮起点。用 1e−10 分段参照 p2_strict + w03_strict 看，v0.5.4 峰值 3.98e−3，早期 v0.6 3.85e−4，候选 7.78e−4。区分参考误差、重构增量与跨版本性能。
  submissions/rt-code-maintenance/td10-integrity/v1-final/strict.json
  submissions/rt-code-maintenance/td10-integrity/v1-final/fields717.tgz
