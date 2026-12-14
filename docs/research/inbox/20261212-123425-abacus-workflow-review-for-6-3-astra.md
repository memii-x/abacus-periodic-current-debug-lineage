---
schema_version: 2
id: 20261212-123425-abacus-workflow-review-for-6-3-astra
project: abacus-periodic-current-debug
created_at: '2026-12-12T12:34:25+08:00'
base_ledger_commit: f0f7e77ee945964c744102b1e833479605130128
status: merged
source_session: 01a1ce04-2e2b-75c0-9158-89ff605b5e3b
title: ABACUS workflow review for 6.3 Astra
topic: research-ops
---

- [evidence] @method 12/12 评审复现 736237 默认检索漏掉撤回决定、冻结二次读取漏列并发追加、写者会话子串误认以及全量重建会重置 55 条分析状态。单次读取补丁仅在隔离副本通过 8 项测试，规则与两份提示词均为候选，待采用。Evidence: studies/research-ops/workflow-review-20261212.md。
- [decision] @method 12/12 12:56 已按授权采用两条精简提示词，排期与通知未改。已安装单次读取修复，736237 实查首条可见用户撤回决定。索引与认领修改待联验。Evidence: studies/research-ops/workflow-review-20261212.md。 Updates: 同条目前次评审。
- [evidence] @method 12/12 13:14 本窗口完成 E03 规则与六个技能入口精简、认领和索引保护、看板链接及构建前后校验。作业检索分开原回执和后继，冻结与指定归档不清队列。40 项回归通过，真实索引仅生成临时预览，四节点只验脚本与隔离保护。后续按原排期观察，不据字符数推断 token 节省。Evidence: studies/research-ops/workflow-review-20261212.md。 Updates: 本任务采用记录。
- [decision] @method 12/12 15:16 E03 按用户要求，一次性试算和图直接交付，身份只在对应回执保存。预览不算哈希，单报告只出 HTML，批次摘要不再复制逐例校验表。隔离回放 18 图指标和 SnSe 两批 168 份输入/脚本一致。Evidence: AGENTS.md#项目入口与记忆。
