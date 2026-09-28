# 2026-09-29 项目记忆审计与共享状态整理

范围：固定账本 `work/research-ledger`；审计起点和远端分支均为 `58b82b2185a9abd99af99d64c4950c5e393fad2e`。项目根其他任务的未提交文件未纳入本次账本提交。没有提交、重提、重跑、取消或改变科学作业。

## 输入、分类与证据

- [冻结清单](2026-09-29-input-manifest.json)：26 份 Markdown delta 共 524 条、3 份 Berry 身份 JSON，共 527 条；46 个 `pending-review` SessionEnd marker。清单含逐文件大小、SHA-256、前次哈希比较和 transcript 可读性。前次 25 个输入中有 2 份追加了 10 条；旧 marker `01a0c837-...` 的 transcript 路径更新，现可读；新增 marker `01a0e648-...` 可读、`01a0e74b-...` 无 transcript。全队列目前 12 个可读、9 个路径失效、25 个无路径。
- 前次 473 条沿用 [9/28 逐条分类](2026-09-28-item-classification.md)及其链接的 9/24、9/21 分类；本轮 [54 条分类表](2026-09-29-item-classification.md)逐条覆盖新增内容：`new=22`、`refinement=20`、`duplicate=0`、`conflict=0`、`supersession=12`。累计为 `new=282`、`refinement=162`、`duplicate=4`、`conflict=19`、`supersession=60`。分类是账本关系，不是科学接受等级；旧 19 项冲突继续 open。
- 核对了项目根的直接预检、单/批量监测、AlAs 镜像/滤波脚本、零场提交回执、RT 分析主题说明和安装的 atlas 脚本的本地存在及 SHA-256。它们支持方法入口与产物身份；未据 demo 或合成测试认证真实材料/频谱。
- 2026-09-29 00:48 CST 经 `tools/rt_run_monitor/batch_status.py` 对 host 125 做一次真实只读查询：53740–53743 为 `COMPLETED 0:0`，查询器未读取 ABACUS 日志，故其状态仍是 `unverified`；53756–53758、53763、53764 为 `RUNNING`。LiNbO₃ delta 另报告匹配的运行标记与输出计数，尚无 J/P/F 科学分析。该快照仅对查询时刻有效。

## 本次已应用的整理

- 将旧 [CURRENT 全文](../history/CURRENT-through-2026-09-28.md)和 [KNOWLEDGE 全文](../history/KNOWLEDGE-through-2026-09-28.md)原样保留为历史快照；新 [CURRENT](../CURRENT.md)只放科学主线、共享工作状态和按需查找表，新 [KNOWLEDGE](../KNOWLEDGE.md)按运行、J/P/F、频谱、源码与记忆写入五类组织方法。旧调度快照不再混作当前状态；无锚点入链需要迁移。
- [协议](../PROJECT_MEMORY_PROTOCOL.md)同步 schema v2 的 topic、单条 `@route`、轻量作业四要素、分类与证据等级分离，以及审计后即时整理、哈希/发布/清理门；旧 v1 delta 不改写。
- [RUNS.tsv](../RUNS.tsv)将已有 53740–53743 四行从旧 pending 快照更新为调度完成但科学未验收，并新增 53763/53764 两个有回执身份的零场控制。保留 14 列，不把调度完成提升为科学结论。
- [AUDIT_GAPS](../AUDIT_GAPS.md) 的 AG-51–53 和 [TF-ALP-ALAS-K16](../TEST_FAMILIES.md)消除旧排队叙述，记录 AlAs 快/慢滤波只是短窗描述；失败原因、真实零场响应和最终张量仍 open。
- 稳定的阅读与诊断流程写入 [学习笔记](../../learning/09-rt-analysis-workflow.md)：材料优先 J/P/F 图、同尺度场零差分、同物种与对称等价的区分、数值噪声和频谱适用边界。该笔记是方法说明，不产生新的材料结论。

## 未决与队列处置

- 旧 Berry source-identity JSON 与当前谱系、准静态系数 AG-49、缺失 transcript、AlAs 失败成因，以及未完成的真实材料/频谱门没有因整理而解决。RT Studio J/P/F 实时展示已由用户暂缓；`abacus_absorption` 的 dry-run 占位仍不能当成频谱计算。
- 虽有安全的账本增量，旧冲突和 transcript 覆盖仍阻止宣告 29 份输入与 46 个 marker 全部处理完成。本轮不把 pending 原文标为 `merged`，不归档到 inbox，不清除或修改任何外部 pending/marker。以后只有逐项覆盖、冲突解决、发布核对和冻结哈希复核全部通过，才清理对应输入。
- 新增的 `01a0e648-...` 会话已有四份 delta 和可读 transcript，但完整会话覆盖未独立证明；`01a0e74b-...` 无 transcript。二者保持 `pending-review`。

## 验证与发布边界

26/26 份 Markdown delta 通过 schema 结构验证；`RUNS.tsv` 为 180 条数据行、14 列、无重复 run ID；CLAIMS/IDEAS/TEST_FAMILIES 分别有 81/51/45 个唯一 ID；本轮修改页的内部链接无断链，`git diff --check` 通过。报告的输入清单与分类表覆盖全部新增条目；旧内容由前次逐条分类追溯。冻结哈希将在发布前复核。账本的最终提交、推送和远端完整 SHA 在本次交接中报告；若发布失败，外部队列继续保留。
