# 2026-10-19 ABACUS 项目记忆统一审计与整理报告

固定账本：`work/research-ledger`；审计冻结时间：`2026-10-19T03:32:43.840316+08:00`；基线：`2026-10-15-input-manifest.json`。本轮按 checkpoint-project-memory 的 merge-protocol / delta-schema 执行；不提交、重提、重跑、取消科学作业，不发送网页消息。

## 输入清单与冻结

- 10/15 manifest 中继续存在且 hash 未变的对象：31 个，旧分类按 hash 复用。
- 变化/新增 pending 文件：18 个，其中 Markdown delta 18 个，旧版 Berry JSON/身份对象按原 unresolved 规则保留。
- 变化/新增 SessionEnd marker：68 个；其余 marker 未重扫。marker 只记录状态与 transcript 可见性，不把会话自述当独立科学证据。
- 变化条目：530；分类 `new=310`、`refinement=191`、`duplicate=0`、`conflict=3`、`supersession=26`。

## 逐条分类和覆盖

完整逐条表见 [JSON](2026-10-19-item-classification.json) 与 [Markdown 表](2026-10-19-item-classification.md)。每条变化内容都有唯一分类、证据处置和目标路径；未变化内容沿用 10/15 的原条目 hash/分类映射。

| 主题/输入组 | 条目数 | 分类/处置 | 目标覆盖 |
|---|---:|---|---|
| `20260929-132432-dojo-atlas-response-extraction-preview.md` (rt-analysis-skill) | 43 | refinement=38, conflict=1, supersession=4; `provisional/open` unless engineering-scoped | AUDIT_GAPS.md#AG-79 |
| `20261013-143513-ws2-shift-current.md` (rt-analysis-skill) | 40 | refinement=40; `provisional/open` unless engineering-scoped | AUDIT_GAPS.md#AG-79 |
| `20261013-232126-rt-scf-threshold-and-raw-force-components.md` (rt-code-maintenance) | 27 | refinement=24, conflict=1, supersession=2; `provisional/open` unless engineering-scoped | CLAIMS.md#C-104 / AUDIT_GAPS.md#AG-74 |
| `20261014-150608-two-upstream-pr-patches-awaiting-user-review.md` (rt-code-maintenance) | 82 | refinement=78, supersession=4; `provisional/open` unless engineering-scoped | CLAIMS.md#C-104 / AUDIT_GAPS.md#AG-74 |
| `20261014-235820-alp-alas-nonlinear-signed-jp-closure-and-orienta.md` (systematic-rt-validation) | 12 | refinement=11, supersession=1; `provisional/open` unless engineering-scoped | CLAIMS.md#C-105 / AUDIT_GAPS.md#AG-75 |
| `20261015-124733-hse-foundational-note-structure.md` (hse-current) | 3 | new=3; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#HSE-FOUNDATION |
| `20261015-172833-efish.md` (rt-agent-skill) | 2 | new=2; `provisional/open` unless engineering-scoped | IDEAS.md#I-059 / AUDIT_GAPS.md#AG-78 |
| `20261015-182022-gaas.md` (rt-agent-skill) | 25 | new=24, conflict=1; `provisional/open` unless engineering-scoped | IDEAS.md#I-059 / AUDIT_GAPS.md#AG-78 |
| `20261016-134428-research-task-and-analysis-governance.md` (research-ops) | 50 | new=48, supersession=2; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RESEARCH-OPS |
| `20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md` (shg-kpoint-symmetry) | 84 | new=80, supersession=4; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#SHG-RESTORATION / AUDIT_GAPS.md#AG-77 |
| `20261017-003425-research-loop-vertical-slice-20261017.md` (abacus-periodic-current-debug) | 49 | new=47, supersession=2; `provisional/open` unless engineering-scoped | CURRENT.md#2026-10-19 |
| `20261018-171156-old-registered-abacus-version-cleanup-after-timi.md` (workspace-layout) | 2 | new=2; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#WORKSPACE-CLEANUP |
| `20261018-172059-linbo3-tight-scf-large-step-extrapolation-and-hf.md` (systematic-rt-validation) | 17 | new=16, supersession=1; `provisional/open` unless engineering-scoped | CLAIMS.md#C-105 / AUDIT_GAPS.md#AG-75 |
| `20261018-200331-rt-response-solver-memory-state-handoff.md` (rt-response-solver) | 2 | new=2; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RT-RESPONSE-SOLVER / AUDIT_GAPS.md#AG-76 |
| `20261018-201131-rt-response-solver-source-and-memory-backend-aud.md` (rt-response-solver) | 54 | new=51, supersession=3; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RT-RESPONSE-SOLVER / AUDIT_GAPS.md#AG-76 |
| `20261018-205419-rt-response-observation-bundle-and-external-esti.md` (rt-response-solver) | 11 | new=11; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RT-RESPONSE-SOLVER / AUDIT_GAPS.md#AG-76 |
| `20261018-210231-rt-response-native-adapter-engineering-handoff.md` (rt-response-solver) | 15 | new=14, supersession=1; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RT-RESPONSE-SOLVER / AUDIT_GAPS.md#AG-76 |
| `20261018-211220-rt-response-execution-client-and-isolated-runtim.md` (rt-response-solver) | 12 | new=10, supersession=2; `provisional/open` unless engineering-scoped | KNOWLEDGE.md#RT-RESPONSE-SOLVER / AUDIT_GAPS.md#AG-76 |

## 实际主题整理变更

- 更新 `CURRENT.md`：加入 10/19 当前边界，明确 RT response solver 工程链、LiNbO3/HfO2 新控制、AlP/AlAs 与 PR hold 的现状；不把 scheduler 或 synthetic test 当科学验收。
- 追加 `CLAIMS.md` C-104–C-106：分别登记 solver 工程证据、LiNbO3/HfO2 受限诊断、任务/作业/分析索引治理。
- 追加 `AUDIT_GAPS.md` 74–79：保留 PR/私有链分离、大步长序列、solver 真实验证、sewing timing scheduler、GaAs 候选和 EFISH 撤回边界。
- 追加 `IDEAS.md` I-059–I-061：solver 首个真实 slice、PR 用户 review、GaAs 候选评估。
- 追加 `KNOWLEDGE.md` 方法入口：native-memory response solver、large-dt extrapolation、TASKS/JOB_INDEX/ANALYSIS_INDEX。
- 追加 `VERSION_LINEAGE.md` 与 `TEST_FAMILIES.md` 的 solver / large-dt 工程谱系和测试族。正文只保留一处，详细证据由 delta 原文、analysis/studies 入口和本报告链接。

## 未决项与发布/清理处置

- 变化项大多是 provisional/open 或 supported-engineering；没有任何新条目被提升为物理/生产接受。54126–54133、54278/54279、54292–54303 等作业只保留目的、参数、目录和回执引用，不补 scheduler 终态或科学结果。
- 68 个变化/新增 marker 未清理；transcript 缺失、覆盖不完整或只涉及工程会话，均 fail-closed。
- 18 个变化/新增 delta 外部文件均保留 pending；没有 delta 达到“全部条目已覆盖、发布后远端 SHA 核对、冻结 hash 未变”的完整清理门。旧输入仍可从 state_root 读取，canonical ledger 仅收纳本轮安全的摘要与边界。
- 尚未执行科学判断所需的远端作业刷新；SSH/scheduler 结果不能由历史快照推断。

## 验证记录

- `project_memory.py validate` 将逐一检查本轮变化 Markdown delta；本报告与 JSON/Markdown 分类表以 UTF-8 写入。
- `RUNS.tsv` 14 列未改写；本轮没有新增未经 scheduler/identity 核实的 RUNS 行。
- 将检查重复 C/I/AG/TF ID、Markdown 链接、TSV 字段、`git diff --check`，并记录在 `2026-10-19-validation.json`。

## 发布状态

本轮 canonical 变更已提交并推送：ledger commit `632078cd3f99665a126e1a5675bedba814729a33`，GitHub `ls-remote` 返回相同完整 SHA；工作树 clean。冻结 pending/marker hash 复核仍无漂移，但没有对象满足完整覆盖清理门，因此不清理任何外部 pending 或 marker。
