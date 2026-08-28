# 2026-08-28 跨任务项目记忆统一审计

## 输入清单

- 账本起始 commit：`552d3f1ea4c7016407a14d0021d9945cd23ae8b2`；起始工作树 clean。
- 外部 pending delta（2）：
  1. `20260825-231207-import-abacus-zstar-project`
  2. `20260825-234252-mos2-small-field-projection-validation`
- `SessionEnd` audit marker（2）：`01a00404-38ae-7533-bfb1-32e9ff233009`、`01a00414-9929-7df1-a13b-9a830a79ec1d`。
- 两个 delta 的 `base_ledger_commit` 均等于审计起始 commit；无旧 base 引起的额外语义冲突。

## 证据核验

- 迁移：重新枚举 `F:\Codex-transfer\abacus-zstar-project`。源共 682 个文件、535,919,634 bytes；排除唯一冲突 `AGENTS.md`（7,251 bytes）后，681 个文件、535,912,383 bytes 在目标根逐相对路径和大小匹配，0 missing、0 mismatch。源/目标根均无顶层 `.git`，且两个 `AGENTS.md` SHA-256 不同。
- 本地产物：重跑 `analysis/mos2-projection-validation-20260824/analyze_results.py`，复现 `Jy` 比 `1/2.000004/4.000004`、`ΔPy` 比 `1/2.000000/3.999874`、力与投影基线。七个 INPUT SHA-256 已按 Jobs 48784–48790 顺序写入 `RUNS.tsv`。
- 场谱：用同一 PyATB spectrum 与离散 `dE/dt` 算法复算。本批 `c=1e-3` fast-small/slow-current 权重比为 `0.002036099/0.002431766`；历史 `t0=7.5236 fs`、`k=.4575 fs^-1`、`c=5.6426707e-7` slow reference 为 `0.984660475/0.788612316`。
- scheduler：仅只读执行 `sacct`。Jobs 48784–48790 均为 `COMPLETED 0:0`；远端七个目录的 current、force、projection summary 均非空，每个 case 都有 3 组、每组 144 k 点的 WFC snapshot。本轮未提交、重提、取消或重跑任何科学作业。
- Git/二进制：服务器源码 HEAD 为 `de6c49fe1fde02409c638f8415f19f41120f4a7f` 且 clean；二进制 SHA-256 实测为 `4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`。GitHub SSH 443 fetch/ancestry 证明该 run commit 是 `feature/td-projection-active-mask-20260822` 当前远端 tip `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4` 的祖先。

## Delta 逐条分类

下表的 item 编号按归档 delta 正文 bullet 顺序。

### `20260825-231207-import-abacus-zstar-project`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | 复制统计经本轮重新枚举验证；迁移边界进入 `CURRENT/KNOWLEDGE/AUDIT_GAPS`。 |
| 2 | refinement | 根治理文件不得被下层快照放宽是既有规则；补唯一碰撞及不同哈希的具体证据。 |
| 3 | new | 无顶层 Git 的身份边界写入 current/knowledge/gap；不把迁移目录升级为源码版本。 |

### `20260825-234252-mos2-small-field-projection-validation`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | scheduler、远端完整性、binary/source identity 和七个 INPUT hash 进入 `RUNS/VERSION_LINEAGE`。 |
| 2 | new | 小场 `J/P/F` 线性与 Born 力进入 C-029、run 和测试族。 |
| 3 | new | projection baseline 高于小场 excess 的边界进入 C-029、knowledge、learning 和 gap。 |
| 4 | conflict + refinement | delta 对历史推导的修正经独立离散谱复算成立；它与 submission manifest 的 slow-reference 描述冲突，C-030 明确保留 Job 48790 的非等价边界。 |
| 5 | new | conservative-cutoff reference / fixed-k amplitude ladder 进入 I-025 和 gap。 |

## SessionEnd 分类

| session | 分类 | 覆盖/动作 |
|---|---|---|
| `01a00404...` | conflict | marker 仍无 transcript path；无法证明没有未归档持久内容，继续保留 `pending-review`。 |
| `01a00414...` | conflict | marker 仍无 transcript path；无法证明没有未归档持久内容，继续保留 `pending-review`。 |

## 合并结果与边界

- 有证据支撑的内容已路由到 `CURRENT/CLAIMS/RUNS/IDEAS/AUDIT_GAPS/KNOWLEDGE/VERSION_LINEAGE/TEST_FAMILIES`，稳定用户学习进入 `docs/learning`。
- 两个 delta 原文归档到 `docs/research/inbox/` 并标记 `merged`。只有在本提交成功推送且远端完整 SHA 核对后，才清除对应外部 pending 文件。
- 两个旧 SessionEnd marker 因 transcript 缺失继续保留；没有足够证据时不补猜、不清 marker。

## 提交前检查

- 两个归档 delta 与外部原文正文一致，且均通过 `project_memory.py validate`。
- `RUNS.tsv` 全部为 14 字段，run key 无重复；claim、idea、test-family 与归档 delta ID 无重复。
- canonical Markdown 表列数一致；本轮未新增 Markdown link，所登记的本地资产路径均已核对存在。
- `git diff --check` 通过；最终 commit/push/SHA 核对结果由本次任务交付报告给出。
