# 2026-09-21 follow-up unified project-memory audit

状态：部分合并、fail-closed 保留队列。该审计由统一审计任务触发；未提交、重提、取消或重跑任何科学作业。

## 输入清单

固定账本为 `work/research-ledger`，分支为 `docs/research-dialogue-ledger-20260805`。根 `.project-memory.yaml` 通过 include 指向 `work/research-ledger/.project-memory.yaml`；外部输入目录为 `E:/CodexData/project-memory-state/pending/abacus-periodic-current-debug`。

| 输入 | 字节数 | SHA-256 | 条目/状态 |
|---|---:|---|---|
| `20260918-010454-berry-precision-stable-phase-20260918.md` | 22298 | `6ec47be7b5bb7e39bbc667decae20d4ee268569a1fd202683ca3ebdd0430d4e7` | 57，保留 |
| `20260918-181217-berry-phase-current-hse-smoke-boundary.md` | 19929 | `95fc550f45f5c945986a69e2570977502b1d9adffe25d28bbdfbb3d2fa44476d` | 47，保留 |
| `20260920-001205-berry-current-source-hse-third-order-validation.md` | 5430 | `202dc10bf44043bca5cda5e52da56979b6d87903df279b38b7a60eb10ab21cc9` | 13，保留 |
| `20260921-124652-occupation-threshold-and-hfo2-k1-validation-2026.md` | 5214 | `9be345272e7e1947c4be8073ae3dfc98fafe2c6f8d302dc46eb2dc0268b6178b` | 12，部分合并但队列保留 |
| `berry-precision-order2-ao-reference-source-identity-20260918.json` | 5008 | `59a05de0389880b3ed41c64907ac5297098c2f642906608c43fe1f2133eb7fe3` | identity，冲突 |
| `berry-precision-order2-source-identity-20260918.json` | 3164 | `96f698bf6e83ca028dccd20354279cf1d9e6f0aaa0f74a4071ab24a2d9187385` | identity，冲突 |
| `berry-precision-stable-phase-source-identity-20260918.json` | 2222 | `7871be96e6bc30279cd25bd91d9377f6e9abe102ce5883d030275bc1e76dd0d9` | identity，冲突 |

另有 35 个 `pending-review` SessionEnd audit marker，完整 ID 列表见[输入 manifest](2026-09-21-followup-input-manifest.json)；活动 session `01a0c225-264c-7951-8844-f014a2dfa690` 已排除，不计入审计输入。四份 Markdown delta 均通过 `project_memory.py validate`。

## 分类结果

逐条分类共 132 项：`new=73`、`refinement=31`、`duplicate=0`、`conflict=8`、`supersession=20`。逐条结果见[分类表](2026-09-21-followup-item-classification.md)。Berry 临时 binary/log/source identity 因当前工作树与快照不一致，按 conflict/supersession fail-closed；没有把未验证的临时产物提升为科学结论。

## 本轮持久合并

- `C-076` 和 `I-049` 已改为只描述 MoS₂ x/y、AlP x/y/z、NaCl x 的原始单场候选门；HfO₂、GaP、铌酸锂明确排除。
- `CURRENT.md`、`KNOWLEDGE.md`、`AUDIT_GAPS.md` 和 `docs/learning/2026-09-21-half-propagation-mirror-gate.md` 已记录用户对 HfO₂ 电流结果的修正及新的证据边界。
- `C-077` 保留为 source-only 的 occupation-threshold 语义核对；不把 Job 53547 的物理结果写成已验证。
- `RUNS.tsv` 未新增 53546/53547/53548 的终态行：本轮到 125 的只读 SSH 22 端口连接超时，本地提交 receipt 不能替代 `sacct/squeue` 和远端输出。

## 原始曲线复核

分析没有使用场减零场信号。只减同一轨迹的初始 current/Berry 常数；`current_tot.txt` 第一列按 `efield_0.txt` 的 `dt=0.02 fs` 转成物理时间，力按 `MD_dump` 的 `0.1 fs` 采样，`t0` 不落网格时做线性插值。

| 材料/方向 | `t0` (fs) | 对称窗 (fs) | J 左右 RMS / 峰值 | P 中心 RMS / 峰值 | 同向 F 最大 RMS / 峰值 | `corr(∫J,P)` |
|---|---:|---:|---:|---:|---:|---:|
| MoS₂ x/y | 7.893601 | 6.50 | 0.767% / 1.330% | 0.840--0.969% / 1.383--1.547% | 0.062% / 0.163% | 0.999970--0.999982 |
| AlP x/y/z | 7.978746 | 6.62 | 0.709% / 1.220% | 0.591% / 0.915% | <0.001% / <0.001% | 0.9999997 |
| NaCl x | 2.308206 | 2.28 | 2.335% / 4.187% | 2.119% / 3.192% | 0.016% / 0.022% | 0.999991 |

采样场自身的 `E(t0+τ)+E(t0−τ)=F` 残差最大约 `0.031% RMS`。MoS₂ z 的场向 `P` 数值为零，J/P 闭合和相对 P 镜像指标失去意义，故不作正例。上述结果仅支持候选验证门，不是实际半窗截断/留出重建，也不是生产级“节约一半时间”证书。

## 校验与阻塞

- `RUNS.tsv` 表头和数据行均为 14 个 TSV 字段。
- C/I/TF 定义 ID 无重复；分类条目数与四份 Markdown delta 的 129 项加 3 个 identity 条目一致。
- manifest、分类表和本报告中的仓库内链接目标已检查；`git diff --check` 通过。
- 外部 pending 文件的字节数/SHA-256 与输入 manifest 一致；35 个 marker 仍为 `pending-review`。
- 125 的 SSH 22 端口连接超时；Berry 当前工作树为 clean `9c75554dae69db0d50007637d9555d18fb5f3952`，三个 identity JSON 仍记录旧 `203b229b7256083e947ff7fe9b90d9e5081a7877` 且清单哈希不一致。

## Git handoff

- 固定账本仓库：`https://github.com/memii-x/abacus-periodic-current-debug-lineage.git`。
- 分支：`docs/research-dialogue-ledger-20260805`；审计内容提交：`9ada035f67e5c9e9663cc8bebd4c61253b51e79b`。
- 审计内容的 HTTPS push 成功；随后把远端核对结果写入收据的验证提交为 `8f0efe888d1bdab65ff3d51fbba3ac02f3e5644d`，其 push 后 `git ls-remote` 返回同一完整 SHA `8f0efe888d1bdab65ff3d51fbba3ac02f3e5644d`。
- 账本工作树在 push 后 clean；正式源码工作树仍保留用户的 12 项 dirty 改动，本轮未触碰。

## 清理边界

本轮未归档外部 delta、未写 `merged` 标记、未清除 pending 或 SessionEnd marker。原因是四份 delta 尚未全部覆盖，且 scheduler 终态和 Berry identity 仍不可验证；具体保留收据见[cleanup receipt](2026-09-21-followup-cleanup-receipt.json)。账本提交并推送、远端完整 SHA 核对完成后，仍需人工/后续只读证据覆盖这些队列才能清理。
