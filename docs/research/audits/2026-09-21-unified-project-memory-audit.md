# 2026-09-21 ABACUS 项目记忆统一审计

审计时间：`2026-09-21T12:42:04+08:00`
固定账本：`work/research-ledger`
账本分支：`docs/research-dialogue-ledger-20260805`
审计前账本 HEAD：`83fe667870f1c50a192307d93d8ba02b52ada7c7`

## 结果摘要

本轮冻结了 20 个 pending 输入（17 个 Markdown delta、3 个 Berry source-identity JSON）和 35 个 `pending-review` SessionEnd marker。14 个 Markdown delta 的持久内容已写入 canonical ledger 并准备在推送核验后清理；3 个 Berry 精度相关 Markdown、3 个 identity JSON 以及未覆盖 marker 保留队列。没有提交、重提、取消或重跑科学作业。

条目分类计数：`new=185`、`refinement=65`、`duplicate=0`、`conflict=5`、`supersession=68`。delta disposition 为 merged-after-push-verification `14`、retain-pending-review `6`；marker disposition 为 clear-after-push-verification `1`、retain-pending-review `34`。

## 输入与分类证据

- [输入清单与SHA-256](2026-09-21-input-manifest.json)
- [逐条分类](2026-09-21-item-classification.md)
- [固定账本当前状态](../CURRENT.md)
- [运行身份表](../RUNS.tsv)

分类只表示相对于现有账本的关系，不把 `COMPLETED 0:0`提升为科学有效。可合并项已在 `docs/research/inbox/` 保留原文副本并将 frontmatter 标记为 `merged`；Berry项的临时binary/log、dirty snapshot或身份不可独立复现，因此不以推测替代证据。

## 只读 scheduler 终态

| 作业 | 终态 | 可用证据 | 审计处理 |
|---|---|---|---|
| 51933--51951、51995--51997 | `COMPLETED 0:0` | `sacct/squeue`；本地图集17例，但51943--51947无本地raw | 只写生命周期；分离17例产物和5例scheduler-only |
| 53531 | `COMPLETED 0:0` | LiNbO3 zero远端输出、INPUT/KPT/STRU hash | 只记运行身份，科学open |
| 53532 | `COMPLETED 0:0` | HfO2 Dojo远端输出、INPUT/KPT/STRU hash | 只记运行身份，科学open |
| 53533 | `FAILED 1:0` | 短日志、无`current_tot.txt`/`MD_dump` | 启动失败边界，不解释、不重提 |

## 已合并的持久内容

- Job 51895 HSE+TZDP 20x20固定离子响应、同帧投影与J/P闭合范围。
- Mo/S赝势、场幅、dt和PR#7709匹配控制的有限窗诊断及归因边界。
- 准静态缺陷补偿的dirty组件契约、接受门、短控制状态和未进入生产版本的原因。
- system RT P1 图集的输出完整性、scheduler-only缺口和三项新提交的更正终态。

对应的 C-066--C-075、I-044--I-048、AUDIT_GAPS-40--45、测试族和学习笔记已经更新。

## 保留与阻塞

- Berry stable-phase/order2、HSE smoke、current-source order3 delta及3个source-identity JSON：临时证据缺失或dirty identity，保留原队列。
- 25 个 transcript 缺失/不可读 marker，以及本轮未建立覆盖的历史 marker：保留，不补猜。
- marker `01a0a52d-de9f-7e01-8c25-25788e691a90` 的 transcript 在冻结后复核时发生哈希漂移，按 fail-closed 保留；其他不可读或未覆盖 marker 同样不清除。
- 活跃 session `01a0c225-264c-7951-8844-f014a2dfa690` 不在本轮 ended marker 清单中，不审计、不清除。

## 清理门

仅在账本提交、GitHub 推送、远端分支完整 SHA 核对成功，且再次核对安全 delta/marker 原始 SHA 未漂移后，运行本审计脚本的 `cleanup` 模式。清理只针对清单中明确的14个 Markdown和本轮复核稳定且覆盖确认的一个marker；保留输入永不由cleanup模式删除。
