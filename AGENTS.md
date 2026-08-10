# Research ledger rules

本仓库继承上级目录的正式源码版本与 GitHub 同步要求，并补充以下研究记录规则。

- 开始 ABACUS 周期体系电流相关工作前，先读 `docs/research/CURRENT.md`；再按当前问题检索 `CLAIMS.md`、`AUDIT_GAPS.md`、`RUNS.tsv` 或版本文件，不默认加载全部账本。
- 历史任务摘要只能作为候选线索；科学事实必须落到 Git、原始指标、provenance 或 RT Studio Run registry。
- Review packet、Job、Run、scheduler completion、产物完整和科学结论是不同状态，不得混写。
- 新计算登记到 `RUNS.tsv`，新参数矩阵登记到 `TEST_FAMILIES.md`，新结论登记到 `CLAIMS.md`，失败与未完成项登记到 `AUDIT_GAPS.md`。
- 对错误或被替代结论保留记录并标为 `excluded` 或 `superseded`，不要静默删除。
- `thread-digests/` 保存原始结构化摘要；只有统一审计后才能更新主总账。
- 本仓库启用 `.project-memory.yaml` 与 `$checkpoint-project-memory`。单个任务只向配置的 E 盘外部队列写自己的 pending delta；普通任务不得直接并发改写中央账本，也不得用 pending 文件污染 Git 工作树。
- 只在新证据、结论/决策变化、可复现版本/运行/方法或关键交接信息出现时写 delta。普通解释、重复状态和展示调整不写。
- 明确执行统一同步或审计时，才批量合并 pending delta，并更新 `CURRENT.md`，使新任务无需重新解释整段历史。
