# Research ledger rules

本仓库继承上级目录的正式源码版本与 GitHub 同步要求，并补充以下研究记录规则。

- 开始 ABACUS 周期体系电流相关工作前，先读 `docs/research/CURRENT.md`、`CLAIMS.md` 和 `AUDIT_GAPS.md`。
- 历史任务摘要只能作为候选线索；科学事实必须落到 Git、原始指标、provenance 或 RT Studio Run registry。
- Review packet、Job、Run、scheduler completion、产物完整和科学结论是不同状态，不得混写。
- 新计算登记到 `RUNS.tsv`，新参数矩阵登记到 `TEST_FAMILIES.md`，新结论登记到 `CLAIMS.md`，失败与未完成项登记到 `AUDIT_GAPS.md`。
- 对错误或被替代结论保留记录并标为 `excluded` 或 `superseded`，不要静默删除。
- `thread-digests/` 保存原始结构化摘要；只有统一审计后才能更新主总账。
- 完成一个研究阶段时同步更新 `CURRENT.md`，使新任务无需重新解释整段历史。
