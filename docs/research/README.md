# ABACUS 周期体系电流研究总账

本目录是跨 Codex 任务共享的研究状态。新任务先读短入口 [CURRENT.md](CURRENT.md)，再按任务中的编号、材料或方法进入 [CLAIMS.md](CLAIMS.md)、[RUNS.tsv](RUNS.tsv)、[AUDIT_GAPS.md](AUDIT_GAPS.md) 或 [KNOWLEDGE.md](KNOWLEDGE.md)。旧的按日期累计入口已保留在 [history/](history/)；其中调度状态仅是历史快照。

## 证据等级

- `verified`：已由 Git、原始指标文件、provenance 或 RT Studio Run registry 直接核对。
- `supported`：有一组或多组已核验数据支持，但仍受适用范围限制。
- `provisional`：有迹象或运行已完成，尚缺完整定量分析或独立重复。
- `excluded`：已有证据排除，或证据身份错误，不能继续用于原结论。
- `hypothesis`：合理但尚未执行决定性测试。

历史任务给出的摘要保存在 `thread-digests/`，统一审计结果在 [SUMMARY_AUDIT.tsv](SUMMARY_AUDIT.tsv)。摘要本身不是一级证据。

## 跨任务增量

单个任务只把尚未合并的持久变化写入 `.project-memory.yaml` 配置的 E 盘外部
pending 队列。写入与统一合并规则见
[PROJECT_MEMORY_PROTOCOL.md](PROJECT_MEMORY_PROTOCOL.md)。[inbox/](inbox/) 只归档
已经审计处理的 delta；只有明确的统一同步或审计任务可以把外部 pending 内容
合并到本目录的正式文件。

面向用户复习的稳定知识放在 [../learning/](../learning/)，默认不作为新任务的
启动上下文。
