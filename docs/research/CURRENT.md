# 当前研究状态

更新时间：2026-08-08

## 已确定

- HSE/sHG 输入密度相位根因和 MoS₂ current1 正交漂移根因继续成立。
- full-band Löwdin 是强诊断/稳定性方案，分布式实现与旧实现数值等价；但它不再被视为未经限制的最终物理方案。
- 当前主算法方向是 **occupied-only + 精确 sHG 中点相位 + endpoint-H/S 一致性**。
- 吸收谱旧“full-band Löwdin 与 native 重合”结论已撤回，因为运行实际未使用 Löwdin binary。

## 当前最重要的下一步

对 Runs `47955`、`47995`、`48050` 做同一脚本、同一窗口、同一单位约定的定量后处理，并与已有 full-band/legacy 参考比较。完成后更新 `RUNS.tsv`、`CLAIMS.md` 和 `AUDIT_GAPS.md`。

## 新任务最小上下文

1. 先读本文件；只按当前问题检索 `CLAIMS.md` 或 `AUDIT_GAPS.md`。
2. 查运行身份用 `RUNS.tsv`；查源码用 `VERSION_LINEAGE.md`。
3. 不从历史对话直接复制结论；对话只用于发现候选证据。
4. 新测试先归入 `TEST_FAMILIES.md`，尽量复用现有分析脚本与参数矩阵。
5. 未核实的信息写“未核实”，不要补猜。
6. 单个任务的新持久变化先写 `.project-memory.yaml` 配置的 E 盘外部 pending 队列；只有统一同步任务更新主总账，已处理 delta 才可归档进仓库。
