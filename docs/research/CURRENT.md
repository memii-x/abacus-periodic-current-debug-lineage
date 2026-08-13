# 当前研究状态

更新时间：2026-08-13（统一审计）

## 已确定

- HSE/sHG 输入密度相位根因和 MoS₂ current1 正交漂移根因继续成立。
- full-band Löwdin 是强诊断/稳定性方案，分布式实现与旧实现数值等价；但它不再被视为未经限制的最终物理方案。
- 当前主算法方向是 **occupied-only + 精确 sHG 中点相位 + endpoint-H/S 一致性**。
- 吸收谱旧“full-band Löwdin 与 native 重合”结论已撤回，因为运行实际未使用 Löwdin binary。
- 正确的 occupied-only beta7 吸收谱 Jobs 48278–48281 已完成；在四个 dt、25 fs MoS₂ 输入下与 legacy/native 仅有约 `1e-10` 相对差异。
- AlP 长时失败是约30小时后最后 BLACS process column 的匿名堆快速增长并耗尽节点；真实 metric 的 isolated PZHEEVD replay 到11M调用仍稳定，因此 eigensolver-only call-count leak 不是充分解释。
- `J` 与 `dP/dt` 的波形高度一致，但严格单位下 AlP约有6.7%、MoS₂约有5%幅值差；目前不采用统一缩放因子，也不修改 current 单位。
- WS₂ 1.00–1.50 V/Å 正场结果只作强场诊断，不能作为微扰电导率；低场 `±E`、零场与频率扫描尚在闭合。
- 项目记忆入口已固定为 `work/research-ledger/`，不再随正式源码工作树切换分支而失效。

## 当前最重要的下一步

1. 用同一脚本闭合 47955/47995/48050，并把已完成的 MoS₂ k20/k24（48340/48341）纳入 k12–k24 严格单位比较。
2. 等待 WS₂ 48333/48334 与 dual-restart 48368/48370–72 终态；统一后处理，不用运行中快照升级结论。
3. 对 AlP OOM 做成本受控的 full-`norm_psi/evolve_psi` 长 replay或阶段分配归因；不再重复 eigensolver-only replay。
4. 时间步研究从 fresh same-version、严格 `t<25 fs` 的平滑窗口开始；旧 legacy dt 家族只作 metric 负控。

## 新任务最小上下文

1. 先读本文件；只按当前问题检索 `CLAIMS.md` 或 `AUDIT_GAPS.md`。
2. 查运行身份用 `RUNS.tsv`；查源码用 `VERSION_LINEAGE.md`。
3. 不从历史对话直接复制结论；对话只用于发现候选证据。
4. 新测试先归入 `TEST_FAMILIES.md`，尽量复用现有分析脚本与参数矩阵。
5. 未核实的信息写“未核实”，不要补猜。
6. 单个任务的新持久变化先写 `.project-memory.yaml` 配置的 E 盘外部 pending 队列；只有统一同步任务更新主总账，已处理 delta 才可归档进仓库。
7. 稳定账本位于 `work/research-ledger/`；不要从当前源码 checkout 的分支猜测账本是否存在。
