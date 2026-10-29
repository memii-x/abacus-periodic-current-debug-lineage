# 学习笔记

这里保存面向用户复习的稳定知识，不承担 Agent 每次启动所需的最小上下文。
内容按主题逐章积累，只在统一同步确认其解释稳定、与项目相关且具有复用价值时更新。

当前章节：

1. 非正交基与矩阵表示（待稳定材料）；
2. [时间离散、传播子与离散误差](02-time-discretization.md)；
3. [占据子空间、正交化与规范自由度](03-occupied-subspace.md)；
4. [电流、极化、吸收谱与 shift current](04-observables.md)；
5. [HFX、规范相位与周期体系](05-hfx-gauge-frames.md)；
6. [MPI、分布式线性代数与延迟 OOM](06-mpi-and-oom.md)；
7. [科学测试、对照实验与证据等级](07-scientific-evidence.md)；
8. [HPC 运行、版本身份与可复现性](08-reproducibility.md)。

章节文件在出现经过审计的稳定内容时创建，避免空文件和未经核实的教材式扩写。

补充专题按问题查找，文件日期保留为来源，不表示当前运行状态：

| 问题 | 学习入口 |
|---|---|
| 非正交基的标量能量平移 | [表示与投影](2026-09-28-nonorthogonal-scalar-shift.md) |
| shifted-erf 参数、场指标与传播时长 | [幅值单位与场零差分](2026-09-28-field-units-and-timestep-diagnostics.md)；[场指标与真实时长](field-metrics-and-run-horizon.md) |
| 截断、时间步与激发底噪 | [验收边界](cutoff-vs-timestep-audit.md)；[MoS₂ 截断与投影噪声](mos2-shifted-erf-cutoff-and-projection-noise.md) |
| 半程镜像与场尾 | [原始曲线门](2026-09-21-half-propagation-mirror-gate.md)；[选参与精确插值](2026-09-24-field-selection-and-mirror-interpolation.md)；[逐观测量场尾](per-observable-field-tail-and-symmetry-boundaries.md) |
| sHG frame、时间层与投影 | [实时电场与 frame](rt-field-frame-and-validation-boundaries.md)；[中点、投影与运行边界](midpoint-projection-and-run-lifecycle-boundaries.md) |
| 补偿原型与接受态 | [接受态边界](2026-09-28-rt-accepted-state-boundary.md)；系数/driver未决项查[AG-49/54](../research/AUDIT_GAPS.md) |
| Berry 短窗、性能与匹配零场 | [诊断边界](berry-short-window-and-zero-control-boundaries.md) |
| 对称性、多 MPI 与采样 | [MPI/观测量/布局](symmetry-mpi-observable-and-layout-boundaries.md)；[历史 opt-in 审计](2026-09-21-unified-audit-and-optin-boundaries.md) |
| 快速阅读 RT 轨迹 | [分析流程](09-rt-analysis-workflow.md) |

完整条件性推导查项目[共享理论库](../../../../studies/rt-tddft-dialogue-knowledge/README.md)和
[sHG 中点相位](../../../../studies/shg-midpoint-phase-theory/README.md)。
实现状态按[VERSION_LINEAGE](../research/VERSION_LINEAGE.md)核对；占据修复当前阶段
查[10/8审计](../research/audits/2026-10-08-unified-project-memory-audit.md)及 C-088、AG-58/59，
[占据章节](03-occupied-subspace.md)中的10/5链接保留为历史局部证据。

- [固定 sewing frame、实际网格与未混合 SCF 闭合](sewing-grid-and-scf-closure.md)：完整子群/消费者、same-grid 对照、H 残差和原子对称性边界。

- [接受态、逐原子力来源与干净计时](accepted-state-force-and-clean-timing.md)：source-bound消费者、空行/列负结果及短窗性能范围。
- [原始图集与有符号响应](raw-atlas-and-signed-response.md)：保留初值/逐原子力、真实钟、晶体取向和张量定义。
- [WS₂ 平滑与续跑](ws2-signed-current-and-restart.md)：展示与标量窗分开、单行正常退出负结果和重试链。

- [静态响应估计与交付口径](static-response-estimators-and-reporting.md)：半程/平台、独立FD、ASR、原生J/P闭合和非线性系数定义。
- [匹配响应与因果history边界](matched-response-and-causal-history-boundaries.md)：Q0、匹配拟合、PYATB截断与跨步负门的唯一入口。
