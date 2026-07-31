# Endpoint-A-only f086 激发态对照版本设计

日期：2026-07-31

## 1. 目的

构造一个只改变实时传播矢势时间层的正式 ABACUS 科学版本，用于判断
MoS₂ 吸收谱在不同时间步下出现的峰位错移是否与原生传播时间层有关。

该版本不修复逐带归一化，不实施 full-band Löwdin 正交化，也不改变电流
观测量。它与原生 f086 母版的唯一科学差异应是传播 Hamiltonian 使用
Endpoint-A 时间层。

## 2. 版本谱系

- 新分支：
  `codex/current1-endpoint-a-only-f086-20260731`
- 精确母版：
  `f086efed74b382a84c41516667174f94ef84190c`
- Endpoint-A 已验证实现的代码来源：
  `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52`

`7b6a281c6` 所在历史包含 full-band Löwdin，因此不能把该分支整体作为
基线。实现时只移植该提交自身引入的 Endpoint-A 源码与对应单元测试，
不得继承其父提交中的归一化、正交化或诊断修改。

## 3. 数学和时间层定义

原生传播路径在构造当前电子步 Hamiltonian 时使用原有矢势时间层。
Endpoint-A 方案把当前传播区间

\[
[t_n,t_{n+1}]
\]

中 Hamiltonian 的矢势明确取为区间末端值

\[
\mathbf A_{n+1}.
\]

本版本只改变传给 TDDFT Hamiltonian 的矢势采样时刻，不修改传播器
形式、SCF 流程、波函数归一化流程、密度构造或电流计算公式。

## 4. 源码范围

预期只允许以下 Endpoint-A 相关文件发生代码变化：

- `source/source_estate/module_pot/H_TDDFT_pw.cpp`
- `source/source_estate/module_pot/H_TDDFT_pw.h`
- 新增 Endpoint-A 时间层辅助头文件；
- `source/source_estate/test/` 下的对应单元测试及构建接线。

实现以 `git show 7b6a281c6` 的提交差异为准，并逐文件移植到 f086
母版。若实际文件名或上下文因母版差异而需要调整，调整只能服务于同一
Endpoint-A 语义。

明确禁止引入：

- Endpoint-S 逐带归一化；
- full-band Löwdin 正交化；
- 占据分块或 overlap 诊断；
- current1 物理算符分项账本；
- 相干中点电流；
- HSE/sHG 相位修复；
- 其他输入参数或传播算法变化。

## 5. 验证要求

源码实现后必须完成：

1. 运行 Endpoint-A 时间层辅助函数的单元测试；
2. 审计 `f086efed7..HEAD` 的完整源码差异，确认没有归一化、Löwdin、
   电流分项或其他非目标修改；
3. 完成正式 Release 编译并进行最短启动检查；
4. 记录完整源码 commit、编译环境、二进制路径和二进制 SHA-256；
5. 推送新分支到私有 GitHub 仓库，并核对远端完整 commit SHA 与本地
   完全一致后，才允许提交正式科学任务。

## 6. 两个正式计算任务

在 ABACUS RT Studio 中，从现有 MoS₂ 原生传播基线任务分别派生：

- `mos2_k881_dt00096_abs25_endpointA_only_125_r1`
- `mos2_k881_dt00192_abs25_endpointA_only_125_r1`

两组任务只替换为本设计产生的 Endpoint-A-only 正式 runtime。科学输入
沿用各自原生基线，不重新手工生成：

- k 点：`8 × 8 × 1`；
- 总物理时间：25 fs；
- z 方向阶跃场物理持续时间：0.0384 fs；
- SCF 收敛精度：`1e-8`；
- 其他结构、赝势、轨道、电场积分、输出设置和并行布局保持各自基线
  不变。

时间参数必须按物理时间换算：

- `td_dt = 0.0096 fs` 时，场持续 4 个电子步；
- `td_dt = 0.0192 fs` 时，场持续 2 个电子步；
- 总电子步数由 25 fs 除以相应 `td_dt` 后按既有任务的取整规则确定。

提交前使用 RT Studio packet review 核对两份准备包，重点比较 INPUT
差异、runtime commit、二进制 SHA-256、总物理时间和电场物理持续时间。
提交后必须取得 scheduler Job ID，并实时查询确认任务处于 queued 或
running 状态。

## 7. 失败处理

- 若移植差异包含非 Endpoint-A 修改，停止并重新拆分补丁；
- 若单元测试、编译或启动检查失败，不生成正式 runtime；
- 若 GitHub 远端 SHA 未核对一致，不提交正式任务；
- 若 packet review 显示除 runtime 外存在未预期科学输入差异，不提交，
  保留 prepared 状态等待修正。
