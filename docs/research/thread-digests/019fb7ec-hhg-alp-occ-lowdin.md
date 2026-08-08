---
thread_id: 019fb7ec-c7d9-78e1-9db3-171b4222d046
title: "hhg, single-step of alp, occ-lowdin"
source_turn_id: 019fe1db-335c-7213-8b2f-af4c17d25a22
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`hhg`、`single-step of alp`、`occ-lowdin`
- 来源任务：`019fcd88-6701-72e3-91d5-6b9b528feb58`（verified）
- 提取方式：只读检查历史对话、Git、RT Studio 缓存、125 Slurm 记录及本地分析产物；未修改文件、版本或服务器任务。
- 历史基线：B-20260727（verified）
- 主要分叉点：

  - HHG 与 AlP 单台阶全带正交化：从 `7b99985c083f657d0b98d881084504bb9d59599a` 分出分布式 Löwdin 路线（verified）。
  - beta7 占据子空间路线：从 `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` 分出（verified）。
  - `nbands=32` 测试是“减少计算带数”，不是占据子空间运行时开关（verified）。

---

## 2. NEW：新增事实

1. HHG 对正交性处理比低频极化更敏感：

   - 不同算法间极化 \(P\) 的相对 RMS 差异约 \(0.2\%\)；
   - 电流 \(J\) 的差异约 \(2\%\sim4.3\%\)；
   - 三次谐波强度差异最高达到约 \(45.7\%\)。

   这说明高频、非线性 observable 会显著放大传播态正交性或空带处理差异。

2. AlP 单台阶残余电流对时间步长明显收敛：

   \[
   \overline{J}_{45-50\mathrm{fs}}=
   \begin{cases}
   1.84348\times10^{-9},&dt=0.08\ \mathrm{fs}\\
   6.46227\times10^{-10},&dt=0.04\ \mathrm{fs}\\
   3.70663\times10^{-10},&dt=0.02\ \mathrm{fs}\\
   3.08265\times10^{-10},&dt=0.01\ \mathrm{fs}
   \end{cases}
   \]

   二次外推的 \(dt\to0\) 截距约为 \(2.716\times10^{-10}\)，拟合 \(R^2=0.999697\)。因此全带正交化后的 shift 仍含明确的有限时间步误差。

3. 固定 `nbands=32` 后：

   - 相对 `nbands=42`，\(J\) 差异为 \(2.18\%\)（0.04 fs）和 \(0.564\%\)（0.02 fs）；
   - 时间步敏感性由约 \(7.08\%\) 降到 \(5.52\%\)；
   - 但 \(J\) 与 \(dP/dt\) 的 NRMSE 仍约 \(9\%\)。

   说明额外零占据空带参与 Löwdin 混合确实影响有限步长结果，但不是 \(J\neq dP/dt\) 的唯一根因。

4. 旧 rank-0 与新分布式 Löwdin 在同一 `dt=0.02 fs` 算例中：

   - 电流相对 RMS 差异仅 \(7.32\times10^{-5}\)；
   - 最大绝对差 \(3.84\times10^{-12}\)；
   - 峰值比约 0.999996。

   分布式重构没有引入可见的科学结果改变。

---

## 3. REPLICATION：独立重复验证

- HHG 六任务分别在两种场强、三种正交处理下完成，全部 Slurm `0:0`。
- AlP 分布式全带 Löwdin 的四个时间步全部完成，重复观察到 shift 随 \(dt\) 缩小而下降。
- 旧 rank-0 Löwdin 与分布式 Löwdin 的独立 A/B 高度一致，验证并行重构的数值等价性。
- beta7 占据子空间版本、endpoint-H/S 修正版和 \(10^3\) k 点版本均完成正式运行，但尚未发现对应的完整物理指标分析包，因此目前只能确认“运行完成”，不能确认其优劣。

---

## 4. VARIANT：新版本、参数或体系变体

- MoS₂ HHG：

  - 场强：0.060、0.016 V/Å；
  - 三种处理：原生/诊断版、Endpoint-S 逐带归一化、分布式全带 Löwdin；
  - \(dt=0.02\) fs，63 fs，\(\sigma=7\) fs，中心 32 fs，沿 \(x\)。

- AlP 单台阶：

  - \(dt=0.08,0.04,0.02,0.01\) fs；
  - `nbands=42` 与 `nbands=32`；
  - 旧 rank-0 与分布式全带 Löwdin；
  - 50→80 fs 续算；
  - beta7 占据子空间传播；
  - endpoint-H/S observable 修正；
  - \(8^3\) 与 \(10^3\) k 点。

---

## 5. CORRECTION/CONTRADICTION：对基线的修正或冲突

1. B-20260727 将 full-band Löwdin 视为主要修复和优先参考。新增结果表明这一结论需要收紧：

   > Full-band Löwdin 能稳定满足 \(C^\dagger SC=I\)，但尚不能被视为唯一经过验证的物理解。

   原因是结果仍依赖 `nbands`、时间步和时间层，且 \(J-dP/dt\) 偏差没有随全带正交化消失。

2. `47875/47876` 不是“占据态正交化”：

   - 它们只是把 `nbands` 设为32；
   - Löwdin 仍作用于全部已计算的32条带；
   - 真正的占据子空间实现是后来的 beta7 `5a96e82e...` 路线。

3. HHG “legacy”实际使用 `f20637dc...` overlap 诊断版，不是纯净 `f086efe...`。其传播行为仍是原生路线，但包含额外诊断。

4. HHG 各方法的 INPUT SHA-256 并非全部字节一致，差异主要来自 Löwdin 开关和诊断参数。A/B 的“一致”是科学参数一致，不是文件字节一致。

5. Job 47873/47874 的失败码存在冲突：

   - RT Studio 历史状态报告 `127:0`；
   - 远端 stdout 记录 `ABACUS_RUN_EXIT code=255`，MPI rank 被 SIGKILL。

   因此失败原因和最终退出码不能仅依据后端缓存。

6. 50→80 fs 续算被 RT Studio 表示为派生 Job，而不是真正的新 Run；`source_run_id` 和 continuation 字段为空。计算本身完成，但生命周期 provenance 不完整。

---

## 6. 实际运行表

版本别名：

| 别名 | 完整 commit | 二进制 SHA-256 |
|---|---|---|
| V0 | `f20637dcba3b0c0495246e1347169bcd2697f7f0` | `2e8f7f868ca943cf37f842b03d5563dfc4651b8de820a635bba395d3c2047e43` |
| VS | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` | `0e5ed2070c65c778e85882fe2606dd4c253e1795257b117e4ad396d1095ed946` |
| VO | `7b99985c083f657d0b98d881084504bb9d59599a` | `1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a` |
| VL | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | `22acb52820971723c62bd8b0b1f19de46e1f2c72dcbb5d589fca507fc5ff1551` |
| VB | `d10ab1b708e649858fde2a345eccbee63783e025` | `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783` |
| VE | `da4918481ee7ad1589ebe644eae74318974eff5c` | `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745` |

### MoS₂ HHG

固定条件：125；旧 MoS₂ 结构；PBE；原生传播时间层；\(dt=0.02\) fs；3150步；63 fs；沿 \(x\)；\(\sigma=7\) fs；中心32 fs；相位0；SCF \(10^{-8}\)。

结果根目录：

```text
/public/home/hlx/zya/work/mos2_hhg_orthogonality_20260731
```

| 目的/唯一改变 | 版本 | Job ID | INPUT SHA-256 | 关键指标 | 状态/证据 |
|---|---|---:|---|---|---|
| 0.060，legacy | V0 | 47745 | `d708d6eb2d7e2a2230185601e8252c5c10e17ace0e89329bebab65e98a68cb87` | 对VL：J RMS 4.20%，P RMS 0.213%，H3比1.247 | 完成0:0；完整 |
| 0.060，Endpoint-S | VS | 47746 | `0a72403006d675d819ef0ff18f53248970d98bd0f2f31e9cc4b10529d1c78a55` | 对VL：J RMS 2.00%，P RMS 0.213%，H3比1.134 | 完成0:0；完整 |
| 0.060，full-band | VL | 47747 | `88afdb07d18c08e81bef7834210b2bdcec554a3437512e95e0acd07b02358c2c` | J/dPdt corr 0.999781 | 完成0:0；完整 |
| 0.016，legacy | V0 | 47748 | `e178bfc4ac88ca9580ca6ca77bfa76524600497206fde499cce36642a9c1d0e0` | 对VL：J RMS 4.33%，P RMS 0.205%，H3比1.457 | 完成0:0；完整 |
| 0.016，Endpoint-S | VS | 47749 | `e178bfc4ac88ca9580ca6ca77bfa76524600497206fde499cce36642a9c1d0e0` | 对VL：J RMS 3.33%，P RMS 0.205%，H3比1.297 | 完成0:0；完整 |
| 0.016，full-band | VL | 47750 | `f417d4f6ef3d0e4882b410a13a1169326ca9e3c96551c53d7cb1bbe87401b0f6` | J/dPdt corr 0.999857 | 完成0:0；完整 |

各结果路径为上述根目录下的同名任务目录。

### AlP 单台阶，42带

固定条件：125；AlP；PBE；\(8^3\) k 点；一台阶 erf 场；0.002 V/Å；沿 \(x\)；`td_error_k=0.15`；场保持；50 fs；SCF \(10^{-8}\)。

结果根目录：

```text
/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt
```

| 唯一改变 | 版本 | Job ID | INPUT SHA-256 | 关键指标 | 状态/证据 |
|---|---|---:|---|---|---|
| dt=0.08 fs | VL | 47766 | `ea8eb7e75c6e9022113fc135c4417152f27defdaf853195bf500b05699ea65a4` | 对dt=.01 J RMS 40.30%；尾均值 \(1.8435e{-9}\) | 完成0:0；完整 |
| dt=0.04 fs | VL | 47767 | `0a4dc181ee0ab8876e987967a066a0a4f0412cb70388486c149ed32ec2b819f2` | J RMS 8.97%；尾均值 \(6.4623e{-10}\) | 完成0:0；完整 |
| dt=0.02 fs | VL | 47768 | `845847fc06007baa67e8a5ac25765e4651c616f65261d98bd8e41c835d3e784f` | J RMS 1.77%；尾均值 \(3.7066e{-10}\) | 完成0:0；完整 |
| dt=0.01 fs | VL | 47769 | `53e3cef5fd865193a144eda2f08f19b50904e4d3e61f3287c53ae209cf194896` | 参考；尾均值 \(3.0827e{-10}\) | 完成0:0；完整 |
| dt=0.02，旧rank-0 | VO | 47770 | `845847fc06007baa67e8a5ac25765e4651c616f65261d98bd8e41c835d3e784f` | 对VL J RMS \(7.32e{-5}\) | 完成0:0；完整 |

### `nbands=32` 对照

| 目的 | 版本 | Job ID | INPUT SHA-256 | 结果 | 状态/证据 |
|---|---|---:|---|---|---|
| 首次32带，dt=.04 | VL | 47862 | 未核实 | smearing要求带数大于占据带数 | 失败1:0；部分 |
| 首次32带，dt=.02 | VL | 47863 | 未核实 | 同上 | 失败1:0；部分 |
| 修正占据设置，dt=.04 | VL | 47873 | 未核实 | MPI SIGKILL | 失败；退出码冲突 |
| 修正占据设置，dt=.02 | VL | 47874 | 未核实 | MPI SIGKILL | 失败；退出码冲突 |
| v2，dt=.04 | VL | 47875 | `077447d379175fcfed436af4be3d6287b99dfb7604f46f5066b0821844c95059` | 对42带 J RMS 2.18% | 完成0:0；完整 |
| v2，dt=.02 | VL | 47876 | `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | 对42带 J RMS 0.564% | 完成0:0；完整 |

### 50→80 fs 续算

| 唯一改变 | Job ID | INPUT SHA-256 | 状态 | 指标/路径证据 |
|---|---:|---|---|---|
| 42带，dt=.04 | 47885 | `5946f7db2b451dc91c9986ef3d0a8671c0a1cb856331352e6420086752468c0f` | 完成0:0 | 指标未核实；子目录未核实 |
| 32带，dt=.04 | 47886 | `4540a7dff5f907353d40d2cf8396404623c931a02391cfb8182d2e2d0ee86f1d` | 完成0:0 | 同上 |
| 42带，dt=.02 | 47887 | `0c16be450a771ffb7230684797b0571420da4f2745ba47eb86ba15c2fd423f90` | 完成0:0 | 同上 |
| 32带，dt=.02 | 47888 | `d28de111487e3488e210b85f7ef8111910e7a0465c66256bea3a4444ab90ec14` | 完成0:0 | 同上 |
| 42带，dt=.01 | 47889 | `7287e8a7cf159fba810da81930c41f3fd8580dedc37eafb2bb752acb52c7e2b1` | 完成0:0 | 同上 |

二进制均为 VL。结果位于 AlP 根目录，但 RT Studio continuation provenance 不完整。

### beta7 占据子空间路线

| 目的/唯一改变 | 版本 | Job ID | INPUT SHA-256 | 结果路径 | 状态/指标 |
|---|---|---:|---|---|---|
| 占据传播+精确中点相位，k888 | VB | 47955 | `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs` | 完成0:0；物理指标未核实 |
| 增加endpoint H/S，k888 | VE | 47995 | `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_dt0020_50fs` | 完成0:0；物理指标未核实 |
| k点改为10×10×10 | VE | 48050 | `a70911ffedc91201fb78a0185b84c24361265f0c93358bf0d12c756fc096e32f` | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_k101010_dt0020_50fs_r1` | 完成0:0；物理指标未核实 |

---

## 7. 代码版本

### 分布式 full-band Löwdin

- 分支：`codex/current1-legacy-distributed-lowdin-f086-20260730`
- 父版本：`7b99985c083f657d0b98d881084504bb9d59599a`
- 主功能提交：`9d50879e110a76fe9c94a6e06e5b40a9fd63ff8e`
- 正式使用提交：`1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`
- 修改：

  - 分布式构造 \(M=C^\dagger SC\)；
  - 分布式本征分解及右乘；
  - 不再重新收集到 rank 0；
  - 保持原有 k 点/pool 所有权；
  - 修复测试 fixture 资源释放。

- 测试：

  - 分布式单测；
  - 旧/新实现真实 AlP A/B；
  - 多个长任务完成；
  - 短程 RSS 未发现线性增长。

- GitHub：远端分支完整 SHA 已核对为 `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`。
- 工作树：检查时 clean。
- 正式使用：是。

### beta7 占据传播与 endpoint-H/S

- 基线：`270d5fb9425c78d3e6f477c2f6041f9cf557ceec`
- 设计：`e9dae3da809fe627b8061da381867b4943905501`
- 占据传播：`5a96e82ee1505832898576d1ff0b873c9f4c37be`
- 精确 sHG 中点相位：`b925a3b369359a8388b2f09a0a621b9e48b817cd`
- 集成：`8da2fb09aa28cb4795ccab84f5a712bed2d8668c`
- 第一正式二进制：`d10ab1b708e649858fde2a345eccbee63783e025`
- endpoint-H/S 修复：`da4918481ee7ad1589ebe644eae74318974eff5c`
- 测试：

  - Release 构建成功；
  - `MODULE_LCAO_tddft_norm_psi_test` 11/11；
  - AlP 零场、有限场短测成功；
  - post-Löwdin 对角/非对角误差约 \(10^{-15}\)；
  - 6 MPI RSS 短测无持续增长；
  - 正式构建 Job 47989 完成0:0。

- GitHub：

  - `codex/beta7-occupied-propagation-midphase-20260804` 的远端历史包含正式编译提交 `d10ab1b...`；
  - `codex/beta7-occupied-midphase-endpoint-hs-20260804` 远端精确指向 `da4918481ee7ad1589ebe644eae74318974eff5c`。

- 工作树：代码检查时 clean；后续本地 provenance commit 是否全部推送未完全核实。
- 正式使用：是，已有三项 AlP 任务完成；物理分析尚未完成。

---

## 8. 提出过的方案

| 方案 | 状态 | 停止原因/重启条件 |
|---|---|---|
| HHG三方法×两场强 | completed | 已形成结果和报告 |
| AlP四时间步收敛 | completed | 已完成50 fs分析 |
| 旧rank-0与分布式Löwdin A/B | completed | 已证实数值等价 |
| `nbands=32` 代替占据子空间实现 | completed | 只能作为诊断，不能替代正式占据传播 |
| f086运行时 `td_lowdin_scope occupied` | deferred/rejected | 分数占据与密度矩阵不变性尚未澄清 |
| beta7占据子空间传播 | completed（代码/运行） | 物理结果分析未完成 |
| exact sHG midpoint phase | completed | 已集成到beta7路线 |
| midpoint传播后的endpoint H/S重建 | completed | 已正式运行 |
| k10收敛 | completed（运行） | 指标未分析 |
| 50→80 fs续算 | completed（运行） | 指标未分析，continuation provenance需修复 |
| 动态重新判定占据 | deferred | 不符合“初始占据轨道随时间传播”的当前设计 |
| 分数占据的一般化正交策略 | deferred | 需先建立保持 \(CFC^\dagger\) 或占据块不变量的理论方案 |
| 内存泄漏专项长测 | attempted | 短测和生产完成未见灾难性泄漏；仍缺严格长程RSS曲线 |
| Endpoint-A后续合并 | deferred | 等原生时间层、HHG与占据传播证据更充分后再重启 |

---

## 9. 新知识

1. 占据子空间传播不是每一步重新按瞬时本征能选择能带，而是在初始 SCF 后固定活动轨道集合：

   \[
   N_{\mathrm{active}}(k)
   =1+\max\{i:\lvert w_{ki}\rvert>\epsilon_w\}.
   \]

   随后传播这些初始有占据权重的轨道在 AO 空间中的演化。

2. 活动子空间 Löwdin 为：

   \[
   M_a=C_a^\dagger SC_a,\qquad
   C_a'=C_aM_a^{-1/2}.
   \]

   非活动列保持不变。

3. 对整数等占据子空间，轨道内部酉旋转通常不改变密度；对不等分数占据，

   \[
   D=CFC^\dagger
   \]

   只有当正交变换与 \(F\) 对易时才严格不变。因此“把所有非零分数占据轨道一起 Löwdin”尚不能自动获得一般理论保证。

4. HHG 证明：即使低频极化曲线几乎一致，电流导数和高次谐波仍可能对很小的轨道框架误差高度敏感。

5. 分布式 Löwdin 的主要工程价值不是加速小矩阵本征分解本身，而是避免 rank-0 聚集、广播和潜在内存瓶颈，同时保持跨 k 点/pool 的既有并行归属。

---

## 10. 结论演化

初始判断：

> 全带 Löwdin 修复了非对角正交误差，因此可能是周期体系电流 shift 的主要完整修复。

新增证据：

- 分布式实现与旧实现数值一致；
- shift 仍随时间步明显变化；
- 结果依赖是否包含额外空带；
- `nbands=32` 有改善，但 \(J-dP/dt\) 仍未闭合；
- HHG 对不同正交策略表现出显著差别；
- 真正占据子空间版本已可运行，但尚缺完整结果分析。

结束时判断：

> 正交性缺失是已确认的数值问题，但“对全部计算带实施 Löwdin”不是已经定论的唯一物理解。当前更有前景的是固定初始占据子空间传播与正交化，同时保留严格时间层和 endpoint observable 接线；其物理优越性仍需用已完成的 AlP k888/k10 数据以及后续 HHG 对照定量验证。

---

## 11. 失败、负结果、未完成事项

- 47862/47863 因 smearing 对带数的约束失败。
- 47873/47874 被 MPI SIGKILL，且后端与远端退出码不一致。
- `nbands=32` 没有消除约9%的 \(J-dP/dt\) 偏差。
- 50→80 fs 续算虽完成，但没有找到最终分析指标。
- 47955、47995、48050 尚未找到完整的 \(J\)、\(P\)、\(dP/dt\)、shift 和 k 点收敛报告。
- 分数占据下的占据子空间 Löwdin 尚无完整理论闭合。
- 当前没有正式证据证明 full-band 结果错误，也没有正式证据证明 occupied-subspace 一定更正确。
- RT Studio 后端当前停止，历史缓存与远端 scheduler 状态需要交叉核验。

---

## 12. 可复用资产

- HHG/AlP 综合报告：

  - [report.html](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/report.html>)
  - [metrics.json](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/metrics.json>)
  - [hhg_metrics.csv](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/hhg_metrics.csv>)
  - [j_dpdt_metrics.csv](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/j_dpdt_metrics.csv>)
  - [analyze_backend_cache.py](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/analyze_backend_cache.py>)
  - [plot_j_dpdt.py](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/plot_j_dpdt.py>)

- HHG 电场：

  - [plot_efield.py](</E:/agent projects/codex/abacus代码检查/analysis/mos2_hhg_orthogonality_20260731/plot_efield.py>)
  - [实际 sigma=7 电场图](</E:/agent projects/codex/abacus代码检查/analysis/mos2_hhg_orthogonality_20260731/mos2_gaussian_cosine_x_0p06_0p016_dt0p02.png>)

- n32分析：

  - [report.html](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/report.html>)
  - [metrics.json](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/metrics.json>)
  - [window_metrics.csv](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/window_metrics.csv>)
  - [analyze.py](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/analyze.py>)
  - [make_report.py](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/make_report.py>)

- 构建与版本资产：

  - [build_sixway_versions_125_20260731.sbatch](</E:/agent projects/codex/abacus代码检查/server-work/build_sixway_versions_125_20260731.sbatch>)
  - [build_endpoint_s_125_20260731.sbatch](</E:/agent projects/codex/abacus代码检查/server-work/build_endpoint_s_125_20260731.sbatch>)
  - [build_beta7_occ_midphase_125_20260804.sbatch](</E:/agent projects/codex/abacus代码检查/packages/build_beta7_occ_midphase_125_20260804.sbatch>)
  - [build-beta7-endpoint-hs-da4918481-125.sh](</E:/agent projects/codex/abacus代码检查/packages/build-beta7-endpoint-hs-da4918481-125.sh>)
  - [occupied-midphase bundle](</E:/agent projects/codex/abacus代码检查/packages/abacus-beta7-occupied-midphase-d10ab1b-20260804.git.bundle>)
  - [endpoint-H/S bundle](</E:/agent projects/codex/abacus代码检查/packages/beta7-endpoint-hs-da4918481-20260804.git.bundle>)

---

## 13. 证据索引

主要本地证据：

- [HHG/AlP结果目录](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801>)
- [n32结果目录](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802>)
- [占据传播设计](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-occupied-propagation-midpoint-phase-design.md>)
- [occupied-midphase构建记录](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-occupied-midphase-125-build-alp-run.md>)
- [endpoint-H/S构建记录](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-endpoint-hs-125-build-alp-run.md>)

主要远端运行根目录：

```text
/public/home/hlx/zya/work/mos2_hhg_orthogonality_20260731
/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt
```

关键 Job ID：

```text
HHG: 47745–47750
AlP dt sweep: 47766–47770
n32 attempts/success: 47862, 47863, 47873–47876
continuations: 47885–47889
occupied beta7: 47955, 47995, 48050
build: 47954, 47989
```

所有已知完整源码 commit、二进制 SHA-256 和 INPUT SHA-256 已在第6、7节列出；没有用短 SHA 代替未知完整值。

---

## 14. 自检

- 继承内容误当新增：没有。B-20260727 已覆盖的根因和早期算法仅作为分叉背景，没有重新申报为新发现。
- 计划误当完成：没有。占据传播源码与任务完成、物理分析未完成已明确区分。
- 精确数值无来源：HHG、AlP和n32指标均来自现有 `metrics.json`/CSV；续算和 occupied 结果没有分析文件，因此写为“未核实”。
- 短 SHA：正式源码、二进制和已知 INPUT 均使用完整 SHA；无法恢复完整值的失败任务标记“未核实”。
- 后期修正遗漏：已修正“n32等于占据态正交化”的错误表述，并记录 continuation provenance 与退出码冲突。
- 远端状态：分布式和 endpoint-H/S 正式代码分支已核对；beta7后续 provenance commit 是否全部推送未完全核实。
- 外部状态：本次提取未修改文件、Git、服务器任务或计算状态。
