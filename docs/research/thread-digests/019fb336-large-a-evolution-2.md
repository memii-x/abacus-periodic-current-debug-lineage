---
thread_id: 019fb336-4e89-7662-b57f-7886439246ed
title: "检查 ABACUS 大 A 演化异常 (2)"
source_turn_id: 019fd0f0-cf94-7293-8042-9b506ebc9dbe
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`检查 ABACUS 大 A 演化异常 (2)`。
- 源线程 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`，**verified**。
- 历史基线：`B-20260727`，截至 2026-07-27 的 HSE/sHG 相位根因、Endpoint-S、Endpoint-A、full-band Löwdin、平台 shift、\(J\)–\(dP/dt\) 和版本谱系均视为继承内容。
- 可能父任务：早期“检查 ABACUS 大 \(A\) 演化异常”主线，**inferred**。`(2)` 很可能是该任务的续接/分叉。
- 主要增量时间范围：2026-07-28 至 2026-08-04。
- 本次只读检查未修改文件、Git、服务器或任务。

## 2. NEW：新增事实

1. **full-band Löwdin 在较大时间步下确实消除了主要平台漂移。**

   MoS\(_2\)、\(dt=0.05/0.08\) fs 的新增六路分析显示：

   - 原始传播的平台平均电流分别约为
     \(-1.85\times10^{-7}\)、\(-3.71\times10^{-7}\) a.u.；
   - legacy + full-band Löwdin 降至
     \(-6.21\times10^{-10}\)、\(-2.01\times10^{-9}\) a.u.；
   - Endpoint-A + Löwdin 分别为
     \(-6.17\times10^{-10}\)、\(-2.00\times10^{-9}\) a.u.。

   因此这一组大步长数据中，主导改善来自 full-band Löwdin；Endpoint-A 相对 legacy-Löwdin 只产生约 \(0.4\%\)–\(0.6\%\) 峰值尺度的差别。

2. **线性吸收场景下，归一化方法几乎不影响结果，时间步才是主导误差。**

   MoS\(_2\) 约 25 fs 激发态数据中，在 \(dt=0.0048\) fs：

   - Endpoint-S 与原生电流最大差异/参考峰值：\(2.28\times10^{-11}\)；
   - full-band Löwdin 与原生：\(1.02\times10^{-10}\)。

   但以 \(dt=0.0024\) fs 为参考，频谱点态最大差异随时间步增加到：

   - \(dt=0.0048\) fs：0.152；
   - \(dt=0.0096\) fs：0.601；
   - \(dt=0.0192\) fs：0.857。

3. **full-band Löwdin 被改为真正的分布式本征求解，并增加抽样式完整验证。**

   新参数 `td_lowdin_verify_freq` 允许每隔指定步数才执行完整 post-Löwdin 验证，降低长期演化成本。连续调用与实际 RT 内存检查未发现按电子步线性增长的矩阵泄漏。

4. **HSE/sHG 输入密度逆相位修复被正式迁移到 ABACUS beta7 综合分支。**

   不再只是早期无 Git 元数据的服务器冻结副本；beta7 谱系中的独立实现提交为：

   `a6f77e44bf225ed835c2d88836274cae8d780321`

5. **引入“只传播占据子空间”的实现。**

   实时传播只更新初始占据列，激发由这些轨道在完整 AO 空间中的演化表达；未占据列保持初态，不再被解释为实时空带本征态。Löwdin 只对活跃占据子空间执行。

6. **发现了精确 sHG 中点相位实现中的新时间层接线错误。**

   初版精确中点传播虽然正确构造了 \(H_{n+1/2},S_{n+1/2}\)，但传播结束后仍用 \(S_{n+1/2}\) 约束端点状态：

   \[
   C_{n+1}^{\dagger}S_{n+1/2}C_{n+1}=I .
   \]

   正确条件应为：

   \[
   C_{n+1}^{\dagger}S_{n+1}C_{n+1}=I .
   \]

   同理，端点能量和电流需要端点 \(H_{n+1}\)、\(S_{n+1}\) 与 \(A_{n+1}\)。

7. **端点 H/S 修复产生了决定性改善。**

   同一 AlP、\(dt=0.02\) fs、50 fs 输入：

   | 指标 | 中点传播但错误沿用中点 H/S | 修复端点 H/S |
   |---|---:|---:|
   | \(J\)–缩放 \(dP/dt\) 相关系数 | 0.1161 | 0.99746 |
   | 平台平均电流 | \(-1.4025\times10^{-7}\) | \(-1.1681\times10^{-9}\) |
   | 平台残差/峰值 | \(-1.067\) | \(-0.03576\) |
   | 拟合比例 \(\alpha\) | \(-5.81\times10^{-4}\) | \(3.84\times10^{-4}\) |

   这说明新增的大错误不是 current 输出本身，而是传播后状态与端点度量不一致。

## 3. REPLICATION：独立重复验证

- full-band Löwdin 的改善在 MoS\(_2\) 的 \(dt=0.05\) 和 \(0.08\) fs 两个时间步上重复出现。
- 分布式 Löwdin分别在 f086 和 beta7 谱系上通过：
  - 分布式结果与串行参考一致；
  - 256 次连续调用稳定；
  - f086 120 步与 beta7 320 步内存测试均未显示线性泄漏。
- Endpoint-S、原生传播和 full-band Löwdin 在 MoS\(_2\) 小时间步吸收谱上几乎一致，构成对“正交化修复在已收敛小步长下不应改变物理结果”的独立验证。
- AlP 端点 H/S 修复同时通过：
  - 单元测试；
  - 零场短测；
  - 非零 \(A\) 短测；
  - 50 fs 完整生产输出；
  - \(J\)–\(dP/dt\) 后处理。

## 4. VARIANT：新版本、参数或体系变体

- ABACUS beta7 综合版本，包含：
  - current1 分项账本；
  - 分布式 full-band Löwdin；
  - `td_lowdin_verify_freq`；
  - erf/logistic；
  - 三方向 Berry 极化；
  - HSE/sHG 输入密度逆相位修复。
- 占据子空间传播：AlP 中活跃带为 32，MoS\(_2\) 冒烟测试各 k 点为 13–14/23 带。
- 精确 sHG 中点相位：
  \[
  \bar H_{R,m}=\frac{\bar H_{R,n}+\bar H_{R,n+1}}2,\qquad
  H_{k,m}=\sum_R e^{i[k+A(t_m)]\cdot R}\bar H_{R,m}.
  \]
- 端点 H/S 重折叠版本。
- MoS\(_2\) 吸收时间步：0.0024、0.0048、0.0096、0.0192 fs。
- AlP 单台阶时间步：0.01、0.02、0.04、0.08 fs。
- HHG 场强变体：0.016 和 0.060 V/Å。
- Endpoint-A-only f086 版本已设计和提交源码，但未核实正式计算。

## 5. CORRECTION/CONTRADICTION：对基线的修正或冲突

1. **`out_current=2` 源码版本澄清。**

   此前对 `out_current=2` 算法的源码核查对象是：

   `2257279bd923f70b8451a8b58ca1e448bfa22e21`

   Git 描述为：

   `v3.11.0-beta6-9-g2257279b`

   不是 f086/beta.2 科学母版。此前把“实际科学计算母版”和“用于源码阅读的 `out_current=2` 版本”混在一起的表述已被纠正。

2. **“只修 current1 相位”不是精确中点传播异常的正确修复。**

   曾建立提交 `71b6606ab466c5ddf7f5c20badca85321d6f6fd9`，尝试把 current1 的 DMR 相位恢复为中点值。但后续定位表明，端点状态不应和中点相位/中点 overlap 混搭。该实验未进入最终端点 H/S 分支，也没有形成可接受科学结论。

3. **对平台 shift 的解释需要分层。**

   基线把传播正交性和 current 时间层列为主要候选。新增证据表明：

   - 巨大的 \(10^{-7}\) 级漂移可以由正交性或端点度量错误造成；
   - 修复后仍存在约 \(10^{-9}\) 的残差；
   - 这一剩余残差未被 Endpoint-A、占据带数或单纯缩短步长统一解释；
   - 因此不能把所有平台 shift 都归因于同一个 bug。

4. **HFX 修复版本身份进一步正式化。**

   早期本地路径只是无 `.git` 的冻结副本；后来已在 beta7 分支中形成独立 Git 提交并纳入正式综合版本。

## 6. 实际运行表

| 目的 | 唯一改变变量 | 固定条件 | 完整 commit | binary / INPUT SHA-256 | 服务器、Job ID、结果路径 | 指标与状态 | 证据完整性 |
|---|---|---|---|---|---|---|---|
| f086 分布式 Löwdin 内存冒烟 | 分布式 Löwdin | MoS\(_2\)，120 步，2 MPI×6 OMP | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | binary `8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`；INPUT 未核实 | WSL；无 Job ID；`/home/zya/opt/abacus-patched/formal-20260730/f086-distributed/` | exit 0，max RSS 1,193,008 kB，无线性增长 | 部分：缺 INPUT hash |
| beta7 分布式 Löwdin内存冒烟 | beta7 移植 | MoS\(_2\)，320 步，2 MPI×6 OMP | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | binary `7aa3b9ab277dced8f810798dae0426c39e71e1c0225f1fd45a8f5a2db94caa06`；INPUT 未核实 | WSL；无 Job ID | exit 0，max RSS 1,194,456 kB，跨 100/200/300 步验证点无阶梯泄漏 | 部分 |
| beta7 HSE/sHG 功能验收 | HSE 与逆相位路径 | MoS\(_2\)，2×2×1，2 MPI×6 OMP | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec`，其中 HFX 修复为 `a6f77e44bf225ed835c2d88836274cae8d780321` | binary 同上；INPUT `6910783f80ad7707da5f663e1245cf09c06357f80eb1e66420bdbcde2005dbfe` | WSL；`/home/zya/abacus-runs/mos2-beta7-hse-hybrid-phase-smoke-libxc-20260730` | 3 步、14 次 `cal_exx_elec`、NaN/Inf=0、exit 0 | 完整功能验收；非科学结论 |
| 占据传播+精确中点本地冒烟 | 占据子空间与精确中点 | MoS\(_2\)，12×12×1，4 MPI×3 OMP，120 步 | 集成版本 `8da2fb09aa28cb4795ccab84f5a712bed2d8668c`；记录提交 `d10ab1b708e649858fde2a345eccbee63783e025` | binary `92ebaae8edd5da2173aeb7ea59582b7887689cde050e21e35e4b46def6e6051c`；INPUT `9176afae0aed65168e1956c8fdf8b5b496ba08f6002e23d3c84f30d8185fb449` | 本地 WSL；`/home/zya/abacus-runs/mos2-beta7-occupied-midphase-memory-smoke-20260804` | 121 输出步，exit 0，107.44 s，max RSS 1,115,252 KiB | 完整探索性验证 |
| AlP 初版占据中点完整运行 | 使用中点传播，但端点仍错误用中点 H/S | 8×8×8，32 MPI×2 OMP，\(dt=0.02\) fs，2500 步，50 fs | `d10ab1b708e649858fde2a345eccbee63783e025` | binary `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783`；INPUT `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | 125，Job `47955`；`/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs`；本地副本 `tmp/alp_current_validation_20260804/...` | 2501 行电流；相关系数 0.116；平台 \(-1.40\times10^{-7}\)；完整输出已下载 | 高；终态 scheduler exit 未保存在本地，输出完整性 verified |
| AlP 端点 H/S 修复完整运行 | 仅增加端点 H/S 重折叠 | 其余输入与上一行相同 | `da4918481ee7ad1589ebe644eae74318974eff5c` | binary `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`；INPUT 同上 | 125，Job `47995`；`/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_dt0020_50fs`；本地副本同上 | 2501 行电流；相关系数 0.99746；平台 \(-1.17\times10^{-9}\) | 高；终态 scheduler exit 未保存，完整结果 verified |
| MoS\(_2\) 线性吸收收敛 | 时间步、原生/Endpoint-S/Löwdin | 8×8×1，约25 fs，z 场 | 各运行完整 commit 未随下载保存；方法分支可推断但不宜硬绑定 | binary/INPUT 未核实 | 125；Job ID 未核实；本地 `analysis/mos2_excitation_absorption_20260731/download_*` | 8 个完成轨迹；小步长三方法一致，时间步主导频谱误差 | 部分 |
| MoS\(_2\) HHG 方法对照 | legacy/Endpoint-S/Löwdin；0.016/0.060 V/Å | 63 fs，其他条件由同组任务保持 | 运行级 commit 未核实 | 未核实 | 125，Jobs `47745`–`47750`；本地 `results/hhg_alp_20260801/backend_cache` | Löwdin 为参考；legacy/Endpoint-S 在低阶谐波和尾电流上存在差异 | 部分 |
| AlP 时间步对照 | \(dt=0.01/0.02/0.04/0.08\) fs | 分布式 Löwdin，50 fs | 运行级 commit 未核实 | 未核实 | 125，Jobs `47766`–`47769`；旧 Löwdin对照 `47770` | dt 收敛非单调；旧/分布式 Löwdin在 \(dt=0.02\) fs 的相对 RMS 差约 \(7.32\times10^{-5}\) | 部分 |

AlP 两份完整输出的附加冻结哈希：

- Job 47955：
  - `current_tot.txt`: `417a7c33f69278caa616f6a3db82f2f6b370ee963f7d8d33ce1250b907abdf7b`
  - `p_values_all.txt`: `7969b9147eb27340babc18d31a21677b84dfa8aa1d0a04e36d9f957914af3b62`
- Job 47995：
  - `current_tot.txt`: `4f7b0f1b47618dc162d647679f6f8a43e92dc9fe2a4a15f17f2b4bfb60168968`
  - `p_values_all.txt`: `32c0f38fa63f3be1db1486215e0ec930b8c66b10f9a1da172b3f12c54e057551`

## 7. 代码版本

| 分支/版本 | 完整 commit | 父版本 | 修改和测试 | 推送/正式使用 |
|---|---|---|---|---|
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` | `18cd9f3d675471a3f5efe112e354a1b776c6eec6` | `td_lowdin_verify_freq`；125 正式编译 | 已推送且历史记录称已 `ls-remote` 核对；正式二进制 |
| `codex/current1-lowdin-verify-frequency-f086-20260728` | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `6b9bcb6e382ae4ad8b8827f35c1a00492f3dc7d3` | Endpoint-A + 验证降频 | 已推送并核对；正式运行情况未核实 |
| `codex/current1-legacy-distributed-lowdin-f086-20260730` | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | `9d50879e110a76fe9c94a6e06e5b40a9fd63ff8e` | 分布式 full-band Löwdin、fixture 释放；单测和内存验证 | 历史 provenance 记录已推送核对；正式构建 |
| `codex/current1-endpoint-normalization-native-f086-20260730` | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` | `f20637dcba3b0c0495246e1347169bcd2697f7f0` | 原生时间层 Endpoint-S 对照 | 已推送核对；正式构建 |
| `codex/beta7-current1-distributed-lowdin-hfx-20260730` | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | `a835e5eec81b3a76346af65453e4b64540c3e1ae` | beta7、分布式 Löwdin、erf/logistic、Berry、HFX 相位；3 个 CTest、HSE smoke、内存测试 | 已推送核对；正式构建 |
| HFX 相位独立提交 | `a6f77e44bf225ed835c2d88836274cae8d780321` | `ff2da4e04c20ba4c88874f1a8caf7fda26d03ad4` | HSE/sHG 输入密度负号相位 | 纳入上述 beta7 正式版本 |
| Endpoint-A-only f086 | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | `9b71b8bec76f171ce877e11ead233923a4be5f4e` | 只改传播矢势端点时间层 | 本地分支存在；远端核对和正式运行未核实 |
| 占据子空间传播 | `5a96e82ee1505832898576d1ff0b873c9f4c37be` | `e9dae3da809fe627b8061da381867b4943905501` | 仅传播活跃占据列、active Löwdin | 合并进入 d10；独立远端状态未核实 |
| 精确 sHG 中点相位 | `b925a3b369359a8388b2f09a0a621b9e48b817cd` | `e9dae3da809fe627b8061da381867b4943905501` | 裸 HR/SR 平均后用中点相位折叠 | 合并进入 d10；随后发现端点 H/S 遗漏 |
| 占据+中点集成正式源 | `d10ab1b708e649858fde2a345eccbee63783e025` | `8da2fb09aa28cb4795ccab84f5a712bed2d8668c` | 集成验证与 provenance | 已推送并核对；Job 47955 正式使用 |
| current1 中点 observable 实验 | `71b6606ab466c5ddf7f5c20badca85321d6f6fd9` | `ae743bf5c7d8126a421f42585cef354da5dbe943` | 仅把 current1 DMR 相位改为中点 | 未进入最终分支；未核实推送或正式运行 |
| 端点 H/S 修复 | `da4918481ee7ad1589ebe644eae74318974eff5c` | `93d0988b268ff132ec53ea7e0874dfc8c47eb038` | 端点重新折叠 H/S；11/11 单测、短测、内存测试 | 已推送并核对；Job 47995 正式使用 |
| 当前 provenance 工作树 | `c5201cbca55179c334ab21acbe2d84e863748630` | `da4918481ee7ad1589ebe644eae74318974eff5c` | 记录 125 构建与运行 | 本地 clean；该 provenance commit 自身是否推送未核实 |

## 8. 提出过的方案

- `td_lowdin_verify_freq`：**completed**。用于降低完整验证频率。
- 分布式 full-band Löwdin：**completed**。
- beta7 迁移与正式 HFX 修复：**completed**。
- 占据子空间传播：**completed**，但其科学收益仍需更多体系验证。
- 精确 sHG 中点相位：**completed → corrected**。初版遗漏端点 H/S，后由 `da491848...` 修复。
- current1 中点 observable A/B：**attempted / rejected**。停止原因是端点状态与中点 observable 混搭缺乏一致离散定义；重启条件是先构造真正一致的中点状态及中点可观测量。
- Endpoint-A-only MoS\(_2\) 吸收对照：**planned / implemented in source / deferred**。未核实正式编译和两项科学任务。
- CFM4 或更高阶 Magnus：**deferred**。重启条件是端点/中点二阶方案和残余 current 偏移先被严格基准化。
- tensor/GPU 的端点 H/S 折叠：**blocked**。当前正式修复只覆盖 CPU MPI/OpenMP 路径；sHG+tensor 应显式退出。
- 动态重分配占据数、一般 smearing 策略：**out of scope / deferred**。
- 7 个长期 125 任务 review packet：**prepared**。有完整 INPUT/binary hash，但本次证据未核实其最终提交 Job ID，因此不能写成 completed。

## 9. 新知识

- 正交化所使用的 metric 必须与状态的物理时间层匹配；“数值上正交”不足以保证物理正确。
- sHG 中快相位与慢变量应分离：
  - 慢变量 \(H_R,S_R\) 在实空间平均；
  - 快相位在目标时间层一次性恢复；
  - 不能直接平均带不同 \(A\) 相位的两个 \(H_k\)。
- 传播器可使用中点 \(H,S\)，但传播后的端点密度、能量、电流、Berry 极化和 Löwdin 必须使用端点 \(A,H,S\)。
- 只传播占据 KS 轨道并不丢失激发：这些轨道仍在完整 AO Hilbert 空间中演化。
- 在已收敛的小时间步弱场吸收中，原生、Endpoint-S 和 full-band Löwdin 可以在 \(10^{-10}\) 峰值尺度内一致；这说明修复在健康区间不应制造新物理。
- 平台平均电流强烈依赖选取窗口。末段仍有相干振荡时，最后一个点不能代表残余直流。
- `out_current=2` 源码审计与实际 f086 科学运行属于不同版本谱系，必须分别标注。

## 10. 结论演化

1. 初始判断：大 \(A\) 下异常与 HSE/sHG 的 Fock 输入密度缺逆相位有关。
2. 基线证据：HSE 新旧 A/B 已证实该根因。
3. 后续 PBE/平台研究：发现大步长下正交性丢失可制造数量级更大的平台漂移；full-band Löwdin显著改善。
4. beta7 迁移：把 HFX 修复、Löwdin和定制场统一到可追溯正式版本。
5. 精确中点阶段：尝试改进传播时间层，却暴露端点状态仍用中点 H/S 的新接线错误。
6. 端点 H/S 修复后：\(J\)–\(dP/dt\) 相关性由 0.116 恢复到 0.997，巨大假漂移消失。
7. 结束时判断：
   - 原 HSE/sHG 大 \(A\) 相位 bug 结论保持成立；
   - PBE/一般 sHG 平台 shift 至少包含“正交性/metric 时间层”与更小的残余离散误差两层；
   - 剩余约 \(10^{-9}\) 电流偏移尚未彻底归因，不能简单称为同一个 bug。

## 11. 失败、负结果、未完成事项

- 初版精确中点版本 Job 47955 是明确负结果：完整运行但电流严重错误。
- current1 中点 observable 提交没有形成可接受 A/B 结论。
- Endpoint-A 相对 legacy-Löwdin 改善很小，不能解释主要平台 shift。
- 小时间步吸收中 Endpoint-S/full-band Löwdin与原生几乎完全相同；这是一项有价值的负结果。
- AlP 修复后仍有约 \(-3.6\%\) 峰值尺度的 \(J-dP/dt\) 平台残差，未解决。
- tensor/GPU sHG 端点 H/S 路径未实现。
- Endpoint-A-only 吸收任务最终运行状态未核实。
- Jobs 47955/47995 的最终 scheduler exit 码未冻结在当前本地证据中，尽管两者均有完整 2501 点输出。
- HHG、吸收和若干 AlP 对照的运行级 commit、binary/INPUT SHA 未随下载结果完整保存。

## 12. 可复用资产

- [MoS₂ 大时间步分析脚本](</E:/agent projects/codex/abacus代码检查/analysis/analyze_mos2_bigdt_25fs_sixway.py>)
- [MoS₂ 大时间步指标](</E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/metrics.json>)
- [吸收谱总结](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/RESULTS_SUMMARY.md>)
- [吸收分析脚本](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py>)
- [HHG/AlP 指标](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/metrics.json>)
- [AlP 固定占据带比较](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/metrics.json>)
- [端点 H/S 后处理脚本](</E:/agent projects/codex/abacus代码检查/tmp/alp_current_validation_20260804/analyze_first_step.py>)
- [分布式 Löwdin beta7 验收记录](</E:/agent projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/docs/provenance/DISTRIBUTED-LOWDIN-BETA7-20260731.md>)：该文件存在于历史提交 `df16e0a9a9913eac6adbb2458c0e684ae792197f`，当前检出分支未包含。
- [端点 H/S 设计](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/superpowers/specs/2026-08-04-beta7-endpoint-overlap-lowdin-design.md>)
- [端点 H/S 正式运行记录](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-endpoint-hs-125-build-alp-run.md>)
- [占据中点正式运行记录](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-occupied-midphase-125-build-alp-run.md>)
- [早期 HFX 修复冻结源码](</E:/agent projects/codex/abacus代码检查/server-work/codex_abacus_hfx_debug_20260720/source>)
- [HFX 修复补丁](</E:/agent projects/codex/abacus代码检查/results/hse_k0606_t0050/codex-tracked.patch>)

## 13. 证据索引

- 基线：
  - [工作交接](</E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流调试工作交接_20260725.md>)
  - [阶段总结](</E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流bug调试阶段总结_20260727.md>)
  - [HFX 根因报告](</E:/agent projects/codex/abacus代码检查/results/root_cause_report/ABACUS_RT_HSE_HFX_INPUT_PHASE_ROOT_CAUSE.md>)
- Job 47955：
  - Run `alp_occMid_d10_dt0020_50fs-47955-2026-08-03T174639Z`
  - 服务器目录 `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs`
  - commit `d10ab1b708e649858fde2a345eccbee63783e025`
- Job 47995：
  - Run `alp_occMid_endHS_da491_dt0020_50fs-47995-2026-08-04T074712Z`
  - 服务器目录 `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_dt0020_50fs`
  - commit `da4918481ee7ad1589ebe644eae74318974eff5c`
- 构建 Jobs：
  - `47954`：PENDING 后取消，转 125 登录节点编译；
  - `47981`、`47982`：环境准备失败；
  - `47983`、`47986`：错误尝试下载依赖后取消；
  - `47989`：端点 H/S 正式构建成功。
- HHG Jobs：`47745`–`47750`。
- AlP 时间步 Jobs：`47766`–`47770`。
- `out_current=2` 审计源码：
  - `2257279bd923f70b8451a8b58ca1e448bfa22e21`
  - `v3.11.0-beta6-9-g2257279b`
- HFX 早期冻结源码没有 `.git` 元数据；其母版描述为
  `f09748a486600aebb6d9bc26cfe78412a9de46a2 + 用户定制修改 + HFX 相位补丁`。

## 14. 自检

- 未把基线已完整覆盖的 HSE/sHG 根因、旧 A/B、Endpoint-S、Endpoint-A 和 full-band Löwdin发现过程重新冒充新增；只记录了基线后的迁移、扩展验证与新端点 H/S 错误。
- 未把 review packet、Endpoint-A-only 设计或 current1 中点 observable 方案写成已完成科学结论。
- 所有写出的 commit 均使用完整 SHA；正文中公式版本名没有用短 SHA替代身份。
- 精确数值均来自现有 CSV/JSON、provenance 或只读重跑现有分析脚本。
- 对 Jobs 47955/47995 区分了“完整输出 verified”和“scheduler 最终 exit 未冻结”。
- 没有把本地 `origin` 远端跟踪分支缺失误判成历史版本未推送；推送状态仅采用当时 provenance 中明确记录的 `git ls-remote` 核对结果。
- 已纳入后期修正：初版精确中点并非最终正确版本，端点 H/S 修复才恢复物理一致性。
