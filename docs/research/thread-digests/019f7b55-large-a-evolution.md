---
thread_id: 019f7b55-c74a-74d3-87c9-20c2b4466077
title: "检查 ABACUS 大 A 演化异常"
source_turn_id: 019fe1de-4db5-7363-8161-89147975056e
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 元数据、可能父任务和分叉点

- 任务标签：`检查 ABACUS 大 A 演化异常`
- 协调来源任务：`019fcd88-6701-72e3-91d5-6b9b528feb58`，由 delegation 元数据确认。
- 被审计历史任务自身的 thread ID：未核实。
- 可能父任务：ABACUS 周期体系 HSE/sHG 大 \(A\) 演化异常调查，inferred。
- 推定分叉点：从最初的 HSE 演化问题逐渐分叉为：
  1. sHG HFX 输入密度相位；
  2. VG 规范协变性；
  3. `current1/current2` 平台偏置；
  4. 非正交基传播与 Löwdin 修复。
- B-20260727 已吸收前三条主线的大部分内容，并完整覆盖后续 current1/Löwdin 主线。

## 2. NEW / REPLICATION / VARIANT

### NEW：HSE `current2` 的 HFX 晶胞重映射假说

基线只保留了“HSE `current2` 尚未收敛或修复”的边界，没有展开以下具体源码假说：

- 传播路径 `add_Hexx_td` 直接使用 LibRI 原始 `cell1` 乘 hybrid-gauge 相位；
- 电流路径 `sum_HR → add_HexxR` 先通过 `cell_nearest` 把 \(R\) 映射到最近镜像，之后才乘 \(e^{iA\cdot R}\)；
- 相差一个 Born–von Kármán 超胞的两个 \(R\)，在离散 \(k\) 点的 \(e^{ik\cdot R}\) 下等价，但对一般有限 \(A\)，\(e^{iA\cdot R}\) 并不等价。

因此“先映射 \(R\)，后乘 \(A\) 相位”可能破坏 HFX 电流路径的规范一致性，但这仍是未完成 A/B 的源码假说。[完整报告](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/REPORT.md:139>)

### VARIANT：用同一组完整 HSE A/B 输出检查 `current2`

没有新启动计算，而是对基线已经纳入的 8×8×1 HSE old/patched 传播做附加 observable 分析：

- patched 的 \(P_a/P_b\) 已进入有界平台；
- 但 patched `current2` 的 \(J_x\) 仍有显著负偏置；
- patched \(J_x\) 与缩放 \(dP_x/dt\) 的相关系数约 `0.8353`，归一化 RMSE 约 `0.5063`。

这是同一运行的附加分析，不是独立重复实验。

### REPLICATION

- 6×6×1 短程 A/B 到 8×8×1 完整平台期 A/B 属于基线已收录的 replication。
- 本任务没有发现基线之后新的独立重复运行。

## 3. CORRECTION / CONTRADICTION

### 已由基线吸收的修正

- “\(P_x\) 是投影本身造成的异常”被修正为：异常先发生在原始 \(P_a/P_b\)，投影只是线性重组。[证据](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/REPORT.md:10>)
- “VG 可以机械复制 sHG 的逆相位补丁”被修正为：两者都必须规范协变，但相位归属不同，VG 必须单独推导。[边界](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/ABACUS_RT_HSE_HFX_INPUT_PHASE_ROOT_CAUSE.md:291>)
- “HSE `current2` 可能完全没有加入 HFX”被源码检查削弱：`sum_HR` 确实通过 `add_HexxR` 加入 HFX；问题更可能在矩阵表示、晶胞索引、相位或离散收敛。
- “官方 2257279b 是现有 erf/sHG 算例母版”被修正为：正式 erf/sHG 路线的母版始终是服务器 `f09748a + 用户完整未提交补丁`，后来由 `f086efed7` 冻结为可追溯快照；225 仅用于补丁开发。

### 与 B-20260727 的冲突

未发现能够推翻 B-20260727 主结论的新证据。

附加 `current2` 结果不否定 HSE 输入相位修复，因为：

- 传播健康判据使用原始 \(P_a/P_b\)；
- `current2` 偏置是另一条 observable/离散实现问题；
- 当前只有 `dt=0.04 fs`、8×8×1 单点数据，不能区分时间步、\(k\) 点和源码实现。

## 4. 实际运行

本任务相对基线没有新增运行。以下是产生新增 `current2` 分析的两项基线运行：

| 字段 | old | patched |
|---|---|---|
| 服务器 | 125，Slurm | 125，Slurm |
| Job ID | `47394` | `47393` |
| 节点 | `cu03` | `cu02` |
| 状态 | exit `0` | exit `0` |
| 完整源码 commit | `f09748a486600aebb6d9bc26cfe78412a9de46a2` + 16 个 dirty 定制文件 | 同一 dirty 母版 + HSE/sHG 输入相位补丁，补丁 commit 未核实 |
| binary SHA-256 | `5e1a991564afac936594039ba512bc84622b60e25ea564f1fd0cf3308436345b` | `a627f7e48abb887ac073d051b49273895143008c21ca7461749fbf96895fe592` |
| INPUT SHA-256 | `91d3bd29d5978d19914cb91aa7e62f1206990f30f1524e19e9822826966a9f53` | 相同 |
| KPT SHA-256 | `82811c399f1f50931bd4122662df9d0760e738a853c62e3d480a56de7a5ec78c` | 相同 |
| STRU SHA-256 | `e6b656d3222fb6e4c3ab2adcf08e5a251f330435a8fae21478fccc846c2fd0dc` | 相同 |
| 远程路径 | `/public/home/hlx/zya/work/codex_abacus_hfx_debug_20260720/cases/hse_unpatched_k0808_full` | `/public/home/hlx/zya/work/codex_abacus_hfx_debug_20260720/cases/hse_patched_k0808_full` |
| \(P_a\) 平台净漂移 | `+0.1190564` | `−0.0000603` |
| `current2` \(J_x\) 平台均值 | `−3.6998358e−8` a.u. | `−1.5213488e−7` a.u. |
| 最后 100 点 \(J_x\) 均值 | `+8.1214218e−10` a.u. | `−1.5890866e−7` a.u. |

Job 身份分别可由 [old srun.log](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/old/srun.log:1>) 和 [patched srun.log](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/patched/srun.log:1>) 核实。

测试占用已有 allocation；暂停的生产 PID 最终均已恢复。RT Studio Run ID：未核实。

## 5. 代码版本与远端核对状态

### 科学母版边界

- 实际母版：官方 `f09748a486600aebb6d9bc26cfe78412a9de46a2` 加用户 16 个未提交定制源码文件。
- 后来的 `f086efed7` 是该完整 dirty 母版的冻结快照；16/16 文件 SHA-256 一致。[谱系证据](<E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流bug调试阶段总结_20260727.md:72>)
- HSE/sHG 补丁是在同一母版的隔离复制上增加：
  - `hybrid_gauge_phase.h`；
  - 两条 `DMK → Ds → cal_exx_elec` 入口接线；
  - 解析相位单测。
- HSE patched 树的完整补丁已冻结，但没有找到独立完整 Git commit。
- 该历史 HSE patched 版本的 GitHub 推送和远端 SHA 核对：未核实。
- 因此按当前 `AGENTS.md`，它应视为“历史上有完整二进制/输入哈希的验证版本”，不能重新称为符合当前规则的正式 GitHub 科学版本。

### 2257279b 边界

- `2257279b` 不含用户 erf/ramp/logistic 完整定制，不能直接运行现有算例。
- 错误以 225 树准备的 Slurm `47540` 已取消，未进入科学统计。
- 225 工作树中的各类 current 补丁属于开发/移植资产，不是服务器科学二进制的真实母版。

## 6. 方案及状态

| 方案 | 状态 | 说明 |
|---|---|---|
| sHG HFX 输入密度乘 \(e^{-iA\cdot R}\) | completed | 两个入口补齐并完成解析测试、6×6 和 8×8 A/B |
| HFX 输出 folding 保持既有正相位 | completed | 未修改输出侧 |
| 机械把 sHG 补丁复制到 VG | rejected | 可能重复计相位，需按 VG 表示重新推导 |
| VG HFX 规范协变调查 | deferred | 已提交 TZDP/10×10×1 任务，但最终结果未审核 |
| gamma-only 实数 `Tdata` 支持有限 \(A\) | deferred | 当前 helper 为 no-op |
| HSE `current2` 的 dt/\(k\) 收敛 | planned | 未找到已完成的严格对照 |
| HFX `cell_nearest` 映射顺序 A/B | planned | 只有源码假说，无运行 A/B |
| `nspin=2/4 + HSE + current2` 自旋分通道修复 | planned | 问题已定位，修复及回归未完成 |
| 用 `current2` 单条曲线否定 HSE 传播修复 | rejected | \(P_a/P_b\) 与 J 属于不同问题链 |
| 简单端点密度平均 | rejected | dt=0.01 shift 恶化 19.78%，已被基线覆盖 |
| 单独 endpoint-A / 相干中点 observable | rejected as main cause | 仅小幅改善，已被基线覆盖 |
| Endpoint-S 与 full-band Löwdin | completed | 已被 B-20260727 完整覆盖 |

## 7. 新知识与结论演化

本任务唯一值得独立登记的遗漏知识是：

> 在离散 \(k\) 网格中，\(R\) 与 \(R+L_{\mathrm{BvK}}\) 对 \(e^{ik\cdot R}\) 等价，并不保证对 \(e^{iA\cdot R}\) 等价。因此涉及 hybrid-gauge 相位时，晶胞最近镜像映射和乘相位的顺序可能具有物理后果。

结论演化为：

1. 大 \(A\) 下 HSE 演化异常不是 Fock 模长发散；
2. 已确认的主因是 sHG HFX 输入密度缺少逆相位；
3. 修复传播后，原始 \(P_a/P_b\) 恢复有界平台；
4. 但这不自动验证 VG、gamma-only 或 HSE `current2`；
5. HSE `current2` 的附加分析暴露出独立的不一致，需要从 dt/\(k\) 收敛和 HFX \(R\)-index 接线继续调查。

## 8. 失败、负结果、未完成事项

- 补丁前解析单元测试的失败日志没有保存，只有补丁后 4/4 通过记录。
- HSE `current2` 只有单组 `dt=0.04 fs`、8×8×1 数据，不能判断是实现 bug 还是未收敛。
- HFX `cell_nearest` 映射假说没有对应 A/B。
- VG TZDP 与 10×10×1 任务虽已提交，但未找到审核后的完整结论。
- gamma-only 实数密度路径没有支持有限 \(A\)。
- `nspin=2/4 + HSE + current2` 的 Fock 自旋混加问题尚未修复。
- 历史 HSE patched 源码没有核实为已推送 GitHub 的完整 commit。
- 未找到可以证明这些历史二进制满足当前 GitHub-first 正式流程的证据。

## 9. 可复用资产和证据索引

- [HFX 输入相位根因报告](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/ABACUS_RT_HSE_HFX_INPUT_PHASE_ROOT_CAUSE.md>)
- [8×8×1 完整 HSE A/B 报告](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/REPORT.md>)
- [逐步 Pa/Pb 对照 CSV](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/pa_pb_full_comparison.csv>)
- [current2 完整统计](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/current_comm_statistics.json>)
- [current2 逐步对照](<E:/agent projects/codex/abacus代码检查/results/hse_k0808_full/current_comm_comparison.csv>)
- [完整运行状态证据](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/evidence/k0808-full-pair.state>)
- [输入文件哈希](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/evidence/k0808-full-inputs.sha256>)
- [二进制哈希](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/evidence/test-binaries.sha256>)
- [原始 dirty patch](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/evidence/source-dirty.patch>)
- [相位单测日志](<E:/agent projects/codex/abacus代码检查/results/root_cause_report/evidence/LastTest.log>)
- [完整版本与工作交接](<E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流调试工作交接_20260725.md>)
- [B-20260727 阶段总结](<E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流bug调试阶段总结_20260727.md>)

## 10. 与基线的逐项覆盖映射

| 历史内容 | 基线覆盖 |
|---|---|
| HSE/sHG 输入密度缺逆相位 | 根因报告第 1–9 节 |
| \(e^{-iA\cdot R}\) 符号与两个入口接线 | 根因报告源码与补丁章节 |
| 6×6 短程 A/B | 根因报告第 7.2 节 |
| 8×8 完整平台 A/B | 根因报告第 7.3 节及完整 HSE 报告 |
| \(P_x\) 不是独立投影 bug | 完整 HSE 报告及 20260725 交接 |
| VG 不能机械复制 sHG 修复 | 根因报告结论边界及交接第 2.6 节 |
| HSE `current2` 未验证 | 根因报告第 9 节 |
| PBE current1/current2 基本一致 | 20260725 交接第 4、5 节 |
| 简单密度平均、endpoint-A、相干中点负结果 | 20260725 交接及 B-20260727 第 4 节 |
| legacy 中点 S、Endpoint-S、full-band Löwdin | B-20260727 全面覆盖 |
| `nspin=2/4 + HSE + current2` Fock 混加 | 20260725 交接第 6 节 |
| f097 dirty 母版、f086 快照、225 开发树边界 | 20260725 交接第 7 节 |
| VG TZDP/10×10×1 和锌闪锌矿任务身份 | 20260725 交接第 7.8 节 |
| RT Studio 18083/18084 与真实队列事实源 | 20260725 交接第 7.7 节 |
| C++ 教学问答 | 无独立科学增量，不进入研究结论账本 |
| HSE `current2` 的详细数值及 `cell_nearest` 假说 | **基线叙事未完整吸收；本次提取的主要增量** |

## 11. 自检

- 全程只读；未修改文件、Git、服务器任务或外部状态。
- 未启动新计算或后处理。
- 精确数值均可定位到冻结的报告、JSON、日志或哈希文件。
- 将同一 HSE A/B 的 `current2` 分析标为 VARIANT，没有冒充新运行。
- 将 `cell_nearest` 机制保持为未验证假说，没有提升为根因。
- 未把 225 开发树写成 erf/sHG 科学母版。
- 未把历史 dirty HSE patch 宣称为符合当前 GitHub-first 规则的正式版本。
- 未自行给出摘要验收等级。
