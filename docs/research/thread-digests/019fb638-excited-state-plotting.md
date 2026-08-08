---
thread_id: 019fb638-4107-77c3-b7d5-f837ee0fff25
title: "激发态绘图"
source_turn_id: 019fe1db-1947-7d81-a669-1e3ecdfa6a58
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`激发态绘图`
- 来源任务：`019fcd88-6701-72e3-91d5-6b9b528feb58`，verified。
- 增量基线：B-20260727，verified。
- 可能父线：ABACUS 周期体系 current1/Löwdin 调试主线，inferred。
- 分叉位置：在 2026-07-29 完成 125 上的正式 full-band Löwdin 版本与并行布局调整后，转入 MoS₂ \(8\times8\times1\)、约 25 fs 激发态电流与吸收谱比较，inferred。
- 本次主要时间范围：2026-07-29 至 2026-07-31。
- 本次只读提取未修改文件、Git、服务器任务或外部状态。

## 2. NEW：新增事实

1. 新增了一套 MoS₂ 激发态时间步收敛数据：

   - 原生传播、无归一化修复：
     \[
     \Delta t=0.0024,\ 0.0048,\ 0.0096,\ 0.0192\ \mathrm{fs}.
     \]
   - Endpoint-S 逐带归一化：\(\Delta t=0.0048\ \mathrm{fs}\)。
   - full-band Löwdin：\(\Delta t=0.0024,\ 0.0048,\ 0.0096\ \mathrm{fs}\)。

2. 八份进入正式汇总的数据均覆盖约 25 fs，使用 MoS₂ 旧 current-debug 结构、\(8\times8\times1\) 网格、z 方向短阶跃场；阶跃场物理持续时间固定为 \(0.0384\ \mathrm{fs}\)。

3. 在 \(\Delta t=0.0048\ \mathrm{fs}\) 下，三种方法的激发态结果几乎完全一致：

   \[
   \frac{\max|\Delta J_z|}{\max|J_z^\mathrm{ref}|}
   =
   2.28\times10^{-11}
   \]

   对 Endpoint-S vs 原生；

   \[
   \frac{\max|\Delta J_z|}{\max|J_z^\mathrm{ref}|}
   =
   1.02\times10^{-10}
   \]

   对 full-band Löwdin vs 原生。

   吸收谱最大相对差异分别约为 \(6.01\times10^{-12}\) 和 \(1.14\times10^{-10}\)。

4. 本激发态算例中，可见差异主要由时间步控制，而不是归一化/正交化：

   | \(\Delta t\) (fs) | 相对 0.0024 fs 的 0.5–25 eV 最大点态谱差 |
   |---:|---:|
   | 0.0048 | 0.152 |
   | 0.0096 | 0.601 |
   | 0.0192 | 0.857 |

5. 25 fs 轨迹对应傅里叶极限约

   \[
   \Delta E\simeq \frac{h}{T}=0.165\ \mathrm{eV}.
   \]

   十倍零填充只使曲线平滑，不提高真实能量分辨率。

6. \(0.0024\) 与 \(0.0048\ \mathrm{fs}\) 的主要峰位基本一致；5–20 eV 内代表峰约为：

   \[
   9.13,\ 9.55,\ 11.38,\ 12.06,\ 14.49,\ 16.86,\ 17.42,\ 19.42\ \mathrm{eV}.
   \]

7. 末段没有明确直流残余：最后 5 fs 的 \(J_z\) 均值约 \(10^{-9}\)–\(10^{-8}\) a.u.，而 RMS 为 \(1.4\times10^{-6}\)–\(2.1\times10^{-6}\) a.u.，说明末段主要是相干振荡。

8. 主报告完成后又新增两个 Endpoint-A-only 原始对照任务：

   - \(\Delta t=0.0096\ \mathrm{fs}\)，Slurm 47736；
   - \(\Delta t=0.0192\ \mathrm{fs}\)，Slurm 47737。

   两者均已由 `sacct` 核实 `COMPLETED 0:0`，但未发现它们被下载、绘制或纳入吸收谱指标表。

## 3. REPLICATION：独立重复验证

- 原生传播和 full-band Löwdin 两套独立时间步序列给出了几乎相同的步长误差：

  - \(0.0048\) vs \(0.0024\ \mathrm{fs}\)：两套频谱差均约 0.152；
  - \(0.0096\) vs \(0.0024\ \mathrm{fs}\)：两套频谱差均约 0.601。

  这独立重复了“当前激发态频谱差异主要受时间离散控制”的判断。

- 在相同 \(\Delta t=0.0048\ \mathrm{fs}\) 下，原生、Endpoint-S 和 full-band Löwdin 三者一致到 \(10^{-10}\) 或更低相对量级，重复验证了本体系、该场形和该时间窗内，正交修正不会显著改变激发响应。

- Endpoint-A-only 的 47736/47737 均完整输出了预期行数：

  - 47736：`current_tot.txt` 2605 行；
  - 47737：`current_tot.txt` 1303 行。

  这验证了版本可运行，但尚未形成频谱层面的重复验证。

## 4. VARIANT：新版本、参数或体系变体

### 参数变体

- 固定：
  - MoS₂ 旧结构；
  - \(8\times8\times1\)；
  - PBE、HG；
  - z 方向短阶跃场；
  - 场持续 \(0.0384\ \mathrm{fs}\)；
  - 总物理时间约 25 fs；
  - `scf_thr 1e-8`。
- 改变：
  - 时间步 \(0.0024\)–\(0.0192\ \mathrm{fs}\)；
  - 原生、Endpoint-S、full-band Löwdin 三种传播后约束；
  - 后期增加 Endpoint-A-only 传播时间层变体。

### Endpoint-A-only 新版本

- 分支：`codex/current1-endpoint-a-only-f086-20260731`
- 完整 commit：
  `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`
- GitHub 远端已核对指向同一完整 SHA。
- 该版本只移植 Endpoint-A 时间层，不含 Endpoint-S、Löwdin、current1 分项或相干中点 observable。

## 5. CORRECTION/CONTRADICTION：对基线的修正或冲突

1. B-20260727 中 Löwdin 对近基态 ramp 电流平台偏移有显著改善；本增量表明：

   > 不能把这种改善外推为“Löwdin 会显著改变所有激发态电流或吸收谱”。

   在当前 MoS₂ 短脉冲激发算例中，Löwdin 与原生传播的差别低至 \(10^{-10}\) 相对量级。

2. “时间步改变只造成很小的时间平移”不适用于大步长吸收谱：

   - \(0.0096\ \mathrm{fs}\) 已出现明显峰高变化；
   - \(0.0192\ \mathrm{fs}\) 在高能区明显畸变。

3. 吸收谱的点态最大误差对轻微峰位移动非常敏感，不能直接解释为总谱权重误差。

4. RT Studio 当时的 `abacus_absorption` adaptor 只是 placeholder dry-run，未实际生成频谱；正式频谱改用 ABACUS 自带 `plot_absorption.py`。这属于后处理能力修正，不是科学结果冲突。

5. 后期理论讨论将 Endpoint-A-only 降级为诊断方案：更合理的 sHG 中点构造应平均慢变的 \(\bar H_R\)，再显式恢复精确中点相位。Endpoint-A-only 的成功运行本身不能证明其传播形式更准确。

## 6. 实际运行表

全部任务位于服务器 125。

| 目的/方法 | 唯一改变变量 | 固定条件 | 完整 commit | binary SHA-256 | Job ID | INPUT SHA-256 | 结果路径 | 指标/状态 | 证据 |
|---|---|---|---|---|---:|---|---|---|---|
| 原生 dt 收敛 | dt=0.0024 fs | K881、25 fs、z 脉冲 | 未核实；运行时绑定旧 f097 custom 二进制 | `5e1a991564afac936594039ba512bc84622b60e25ea564f1fd0cf3308436345b` | 47722 | `4186253034b435d105ab591078fc7915bbc62636dcd7c77d39605c1ec295c68f` | `/public/home/hlx/zya/work/mos2_excitation_normalization_native_ab_20260731/mos2_k881_dt00024_abs25_base_native_125_r1` | 完成；参考谱 | 高，源码 commit 绑定不足 |
| 原生 dt 收敛 | dt=0.0048 fs | 同上 | 未核实 | 同上 | 47723 | `56b9623bda6e19edb98d8b18c0c8046b7a680dc822b70f456e3fdd8f553add3c` | 同项目对应 Job 目录 | 完成；谱差 0.152 | 高，commit 不完整 |
| 原生 dt 收敛 | dt=0.0096 fs | 同上 | 未核实 | 同上 | 47724 | `0a96894a428c9334b55bb395903eb1b7a022d83f168c4e383d52183b1c548f08` | 同项目对应 Job 目录 | 完成；谱差 0.601 | 高，commit 不完整 |
| 原生 dt 收敛 | dt=0.0192 fs | 同上 | 未核实 | 同上 | 47725 | `b850e4abc950d7d293db559ee3408fd93b390a3084b56178bbaabe9afeb50863` | 同项目对应 Job 目录 | 完成；谱差 0.857 | 高，commit 不完整 |
| Endpoint-S 对照 | 仅版本；dt=0.0048 fs | 与原生 0.0048 输入一致 | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` | `0e5ed2070c65c778e85882fe2606dd4c253e1795257b117e4ad396d1095ed946` | 47727 | `56b9623bda6e19edb98d8b18c0c8046b7a680dc822b70f456e3fdd8f553add3c` | 同项目对应 Job 目录 | 完成；相对原生电流差 \(2.28\times10^{-11}\) | 高 |
| full-band Löwdin dt 收敛 | dt=0.0024 fs | K881、25 fs、相同场 | `7b99985c083f657d0b98d881084504bb9d59599a` | `1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a` | 47702 | `1448f3eaf6254c465f096d1c97372eddf9af0d675e9add97b177df3b0a86b756` | `/public/home/hlx/zya/work/mos2_k881_dt00024_abs25_125_r6` | 完成；与原生差 \(1.05\times10^{-10}\) | 高 |
| full-band Löwdin dt 收敛 | dt=0.0048 fs | 同上 | 同上 | 同上 | 47703 | `3c58bc9e7229aed4247f3cb9c641383abc29780c56657a6372bd8be7d01265ff` | `/public/home/hlx/zya/work/mos2_k881_dt00048_abs25_125_r6` | 完成；与原生差 \(1.02\times10^{-10}\) | 高 |
| full-band Löwdin dt 收敛 | dt=0.0096 fs | 同上 | 同上 | 同上 | 47704 | `ad4ff992ae25d34b0b612d0ddb9001ba7e131655e3a336a0dfeef8117abfff9c` | `/public/home/hlx/zya/work/mos2_k881_dt00096_abs25_125_r6` | 完成；与原生差 \(1.04\times10^{-10}\) | 高 |
| Endpoint-A-only | 仅传播 A 时间层；dt=0.0096 fs | 输入与原生 0.0096 一致 | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | `7b79d91e10a2ea0dc0fa29a9c802cb4ded16522db4fed8e7aa873989327b5823` | 47736 | `0a96894a428c9334b55bb395903eb1b7a022d83f168c4e383d52183b1c548f08` | `/public/home/hlx/zya/work/mos2_excitation_normalization_native_ab_20260731/mos2_k881_dt00096_abs25_endpointA_only_125_r1` | `COMPLETED 0:0`；2605 行；未分析 | 中 |
| Endpoint-A-only | 仅传播 A 时间层；dt=0.0192 fs | 输入与原生 0.0192 一致 | 同上 | 同上 | 47737 | `b850e4abc950d7d293db559ee3408fd93b390a3084b56178bbaabe9afeb50863` | `/public/home/hlx/zya/work/mos2_excitation_normalization_native_ab_20260731/mos2_k881_dt00192_abs25_endpointA_only_125_r1` | `COMPLETED 0:0`；1303 行；未分析 | 中 |

共同文件：

- STRU SHA-256：`da2632d7cec6da3e572cf50f7191615406ce3098db06016d44a762deecd145c0`
- KPT SHA-256：`82811c399f1f50931bd4122662df9d0760e738a853c62e3d480a56de7a5ec78c`

## 7. 代码版本

### 激发态汇总使用的 full-band Löwdin

- 分支：`codex/current1-legacy-lowdin-verify-frequency-f086-20260728`
- 完整 commit：`7b99985c083f657d0b98d881084504bb9d59599a`
- 父提交：`18cd9f3d675471a3f5efe112e354a1b776c6eec6`
- 修改：将完整 post-Löwdin 验证采样频率默认设为 100；Löwdin 科学实现为继承内容。
- 推送：已推送并由 `git ls-remote` 核对。
- 正式使用：是，47702–47704。
- 测试：该分支已有构建与正式任务运行证据；本提取未找到独立单测日志全文。

### Endpoint-S

- 分支：`codex/current1-endpoint-normalization-native-f086-20260730`
- 完整 commit：`43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`
- 父提交：`f20637dcba3b0c0495246e1347169bcd2697f7f0`
- 修改：使用终点 overlap 做逐带归一化。
- 推送：远端完整 SHA 已核实。
- 正式使用：是，47727。
- 科学内容属于基线已覆盖内容；这里只记录其新增激发态复现。

### Endpoint-A-only

- 分支：`codex/current1-endpoint-a-only-f086-20260731`
- 完整 commit：`4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`
- 直接父提交：`9b71b8bec76f171ce877e11ead233923a4be5f4e`
- 科学母版：`f086efed74b382a84c41516667174f94ef84190c`
- 修改文件：5 个；只涉及 Endpoint-A 时间层辅助函数、调用接线和单测。
- 推送：远端分支指向完整 commit，已核实。
- 测试：
  - 单测源码存在；
  - 单测实际执行日志：未核实；
  - 47736、47737 两个 25 fs 正式任务完成，构成集成运行验证。
- 正式使用：是，但结果尚未形成科学比较结论。

### 原生基线

- 二进制：
  `/public/home/hlx/zya/work/codex_current_midpoint_f097_20260724/bin/abacus_old_f097_custom`
- SHA-256 已只读核实。
- 该二进制与哪个完整 Git commit 严格绑定：未核实。不能仅凭其与 f086 科学母版内容相近而填写 `f086efed...`。

## 8. 提出过的方案

| 方案 | 状态 | 停止原因/重启条件 |
|---|---|---|
| 汇总已完成激发态电流 | completed | 已生成时间域图、差分图和 CSV |
| 从 `current_tot.txt` 计算吸收谱 | completed | 使用 ABACUS 官方 `plot_absorption.py` |
| RT Studio `abacus_absorption` adaptor | blocked | 当时仅 placeholder dry-run；需后端实现真实频谱适配器 |
| 由 Berry 极化构造频谱 | blocked | 这批任务没有可用的 Berry `P = ...` 序列 |
| Endpoint-S 其他步长加入汇总 | deferred | 汇总时仍在运行/排队；完成后可扩充同方法 dt 收敛 |
| \(0.0024\ \mathrm{fs}\) 作为定量参考 | completed/adopted | 当前最细时间步 |
| \(0.0048\ \mathrm{fs}\) 作为经济型半定量参数 | completed/adopted | 峰位基本一致，但峰高已有约 15% 点态差 |
| \(0.0096/0.0192\ \mathrm{fs}\) 用于定量谱 | rejected | 幅值增强或高能区畸变明显 |
| Endpoint-A-only 检查峰位错移 | runs completed, analysis deferred | 两任务完成但未下载/绘图；重启条件是收集 47736/47737 输出并与同 dt 原生结果比较 |
| 将 Endpoint-A 作为最终传播改进 | deferred | 后期理论认为应优先显式构造精确 sHG 中点相位，Endpoint-A 仅保留诊断意义 |

## 9. 新知识

1. 吸收谱误差不等同于电流最大点差；峰位轻微左右错移会放大逐点谱差。
2. 同物理脉冲必须随时间步调整 `td_tend`：
   \[
   N_\text{field}\Delta t=0.0384\ \mathrm{fs}.
   \]
3. 总物理时间固定时，实际电子步数按各时间步取整，因此末时刻略有不同：
   \(25.0008\)–\(25.0176\ \mathrm{fs}\)。
4. 25 fs 时间窗无法支持优于约 0.165 eV 的真实能量分辨率。
5. 激发后的高频电流主要表现为相干振荡；尾部单点不能当作残余电流。
6. 正交化对“近基态长期漂移”和“短脉冲激发频谱”的影响可以完全不同。
7. 后期 sHG 时间层认识：
   \[
   \bar H_{R,m}\approx\frac{\bar H_{R,n}+\bar H_{R,n+1}}{2},
   \qquad
   H_{k,m}=\sum_R e^{i[k+A(t_m)]\cdot R}\bar H_{R,m}.
   \]
   这比直接把传播层改成 Endpoint-A 更接近理论目标。

## 10. 结论演化

- 初始判断：归一化或全带正交化可能同时改善激发态电流与吸收谱。
- 第一批证据：在 \(\Delta t=0.0048\ \mathrm{fs}\) 下，原生、Endpoint-S 和 Löwdin 几乎完全重合。
- 判断更新：这批激发态结果中，正交修正不是可见差异来源。
- 时间步证据：\(0.0096\) 和 \(0.0192\ \mathrm{fs}\) 的谱形逐渐失真。
- 判断更新：当前吸收谱精度主要由时间离散控制。
- 后续怀疑：不同步长的谱峰存在左右错位，可能与传播 A 时间层有关。
- 行动：构造并完成 Endpoint-A-only 的 47736/47737。
- 结束时判断：Endpoint-A 假设尚未由频谱比较验证；不能把两个任务“完成”写成“Endpoint-A 已改善吸收谱”。

## 11. 失败、负结果、未完成事项

- Endpoint-S 和 full-band Löwdin 在当前激发态算例中没有产生可分辨改善，是明确负结果。
- RT Studio 吸收谱 adaptor 当时不能实际运行。
- 缺少 Berry 极化序列，无法做激发态 \(J=dP/dt\) 或极化频谱交叉验证。
- Endpoint-S 其他时间步未纳入 2026-07-31 汇总。
- Endpoint-A-only 47736/47737 已完成，但未发现本地下载、吸收谱、对照图或数值指标。
- 原生基线二进制的完整源码 commit 绑定未核实。
- Endpoint-A-only 单元测试的实际执行日志未核实。
- 25 fs 频谱分辨率有限；零填充不能弥补。
- 主报告没有覆盖后来完成的 Endpoint-A-only 两份数据。

## 12. 可复用资产

- 汇总与绘图脚本：
  [analyze_completed_excitation.py](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py>)
- 结果说明：
  [RESULTS_SUMMARY.md](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/RESULTS_SUMMARY.md>)
- 完成任务表：
  [completed_runs_summary.csv](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/tables/completed_runs_summary.csv>)
- 对比指标：
  [comparison_metrics.csv](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/tables/comparison_metrics.csv>)
- 峰位表：
  [absorption_peaks_0p5_25eV.csv](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/tables/absorption_peaks_0p5_25eV.csv>)
- 原生 dt 收敛图：
  [absorption_native_dt_convergence.png](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/figures/absorption_native_dt_convergence.png>)
- 三版本同 dt 图：
  [absorption_dt00048_three_versions.png](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/figures/absorption_dt00048_three_versions.png>)
- Endpoint-A-only 设计：
  [2026-07-31-endpoint-a-only-f086-design.md](</E:/agent projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/docs/superpowers/specs/2026-07-31-endpoint-a-only-f086-design.md>)
- Endpoint-A-only 增量 bundle：
  [ABACUS_endpointA_only_f086_4c8143f02_20260731.incremental.bundle](</E:/agent projects/codex/abacus代码检查/packages/ABACUS_endpointA_only_f086_4c8143f02_20260731.incremental.bundle>)
- 下载后的八份输入与输出：
  [mos2_excitation_absorption_20260731](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731>)

## 13. 证据索引

关键本地文件 SHA-256：

| 文件 | SHA-256 |
|---|---|
| `RESULTS_SUMMARY.md` | `38754dabe2363e7ca4afec789452f1d9794359162ffb04961fd8ee12ccbe432a` |
| `analyze_completed_excitation.py` | `27c764a311b6693192fc040b600777ad591d1c7e7e2dae6c5d24f160b3da8cf4` |
| `completed_runs_summary.csv` | `06f784338e7943ade4fddadf73223117330dd279b88a28e8ea26c0c027a9283f` |
| `comparison_metrics.csv` | `7648ad8f013ff3be0ccbd41ba87d29682b804cc3c303160c9d99b45ecb1076df` |
| `absorption_peaks_0p5_25eV.csv` | `f1991efd570b9b5240120209de1d3712ded915db0305820158ce00dfbb0841f6` |
| `absorption_native_dt_convergence.png` | `a0e5171bd3ce480f19f8f18511386e843dd8af63e87c7ddb987311ba18dadef2` |
| `absorption_dt00048_three_versions.png` | `8aed0c99173c3c1d90824a740ab938a50875386617fb2039782a7e4834a98a4f` |
| `current_native_dt_convergence.png` | `3e20b8db0fdda26ae6279462bf01b570b10431fff890989809ca8eb9818f448b` |

完整科学 commit：

- `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`
- `7b99985c083f657d0b98d881084504bb9d59599a`
- `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`
- 科学母版：`f086efed74b382a84c41516667174f94ef84190c`

调度证据：

- 47702、47703、47704：full-band Löwdin，finished。
- 47722、47723、47724、47725：原生 dt 序列，finished。
- 47727：Endpoint-S，finished。
- 47736：`COMPLETED 0:0`，耗时 `01:38:22`。
- 47737：`COMPLETED 0:0`，耗时 `00:51:59`。

## 14. 自检

- 未把 B-20260727 已覆盖的 Endpoint-S/Löwdin 根因重新标为新增；新增的是它们在激发态吸收谱上的独立复现。
- 未把 Endpoint-A-only 的“任务完成”误写成“频谱改善完成验证”。
- 所有精确数值均来自已有 CSV、结果总结、Git、RT Studio 状态或只读 `sacct/sha256sum/wc`。
- 科学 commit 均使用完整 SHA；文件名中的短 SHA 只作为既有名称保留。
- 原生运行二进制与完整 Git commit 的绑定缺失，已明确写为“未核实”。
- Endpoint-A-only 两个后期任务此前未进入主结果总结，已作为遗漏的后期证据补入。
- 未生成新的图、表、脚本或科学分析结果。
