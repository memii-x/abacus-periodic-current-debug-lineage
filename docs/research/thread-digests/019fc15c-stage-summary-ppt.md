---
thread_id: 019fc15c-b7fa-79f0-b4dc-23fc98140058
title: "你好,当前我想让你完成一份阶段性总结报告,就是当前这个项目里面,就是纯在不同的对话总结出来的内容,你可以检查一下他们给…"
source_turn_id: 019fe1da-9656-7a80-90e9-289e2661b143
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：阶段总结/PPT任务。
- 委派来源任务：`019fcd88-6701-72e3-91d5-6b9b528feb58`，**verified**。
- 审计方式：只读检查完整对话、已有分析文件、运行记录与最终 PPT；本轮未修改文件、Git、服务器任务或外部状态。
- 历史基线：B-20260727，对应项目根目录的阶段总结、交接文档及 HFX 根因报告，**verified**。
- 可能父任务/分叉点：本任务以 B-20260727 为科学内容底稿，随后吸收 7 月 28 日以后的大步长、多台阶、吸收谱、HHG、AlP 与 32-band proxy 结果，并将其组织成 PPT，**inferred from 文件时间线与内容引用**。
- 最终展示文件：[ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx](E:\agent projects\codex\abacus代码检查\artifacts\presentations\stage-summary-202608\ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx)，21 页，SHA-256：
  `9D73A148CF150FEBA17EAC3C62378D95322FA8196A499238CFEF47C093B8C0DA`。
- 本任务主要是历史证据整合，但确实包含 B-20260727 之后的新运行结果和后处理结果，不只是展示层修改。

## 2. NEW：新增事实

1. **MoS₂ 大步长压力测试形成定量结果**

   在约 25 fs 测试中，无 Löwdin 的平台 shift/峰值达到：

   - `dt=0.05 fs`：0.812615；
   - `dt=0.08 fs`：0.697730。

   加 full-band Löwdin 后分别降至约 0.0022 和 0.0072。跨步长电流 RMS 差异由无 Löwdin 的 0.60569 降至约 0.00428–0.00557。

2. **多台阶/长时间结果补充**

   full-band Löwdin 版本能够保留重复脉冲式电流结构；旧传播或仅改变逐带归一化时间层的版本会随台阶累积明显基线偏移。该结果支持“正交约束对累计矢势场景更重要”，但不证明它已消除所有电流问题。

3. **AlP 单台阶的材料扩展**

   `dt=0.01/0.02/0.04/0.08 fs` 的 distributed full-band Löwdin 任务完成。正交化显著改善旧版本的大漂移，但 `J` 与 `dP/dt` 仍未完全闭合；在采用的窗口/归一化定义下，前三个较小步长的 NRMSE 约为 8%–9%，`dt=0.08 fs` 的误差和步长偏离更明显。

4. **32-band proxy 对比**

   32-band 与 42-band 的电流很接近：

   - `dt=0.02 fs`：相对 RMS 差异约 0.564%；
   - `dt=0.04 fs`：约 2.18%。

   32-band 的跨步长 RMS 约 5.52%，42-band 约 7.08%，但 `J-dP/dt` 残差没有得到明确改善。因此该测试没有找到 AlP 剩余失配的解释。

5. **吸收谱回归测试完成**

   在相同 `dt=0.0048 fs` 下：

   - Endpoint-S 与原生传播的最大相对电流差约 `2.28×10⁻¹¹`，谱差约 `6.01×10⁻¹²`；
   - full-band Löwdin 与原生传播的电流差约 `1.02×10⁻¹⁰`，谱差约 `1.14×10⁻¹⁰`。

   即在该 MoS₂ 弱激发算例中，两项修改没有产生可分辨的吸收谱回归。

6. **吸收谱的时间步结论**

   以 `dt=0.0024 fs` 为参考，0.5–25 eV 范围的最大点态谱差为：

   - `dt=0.0048 fs`：0.152；
   - `dt=0.0096 fs`：0.601；
   - `dt=0.0192 fs`：0.857。

   当前证据支持把 0.0024 fs 作为定量参考，0.0048 fs 作为定性或半定量选项；更大步长不宜用于定量吸收谱。

7. **HHG 后处理完成**

   `dt=0.02 fs`、两种场强、三种方法的 6 个 HHG 任务完成并处理。主要谐波结构总体保留，但部分 H3/H5 权重可出现约 10%–45% 的相对变化。由于没有外部参考真值，不能据此判定哪一种传播方法的 HHG 更“正确”。

8. **正交化性能的初步观察**

   周报记录 full-band Löwdin 约占电子迭代时间的 20%，不含后处理。缺少统一硬件、相同步数和重复测量的原始 timing 表，因此只能作为初步观察。

## 3. REPLICATION：独立重复验证

- **Zinc-blende 跨材料复验**：AlAs、AlP、GaP，`6×6×6`、`dt=0.04 fs`、约 32 fs。修正后的 HSE/sHG 结果均进入相对稳定的平台。这支持相位修正不是仅对 MoS₂ 有效，但由于没有在这些材料上完成同条件旧版/新版 A/B，证据性质是跨材料一致性复验，不是新的根因鉴别实验。
- **速度规范 HSE 变体复验**：MoS₂ 的 DZP `8×8×1`、DZP `10×10×1`、TZDP `8×8×1` 均显示：Pa 的偏离可能不大，但重新投影到 Px 后差异可被放大；TZDP 反而出现更强偏离。它重复提示未正交误差可能污染非场方向分量，但尚不能证明具体机制。
- **Endpoint-S 在 full-band Löwdin 之后的重复比较**：大步长数据中 Endpoint-S+Löwdin 与 legacy+Löwdin 几乎重合，说明一旦施加全带正交，Endpoint-S 对当前电流指标的额外收益很小。
- **弱激发谱回归**：原生、Endpoint-S、full-band Löwdin 在相同时间步下重合至 `10⁻¹⁰` 左右，独立说明正交化没有破坏该弱激发谱结果。

## 4. VARIANT：新版本、参数或体系变体

- 时间步扩展：MoS₂ `dt=0.05/0.08 fs`；吸收谱 `0.0024/0.0048/0.0096/0.0192 fs`；AlP `0.01/0.02/0.04/0.08 fs`。
- 场型扩展：单 ramp、重复多台阶、弱激发吸收谱、HHG。
- 材料扩展：MoS₂ → AlP、AlAs、GaP。
- 基组/K 点扩展：DZP/TZDP，`8×8×1`/`10×10×1`。
- 正交子空间代理：42 bands → `nbands=32`，同时固定占据设置；这不是严格的占据态 Löwdin。
- 工程版本扩展：串行/原始 full-band Löwdin → distributed eigensolve 版本。
- 展示定义变体：HFX 漂移指标明确为 11.00–24.60 fs 窗口净漂移，不是“最终极化值”。

## 5. CORRECTION/CONTRADICTION：对基线的修正或冲突

1. **“占据态正交化”需要更正**

   结束时确认 `nbands=32` 测试混合改变了带数与占据相关设置，不能等同于严格只在占据子空间执行 Löwdin。最终应称为“32-band proxy”。

2. **吸收谱“完全重合”的措辞需要收敛**

   数据上差异约为 `10⁻¹¹–10⁻¹⁰`，可表述为“双精度及并行归约噪声量级内不可分辨”，不宜写成数学意义上的完全相等。

3. **HFX 漂移倍数的定义得到澄清**

   PPT 中约 1974×、36×、705×的改善是指定时间窗内的净漂移比，不是最后一个采样点或总极化幅值之比。

4. **“正交化基本解决电流问题”不能推广到所有体系**

   MoS₂ ramp 和多台阶结果改善很强，但 AlP 仍有约 8%–9% 量级的 `J-dP/dt` 残差与平台缓慢变化。结束时判断应为“解决了主要累计漂移，但可能不是终极答案”。

5. **HHG 多步长证据缺失**

   RT Studio 中定位到的 HHG 项目只有 `dt=0.02 fs`。未找到可用于拆分 PPT 页面的 HHG 多时间步结果，因此没有执行该项 PPT 修改。

## 6. 实际运行表

说明：C/B/I 分别表示完整 commit、binary SHA-256、INPUT SHA-256。“未核实”表示本任务文件中没有找到能把该运行与不可变版本直接绑定的凭据。

| 目的 | 唯一改变变量 | 固定条件 | C / B / I | 服务器、Job ID | 结果路径 | 指标与状态 | 证据完整性 |
|---|---|---|---|---|---|---|---|
| Zinc-blende 跨材料复验 | AlAs/AlP/GaP | HSE/sHG patched，`6³`，`dt=.04 fs`，约 32 fs | C、B、I：未核实 | 125；47475/47476/47477 | `/public/home/hlx/zya/work/zinc_blende_hse_patched/<job>`；本地 `tmp/.../downloads/zinc` | 三者均形成稳定平台；结果文件已下载，调度终态未核实 | 中：有 `p_values_all.txt`，缺 INPUT、日志和运行哈希 |
| MoS₂ 速度规范 HSE | DZP 8×8、DZP 10×10、TZDP 8×8 | `dt=.04 fs`，场幅 `.016` | C、B、I：未核实 | 125；47408/47456/47455 | `tmp/.../downloads/velocity-gauge` | Pa/Px 投影差异与 TZDP 异常已绘图；终态未核实 | 中低 |
| MoS₂ 大步长压力测试 | `dt=.05/.08`；无 Löwdin、legacy+Löwdin、Endpoint-S+Löwdin | 相同约 25 fs ramp 场 | C、B、I、Job ID、服务器：未核实 | 未核实 | [metrics.json](E:\agent projects\codex\abacus代码检查\analysis\mos2_bigdt_25fs_20260728\metrics.json) | 无 Löwdin shift/peak 69.8%–81.3%；Löwdin <0.73%；分析完成 | 中：数值完整，运行 provenance 不完整 |
| 吸收谱原生步长扫描 | `.0024/.0048/.0096/.0192 fs` | MoS₂ `8×8×1`，约 25 fs，脉冲积分时间一致 | C/B：未核实；I：`4186253034b435d105ab591078fc7915bbc62636dcd7c77d39605c1ec295c68f`、`56b9623bda6e19edb98d8b18c0c8046b7a680dc822b70f456e3fdd8f553add3c`、`0a96894a428c9334b55bb395903eb1b7a022d83f168c4e383d52183b1c548f08`、`b850e4abc950d7d293db559ee3408fd93b390a3084b56178bbaabe9afeb50863` | 125；47722–47725 | `analysis/.../download_new/*base_native*` | 4 项均完成并纳入频谱 | 较高，但 native C/B 未绑定 |
| 吸收谱 Endpoint-S | 方法改为 Endpoint-S | 同上；纳入的是 `dt=.0048 fs` | C `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`；B `944ea485166580181c14c5c73b64a8537729faa0b12fadd2a4db3e18fa1f2716`；I `56b9623bda6e19edb98d8b18c0c8046b7a680dc822b70f456e3fdd8f553add3c` | 125；47727；47726/47728/47729 未纳入本次统计 | `analysis/.../download_new/*normS*` | 与原生谱差 `6.01e-12`；完成 | 高（纳入项） |
| 吸收谱 full-band Löwdin | `.0024/.0048/.0096 fs` | 同一 MoS₂ 弱激发设置 | C `7b99985c083f657d0b98d881084504bb9d59599a`；B `1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`；I `1448f3eaf6254c465f096d1c97372eddf9af0d675e9add97b177df3b0a86b756`、`3c58bc9e7229aed4247f3cb9c641383abc29780c56657a6372bd8be7d01265ff`、`ad4ff992ae25d34b0b612d0ddb9001ba7e131655e3a336a0dfeef8117abfff9c` | 125；47702–47704 | `analysis/.../download_old/*_r6` | 3 项完成；`.0048` 与原生谱差 `1.14e-10` | 高 |
| HHG legacy | 场强 `.060/.016 V/Å` | MoS₂，`dt=.02 fs`，约 63 fs | C `f20637dcba3b0c0495246e1347169bcd2697f7f0`；B 未核实；I `.060`: `d708d6eb2d7e2a2230185601e8252c5c10e17ace0e89329bebab65e98a68cb87`；`.016`: `e178bfc4ac88ca9580ca6ca77bfa76524600497206fde499cce36642a9c1d0e0` | 125；47745/47748 | `results/hhg_alp_20260801/backend_cache` | 完成；相对 Lowdin 电流 RMS 约 4.20%/4.33% | 中高，B 未核实 |
| HHG Endpoint-S | 同上，方法改为 Endpoint-S | 同上 | C `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`；B `944ea485166580181c14c5c73b64a8537729faa0b12fadd2a4db3e18fa1f2716`；I `.060`: `0a72403006d675d819ef0ff18f53248970d98bd0f2f31e9cc4b10529d1c78a55`；`.016`: `e178bfc4ac88ca9580ca6ca77bfa76524600497206fde499cce36642a9c1d0e0` | 125；47746/47749 | 同上 | 完成；相对 Lowdin RMS 约 2.00%/3.33% | 高 |
| HHG full-band Löwdin | 同上，方法改为 distributed Löwdin | 同上 | C `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`；B `8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`；I `.060`: `88afdb07d18c08e81bef7834210b2bdcec554a3437512e95e0acd07b02358c2c`；`.016`: `f417d4f6ef3d0e4882b410a13a1169326ca9e3c96551c53d7cb1bbe87401b0f6` | 125；47747/47750 | 同上 | 完成；作为方法比较参考，不是外部真值 | 高 |
| AlP 步长扫描 | `.01/.02/.04/.08 fs` | `8×8×8`，单台阶，50 fs，distributed full-band Löwdin | C `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`；B `8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`；I 依次 `53e3cef5fd865193a144eda2f08f19b50904e4d3e61f3287c53ae209cf194896`、`845847fc06007baa67e8a5ac25765e4651c616f65261d98bd8e41c835d3e784f`、`0a4dc181ee0ab8876e987967a066a0a4f0412cb70388486c149ed32ec2b819f2`、`ea8eb7e75c6e9022113fc135c4417152f27defdaf853195bf500b05699ea65a4` | 125；47769/47768/47767/47766 | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/<job>`；本地 `results/hhg_alp_20260801/alp` | 4 项完成；步长收敛与 J-dP/dt 已分析 | 高 |
| AlP 32-band proxy | 32 bands，`dt=.02/.04 fs`；与 42 bands 比较 | 固定占据设置、相同场和结构 | C `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`；B `8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`；I `.04`: `077447d379175fcfed436af4be3d6287b99dfb7604f46f5066b0821844c95059`；`.02`: `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | 125；47875/47876 | RT Studio 对应 job 结果；本地汇总于 `results/hhg_alp_20260801` | 两项完成；不能视为严格 occupied-only | 高，但算法语义需更正 |

另有 2026-07-29 的 r4 提交包，包含 7 份完整 INPUT hash 和绑定的 `7b99985...` 二进制，但文档停在“批准后再提交”，没有调度 Job ID，因此未作为“实际完成运行”计入上表。

## 7. 代码版本

| 分支 | 完整 commit / 父版本 | 修改 | 测试与使用 | 推送与远端核对 |
|---|---|---|---|---|
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` / `18cd9f3d675471a3f5efe112e354a1b776c6eec6` | legacy propagation + full-band Löwdin，verify frequency=100 | 编译完成；用于 r5/r6 及吸收谱 Lowdin 数据；B=`1af1adf6...` | review packet 明确记录 `git ls-remote` 已核对，verified |
| `codex/current1-legacy-distributed-lowdin-f086-20260730` | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` / `9d50879e110a76fe9c94a6e06e5b40a9fd63ff8e` | distributed full-band Löwdin；1fa 调整测试 fixture 资源 | 用于 AlP、HHG、32-band proxy；B=`8352fab9...`；任务运行成功 | PPT 记录 2026-07-31 已核对远端；原始 `ls-remote` 回执未定位 |
| `codex/current1-endpoint-normalization-native-f086-20260730` | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` / `f20637dcba3b0c0495246e1347169bcd2697f7f0` | 传播后用 endpoint S 做逐带归一化 | 用于吸收谱和 HHG；B=`944ea485...` | PPT 记录已核对；原始回执未核实 |
| `codex/beta7-current1-distributed-lowdin-hfx-20260730` | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` / `a835e5eec81b3a76346af65453e4b64540c3e1ae` | beta7 上集成 distributed Löwdin 与 HFX 输入相位链 | B=`7aa3b9ab...`；本任务结果中是否正式使用未核实 | PPT 记录已核对；原始回执未核实 |

- 各版本当前工作树是否 clean：本任务未执行 Git 状态检查，未核实。
- `1fa1a703...`、`43da3627...`、`270d5fb9...` 的独立单元测试日志未定位；只能确认存在测试源码/fixture 改动及后续正式任务成功运行。
- 本 PPT 任务本身没有产生新的科学源码版本。

## 8. 提出过的方案

| 方案 | 状态 | 停止原因 / 重启条件 |
|---|---|---|
| 将报告做成 PPT 方案 A | **completed** | 经多轮 v1–v7 修改，最终形成 21 页 v7 |
| 改做 HTML | **abandoned** | 用户选择继续优化现有 PPT |
| 用两页解释 HFX/sHG 密度矩阵推导 | **completed** | 已加入正向/反向推导和缺失输入相位位置 |
| 加入正交化算法流程图及迭代位置 | **completed** | 已在 PPT 中展示 |
| 拆分吸收谱和 HHG，并加入两者多步长图 | 吸收谱 **completed**；HHG **blocked/deferred** | 只找到 HHG `dt=.02 fs`；重启条件是注册、下载并处理多步长 HHG 输出 |
| 用 `nbands=32` 验证占据态 Löwdin | **attempted → corrected** | 实际不是严格占据子空间算法；重启条件是实现真正 occupied-subspace 变换，并保持总带数等其他变量不变 |
| 解释 VG 中 Pa 尚可但 Px 偏离较大 | **mentioned/inferred** | 当前仅有“横向误差累积与投影放大”的工作假说；需要正交/非正交同条件 Pa/Px A/B |
| 继续追查 107 上的 HHG 数据 | **blocked/deferred** | 缺少 TOTP，235 未找到相关目录；用户允许未定位即停止 |
| 统一做正交化性能 benchmark | **planned** | 目前只有约 20% 的初步观察；需统一服务器、MPI 规模、步数和重复测量 |
| 将正交化视为最终修复 | **rejected** | AlP 的 J-dP/dt 残差与平台慢变化仍存在 |

## 9. 新知识

### 理论与公式链路

本任务新增的主要价值是把基线中已有的 HFX/sHG 根因整理成更完整的两条推导路径：

\[
\gamma^0(\mathbf r,\mathbf r')
\rightarrow
K_x^0(\mathbf r,\mathbf r')
=-\alpha v_{\rm SR}(\mathbf r-\mathbf r')\gamma^0(\mathbf r,\mathbf r')
\rightarrow
K_{\mu\nu}^{0}(\mathbf R)
\rightarrow
K^{\rm sHG}(\mathbf k).
\]

- 实空间二点核由密度矩阵二点核和短程相互作用直接构造。
- 投影到 AO 后得到周期实空间 Fock block \(K_{\mu\nu}^{0}(\mathbf R)\)。
- sHG 基组含相位变换，输出 Fock block 需要 \(e^{+i\mathbf A\cdot\mathbf R}\)。
- 从 sHG 密度矩阵反向展开回普通 NIO frame，并使用
  \[
  P^{\rm sHG}(\mathbf k)=P^0(\mathbf k+\mathbf A)
  \]
  可得到输入密度在 \(k\to R\) 变换前还需要一个逆相位
  \[
  e^{-i\mathbf A\cdot\Delta}.
  \]
- 程序原实现 `split_m2D_ktoR_k` 只包含 \(e^{-i\mathbf k\cdot\Delta}\)，缺失上述 sHG 输入逆相位。

这是对已有根因的理论解释增强，不是新增代码根因。

### 正交化数学逻辑

传播后的系数矩阵满足的约束不是普通欧氏范数，而是：

\[
C^\dagger S C=I.
\]

若得到临时系数 \(\widetilde C\)，先构造：

\[
M=\widetilde C^\dagger S\widetilde C,
\]

再作 Löwdin 变换：

\[
C=\widetilde C\,M^{-1/2},
\]

于是：

\[
C^\dagger SC
=M^{-1/2}MM^{-1/2}=I.
\]

因此它同时校正对角范数和带间非对角重叠；逐带归一化只能修正对角元，不能消除非对角项的累计误差。

### 分析经验

- 谱的零填充只改善画面平滑度，不提高由总传播时间决定的真实分辨率；25 fs 对应约 0.165 eV。
- 频谱的最大点态差异对峰位小幅移动很敏感，不能直接解释为整体谱权重误差。
- 判断残余电流不能只看最后一个采样点，应使用末段均值、RMS 和完整时间窗。
- Pa 到 Px 的坐标投影可能放大原本较小的分量误差或破坏分量间抵消，因此 Px 明显偏离不必然说明 Pa 的总幅度同样严重。

## 10. 结论演化

1. **初始判断**：平台期电流 shift 随步长减小而改善，怀疑传播归一化使用了错误时间层。
2. **证据**：修正 endpoint S 后漂移改善，但旧版严重算例仍有明显残差。
3. **进一步发现**：ramp 场下 \(C^\dagger SC\) 的非对角项持续累积；逐带归一化无法处理该误差。
4. **阶段判断**：加入 full-band Löwdin 后，MoS₂ ramp、大步长和多台阶中的主要漂移基本消失，且步长敏感性显著降低。
5. **扩展证据**：弱激发吸收谱没有可分辨回归，HHG 主体结构总体稳定，AlP 的严重漂移也得到明显改善。
6. **反例/限制**：AlP 的 `J-dP/dt` 仍未完全闭合；32-band proxy 没有解决残差；HHG 缺少多步长和外部真值；VG/TZDP 仍有异常。
7. **结束时判断**：full-band Löwdin 很可能修复了一个重要的累计正交误差源，并显著改善长时间电流稳定性；现有证据不足以把它视为全部电流问题的最终答案。

## 11. 失败、负结果、未完成事项

- 只修复归一化时间层，对老版本漂移严重的算例效果有限。
- Endpoint-S 在 full-band Löwdin 已启用后没有显示额外的可见收益。
- AlP 正交化版本仍存在平台缓慢下降后回升及 `J-dP/dt` 残差。
- 32-band proxy 与 42-band 很接近，但没有解释或消除剩余失配。
- TZDP 速度规范结果反而比 DZP 更偏离，原因未核实。
- HHG 只有一个时间步；没有完成时间步收敛判断。
- HHG 没有外部正确参考，不能对三种方法作正确性排序。
- `.016` 场强 Lowdin 的 `J-dP/dt` NRMSE 在两个输出表中存在约 0.0169 与 0.0322 的定义/归一化差异，需统一指标后再引用。
- RT Studio 的 `abacus_absorption` adaptor 当时仍是 placeholder dry-run，吸收谱改用 ABACUS 自带脚本处理。
- 107 数据检索被 TOTP 阻塞；235 未定位到目标 HHG/MoS₂ 多步长目录。
- no-field conservation、时间反演、GPU/spin/HSE 更广泛回归和严格 occupied-subspace Löwdin 均未完成。

## 12. 可复用资产

- 最终 PPT：[ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx](E:\agent projects\codex\abacus代码检查\artifacts\presentations\stage-summary-202608\ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx)
- PPT 生成脚本：[build_v4.mjs](E:\agent projects\codex\abacus代码检查\tmp\stage-summary-ppt-20260802-revision3\build_v4.mjs)
- 大步长定量结果：[metrics.json](E:\agent projects\codex\abacus代码检查\analysis\mos2_bigdt_25fs_20260728\metrics.json)
- 正式提交前 review packet：[125_submission_packet_review_20260729.md](E:\agent projects\codex\abacus代码检查\analysis\rt_longtime_review_sources\125_submission_packet_review_20260729.md)
- 吸收谱总结：[RESULTS_SUMMARY.md](E:\agent projects\codex\abacus代码检查\analysis\mos2_excitation_absorption_20260731\RESULTS_SUMMARY.md)
- 吸收谱复现脚本：[analyze_completed_excitation.py](E:\agent projects\codex\abacus代码检查\analysis\mos2_excitation_absorption_20260731\analyze_completed_excitation.py)
- 吸收谱下载脚本：`analysis\mos2_excitation_absorption_20260731\download_new.sh`、`download_old.sh`
- HHG/AlP 后处理脚本：[analyze_backend_cache.py](E:\agent projects\codex\abacus代码检查\results\hhg_alp_20260801\analyze_backend_cache.py)
- HHG 指标：[hhg_metrics.csv](E:\agent projects\codex\abacus代码检查\results\hhg_alp_20260801\hhg_metrics.csv)
- J–dP/dt 指标：[j_dpdt_metrics.csv](E:\agent projects\codex\abacus代码检查\results\hhg_alp_20260801\j_dpdt_metrics.csv)
- AlP 窗口指标：[alp_window_metrics.csv](E:\agent projects\codex\abacus代码检查\results\hhg_alp_20260801\alp_window_metrics.csv)
- Zinc/VG 下载与绘图资产：`tmp\stage-summary-ppt-20260802-revision1\downloads`、`figures-revised`、`make_revised_figures.py`
- PPT 逐页渲染与结构检查文件：`tmp\stage-summary-ppt-20260802-revision3\render_v7` 及对应 inspect NDJSON。

## 13. 证据索引

| 证据 | 路径或标识 | SHA / Job |
|---|---|---|
| 最终 PPT | `E:\agent projects\codex\abacus代码检查\artifacts\presentations\stage-summary-202608\ABACUS_RT-TDDFT_调试阶段总结_20260803_v7.pptx` | `9D73A148CF150FEBA17EAC3C62378D95322FA8196A499238CFEF47C093B8C0DA` |
| PPT 生成脚本 | `tmp\stage-summary-ppt-20260802-revision3\build_v4.mjs` | `8155153AD435A00FAB832C0CAEA21C3F660D0209283164C8718E17DBE16465CC` |
| 大步长指标 | `analysis\mos2_bigdt_25fs_20260728\metrics.json` | `FE824547ED7B8618E064E92DA5501DA18B0C6ADE289BE6E8D31E818B0EFB49D2` |
| r4 review packet | `analysis\rt_longtime_review_sources\125_submission_packet_review_20260729.md` | `F4542AD35A5AC8146759F5927DA2F7727BC7E95745E06AE930F166BE8C5B9F32` |
| 吸收谱总结 | `analysis\mos2_excitation_absorption_20260731\RESULTS_SUMMARY.md` | `38754DABE2363E7CA4AFEC789452F1D9794359162FFB04961FD8EE12CCBE432A` |
| HHG/AlP 总指标 | `results\hhg_alp_20260801\metrics.json` | `1C3A477C56848A3542F4E8410694C68C2369C031AABDBE47B44D3B0EA46A43D4` |
| HHG 指标表 | `results\hhg_alp_20260801\hhg_metrics.csv` | `5CD72549CEA652E9136F7D985182E65E9CF6CD683A83088C4D30FBB0C434C35F` |
| J–dP/dt 表 | `results\hhg_alp_20260801\j_dpdt_metrics.csv` | `2ACB046FA5B65B43B10BF0771F0232CD5F8DB0C83E5313F7FC2579C3989A1171` |
| AlP 窗口表 | `results\hhg_alp_20260801\alp_window_metrics.csv` | `653E9678EBBA4D6B5C9BCA53EDDFD55B6DDFA6E3292A58ECFDED2A8A2A2C938D` |
| Zinc jobs | 125 | 47475、47476、47477 |
| VG jobs | 125 | 47408、47455、47456 |
| 吸收谱 jobs | 125 | 47702–47704、47722–47729 |
| HHG 完成 jobs | 125 | 47745–47750 |
| HHG 取消的前一批 | 125 | 47739–47744 |
| AlP dt sweep | 125 | 47766–47769 |
| AlP 32-band proxy | 125 | 47875、47876 |

## 14. 自检

- 已将 legacy 中点 S、Endpoint-S、B-20260727 以前的 full-band Löwdin、HFX/sHG 原始 A/B、截至 7 月 27 日的平台 shift 与源码地图视为继承内容，没有重新标为 NEW。
- Zinc/VG 是早先提交、后期下载或重新汇总的证据，已归入 REPLICATION/VARIANT，没有伪装成新启动的运行。
- r4 review packet 仅是已批准前的提交准备，没有 Job ID，未误写成完成任务。
- HHG 多步长与严格 occupied-subspace Löwdin 均未误写为完成。
- `nbands=32` 的后期语义修正已纳入，没有继续称为严格“占据态正交化”。
- 精确数值均对应本地 metrics/CSV/summary；无来源的运行 commit、binary 或 INPUT 均写为“未核实”。
- 代码身份均使用完整 40 位 commit；任务名和二进制文件名中的短 SHA 未被当作正式版本凭据。
- 已保留 HHG `.016` NRMSE 的指标定义冲突，没有选择性采用其中一个数值。
- 本轮未修改任何文件、Git、服务器任务或外部状态。
