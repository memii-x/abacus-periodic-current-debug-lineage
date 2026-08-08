---
thread_id: 019fac00-86d0-76d3-a6d7-f6bcac28ac19
title: "电流调试 (2)"
source_turn_id: 019fd0f0-bc8a-77b3-9122-173f0f5615c3
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`电流调试 (2)`
- 来源任务 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`，这是委托信息中明确给出的，属于 **verified**。
- 历史基线：`B-20260727`，截至 2026-07-27 已覆盖 HSE/sHG 密度逆相位、legacy 中点 S、Endpoint-S、full-band Löwdin、平台 shift、时间步、\(J\) 与 \(dP/dt\) 及版本谱系。
- 分叉点：从“全带 Löwdin 已显著降低近基态平台电流，但需要验证大步长、长时间、激发体系、内存与占据子空间物理边界”开始，属于 **inferred**。
- 可核实的父任务 ID：未核实。

---

## 2. NEW：新增事实

1. **大时间步验证确认 Löwdin 是主要改善来源。**

   MoS₂ 约 25 fs、\(dt=0.05/0.08\) fs：

   - 无 Löwdin 的平台 shift/峰值分别为 `0.8126`、`0.6977`；
   - legacy+Löwdin 分别为 `0.002239`、`0.007217`；
   - Endpoint-A+Löwdin 分别为 `0.002223`、`0.007181`。
   - \(J\)–\(dP/dt\) 相关系数从无 Löwdin 的 `0.7896/0.5443` 提高到约 `0.99994/0.99983`。

   因此 Endpoint-A 不是这组大步长稳定性的主因；严格正交约束才是。

2. **介电平台窗口稳定性同步改善。**

   多窗口拟合的相对峰谷波动：

   - 无 Löwdin：约 \(5.85\times10^{-4}\) 至 \(6.96\times10^{-4}\)；
   - 两个 Löwdin 版本：约 \(1.82\times10^{-4}\) 至 \(2.01\times10^{-4}\)。

3. **增加 `td_lowdin_verify_freq`，默认值 100。**

   初始 SCF 强制完整验证；RT 阶段每 \(N\) 个电子步验证一次。未验证行显式写：

   \[
   \texttt{full\_post\_verified}=0,\qquad
   \texttt{post\_*}=\mathrm{NaN},
   \]

   避免把“未计算”误记成零，同时保留非有限值、特征分解失败和正定性保护。

4. **旧 root-gather Löwdin 长时间运行出现强内存增长证据，但根因没有被唯一坐实。**

   125 Job `47700` 在约 8735 步被 32 个 rank 的 `SIGKILL 9` 终止，`MaxRSS≈252815024 KiB`，接近申请的 251 GiB。

   - 输出文件只有约 3.1 MB 的 Löwdin 诊断和约 638 KB 电流，不支持“文本输出本身耗尽内存”；
   - 未启用 `out_mat_hs`，也未出现 PR #7676 对应的 “Too many communicators”；
   - 高频 `Cpxgemr2d` root gather/rebroadcast 是强候选，但当时只能定为“高度可疑、未唯一证明”。

5. **全分布式 Löwdin 消除了 world-root/BLACS-root 假设。**

   \(M=C^\dagger SC\)、特征分解、\(M^{-1/2}\) 与右乘均留在 `desc_Eij` 的二维分布中，使用 `PZHEEVD` 和 `pv->comm()`；不再调用 root `zheev` 或 `Cpxgemr2d`。

6. **激发态吸收谱表现出明显的物理区间依赖。**

   MoS₂ 脉冲激发、\(dt=0.0048\) fs：

   - Endpoint-S 与 native 的最大电流差/峰值约 `2.28e-11`；
   - 吸收谱差/峰值约 `6.01e-12`；
   - Löwdin 对应约 `1.02e-10`、`1.14e-10`。

   即近基态 ramp 中决定性改善的平台正交修复，在这一激发吸收谱上没有可见破坏，也没有显著改变谱。

7. **25 fs 吸收谱的能量分辨率约为**

   \[
   \Delta E\simeq \frac{h}{T}\simeq 0.165\ \mathrm{eV}.
   \]

   时间步收敛结果支持 \(dt=0.0024\) fs 用于定量、\(0.0048\) fs 用于经济型半定量；\(0.0096\) fs 及以上不适合严格定量。

8. **HHG 对正交方案比线性吸收谱更敏感。**

   相对于 full-band Löwdin，legacy 电流 RMS 差约 `4.20%–4.33%`，Endpoint-S 约 `2.00%–3.33%`。三、五次谐波带权重可变化约 10%–46%，但七、九次谐波通常更接近。结论只能是“主结构大致稳定，强度权重有可见敏感性”。

9. **AlP 单台阶表明剩余电流不呈简单的单调 \(dt\) 外推。**

   45–50 fs 平台平均电流：

   - \(dt=0.01\)：\(3.08\times10^{-10}\)
   - \(dt=0.02\)：\(3.71\times10^{-10}\)
   - \(dt=0.04\)：\(6.46\times10^{-10}\)
   - \(dt=0.08\)：\(1.84\times10^{-9}\)

   不同平台窗口甚至可能改变符号，因此不能仅凭单窗口把剩余量解释为确定的 \(O(dt)\) 截距。

10. **实现了“初始占据子空间传播”。**

    活跃带数由初始 SCF 占据权重确定；之后固定列集合。激发体现为这些 KS 态在 AO 空间中的变化，而不是实时重新选择最低能带。未占据列仍保留但不参与传播和 Löwdin。

11. **精确 sHG 中点传播首次实现后暴露出新的时间层接线错误。**

    初版用 \(S_{n+1/2}\) 对终点状态 \(C_{n+1}\) 做 Löwdin：

    \[
    C_{n+1}^{\dagger}S_{n+1/2}C_{n+1}=I,
    \]

    导致 AlP 的 \(J\)–\(dP/dt\) 相关系数降至 `0.116`，平台残差/峰值约 `-1.067`。

    修复为传播后重新折叠端点 \(H_{n+1},S_{n+1}\)：

    \[
    C_{n+1}^{\dagger}S_{n+1}C_{n+1}=I,
    \]

    相关系数恢复为 `0.99746`，平台残差/峰值恢复到 `-0.03576`，与原生 full-band 路线相当。

---

## 3. REPLICATION：独立重复验证

- 分布式 Löwdin 与旧 root Löwdin 在 AlP、\(dt=0.02\) fs 上：

  - 相对 RMS 电流差：`7.3175e-05`
  - 峰值比：`0.9999958`
  - 极化差恰为一个 Berry 极化量子，说明物理解支一致。

- MoS₂ 大步长中 legacy+Löwdin 与 Endpoint-A+Löwdin 在同一 \(dt\) 下接近：

  - \(dt=0.05\)：电流 RMS 差/峰值 `0.003663`
  - \(dt=0.08\)：`0.005887`

- 分布式 Löwdin 的本地内存短测没有复现旧 root 路线的线性增长；首次 verify 可能形成 allocator high-water mark，但之后没有相同幅度的周期性抬升。

- beta7 HSE/sHG 三步 smoke 完成 14 次 EXX 调用，无 NaN，证明分布式 Löwdin 与 HSE 密度相位补丁至少在功能路径上可共存。

- Endpoint-H/S 修复后的 AlP 正式结果重新得到与原生 full-band 路线一致的 \(J\)–\(dP/dt\) 行为，独立重复了“端点状态必须配端点度量”的判断。

---

## 4. VARIANT：新版本、参数或体系变体

- 时间步：MoS₂ `0.05/0.08 fs`；吸收谱 `0.0024/0.0048/0.0096/0.0192 fs`；AlP `0.01/0.02/0.04/0.08 fs`。
- 时间长度：25、50、63、80、220、271 fs。
- 体系：MoS₂ 近基态 ramp、MoS₂ 脉冲吸收、MoS₂ HHG、AlP 单/多台阶、AlAs 长时间平台。
- 正交方案：无修复、逐带 Endpoint-S、全带 root Löwdin、全带分布式 Löwdin、初始占据子空间分布式 Löwdin。
- 传播时间层：legacy、Endpoint-A、精确 sHG 中点传播、中点传播+端点 H/S。
- 观测时间层：实验性 current1 中点相位版本，但最终未纳入正式端点 H/S 路线。
- 带数：42 带与 32 固定占据带代理。该比较同时改变了传播子空间，不能解释成纯 `nbands` 收敛。
- 服务器：WSL、125、107；107 的全部正式长时任务是否最终提交未核实。

---

## 5. CORRECTION/CONTRADICTION：对基线的修正或冲突

1. **不是所有大步长任务都应跑 2500 步。**
   最初按固定步数配置会改变物理时间；后来修正为约 25 fs，即 \(dt=0.05\) 用 500 步、\(dt=0.08\) 用 313 步。

2. **Endpoint-A 没有显示出预期的明显大步长稳定性优势。**
   两个 Löwdin 传播版本非常接近，主要改善来自正交约束。

3. **“全带 Löwdin 的变化只是无害误差修复”仍不能直接推广到所有非线性物理量。**
   线性吸收几乎不变，但 HHG 权重出现百分之十量级敏感性；因此后来实施 occupied-only 路线是必要的物理边界收紧。

4. **旧长时失败不能归因于额外文本输出。**
   输出规模太小；`out_mat_hs` communicator 泄漏路径未激活。PR #7676 修复的是另一条临时 BLACS 网格泄漏路径。

5. **也不能把 `Cpxgemr2d` 泄漏表述为已证明。**
   调用次数与增长量级相容，分布式版本又消除了失败路径并表现稳定，但缺少旧版本逐调用泄漏的直接分配栈证据。

6. **精确中点传播的第一版并不正确。**
   问题不是“中点传播思想失败”，而是终点 \(C_{n+1}\) 错配了 \(S_{n+1/2}\)。端点 H/S 修复后恢复正常。

7. **current1 中点相位实验被后期判断否定。**
   端点状态直接配中点相位并不构成严格中点 observable；正式 endpoint-H/S 路线明确不合并 `71b6606...`。

8. **RT Studio runtime 元数据不总能代表实际执行二进制。**
   部分 Run 元数据仍显示旧 `f097` runtime，而提交脚本实际绑定 `7b99985...`。科学 provenance 必须以提交脚本、Slurm 记录和二进制 SHA 为准。

---

## 6. 实际运行表

| 目的 | 唯一改变变量/固定条件 | 完整 commit | binary / INPUT SHA-256 | 服务器、Job ID、结果路径 | 主要指标与状态 | 证据 |
|---|---|---|---|---|---|---|
| MoS₂ 大步长三版本 A/B | 方法×\(dt=0.05,0.08\)，约25 fs，其余相同 | 母版 `f086efed74b382a84c41516667174f94ef84190c`；legacy verify `7b99985c083f657d0b98d881084504bb9d59599a`；Endpoint-A verify `28d013be6c9fc552b48fce0a91e6e32e92300403` | 未核实 | 本机 WSL；无调度 Job ID；分析目录见证据索引 | 六组完成；Löwdin shift/peak 降到 0.2%–0.7% | 完整分析数据，运行 provenance 部分缺失 |
| 125 长时 AlP/AlAs/MoS₂ r6 | k 网格、\(dt\)、总物理时间按各体系设计；统一 `scf_thr=1e-8` | `7b99985c083f657d0b98d881084504bb9d59599a` | binary `1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`；各 r6 INPUT 完整 SHA 未核实 | 125：47699–47705；远端 `/public/home/hlx/zya/work/...` | 47699、47701–47704 完成；47700、47705 失败 | 状态完整，部分 INPUT SHA 仅见不完整前缀，故不采用 |
| AlAs 长时失败诊断 | \(dt=0.01\), 220 fs, 32 MPI×2 OMP | 同上 | INPUT 完整 SHA 未核实 | 125 Job `47700`；`/public/home/hlx/zya/work/alas_k888_dt0010_long220_125_r6` | 约8735步，`SIGKILL 9`，MaxRSS≈241.1 GiB | 内存证据强；根因未唯一闭合 |
| MoS₂ native 吸收谱 dt 收敛 | 25 fs，旧结构，k881；只变 dt | `f086efed74b382a84c41516667174f94ef84190c` | INPUT：`4186253034b435d105ab591078fc7915bbc62636dcd7c77d39605c1ec295c68f`、`56b9623bda6e19edb98d8b18c0c8046b7a680dc822b70f456e3fdd8f553add3c`、`0a96894a428c9334b55bb395903eb1b7a022d83f168c4e383d52183b1c548f08`、`b850e4abc950d7d293db559ee3408fd93b390a3084b56178bbaabe9afeb50863`；binary SHA 未核实 | 125 Jobs `47722–47725` | 全部完成；dt 误差随步长显著增大 | 完整 INPUT 与指标，binary SHA 缺失 |
| Endpoint-S/Lowdin 吸收谱回归 | 与 native 同输入；只变正交方案 | Endpoint-S `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`；distributed Lowdin `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | WSL binaries：`944ea485166580181c14c5c73b64a8537729faa0b12fadd2a4db3e18fa1f2716`、`8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`；125 SHA 未核实 | 125；Endpoint-S Jobs `47726–47729`；Lowdin 精确 Job 对应未核实 | 分析中的8组均完成；\(dt=0.0048\) 差异约 \(10^{-10}\) | 科学指标完整，部分 Job 映射不足 |
| Endpoint-A-only 控制 | 只改传播矢势时间层，不做 Löwdin | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | INPUT `b850e4abc950d7d293db559ee3408fd93b390a3084b56178bbaabe9afeb50863`；binary SHA 未核实 | 125 Job `47737` | 完成；正式指标未核实 | 运行完成证据，科学分析缺失 |
| MoS₂ HHG 三方案×两场强 | 63 fs，\(E=0.060/0.016\) V/Å；只变正交方案/场强 | `f20637dcba3b0c0495246e1347169bcd2697f7f0`、`43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`、`1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | binary/INPUT 完整 SHA 未核实 | 125 Jobs `47745–47750`；数据在 `results/hhg_alp_20260801` | 全部完成；电流 RMS 差约2%–4.3%，低阶谐波权重更敏感 | 指标完整，provenance 部分缺失 |
| AlP dt 收敛及旧/新 Löwdin重复 | 50 fs、k888、单台阶；只变 dt 或 root/distributed | distributed `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`；old root `7b99985c083f657d0b98d881084504bb9d59599a` | 完整 INPUT/125 binary SHA 未核实 | 125 Jobs `47766–47770` | 全部完成；old/new 相对 RMS `7.32e-05` | 指标完整，哈希不完整 |
| 32/42 带代理 | 只变固定活跃带数与 dt；50 fs | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | 完整 SHA 未核实 | 125 Jobs `47875–47876`；续算 `47885–47889` | 完成；32/42带差在 dt=.02 时约0.56%，dt=.04时约2.18% | 指标完整；变量并非纯 nbands |
| beta7 HSE/sHG smoke | 2×2×1 k，3步，14次EXX | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | binary `7aa3b9ab277dced8f810798dae0426c39e71e1c0225f1fd45a8f5a2db94caa06`；INPUT `6910783f80ad7707da5f663e1245cf09c06357f80eb1e66420bdbcde2005dbfe` | WSL；无 Job ID；`/home/zya/abacus-runs/mos2-beta7-hse-hybrid-phase-smoke-libxc-20260730` | exit 0，无 NaN | 完整 smoke provenance |
| occupied-only+精确中点初版 | AlP 50 fs，k888，dt=.02；与后续修复输入相同 | `d10ab1b708e649858fde2a345eccbee63783e025` | binary `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783`；INPUT `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | 125 Job `47955`；`/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs` | 完成，但 \(J\)–\(dP/dt\) 严重失配 | 完整 |
| occupied-only+中点传播+端点H/S | 与47955完全同输入/并行 | `da4918481ee7ad1589ebe644eae74318974eff5c` | binary `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`；INPUT同上 | 125 Job `47995`；`/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_dt0020_50fs` | 完成；相关系数恢复至0.99746 | 完整 |
| endpoint-H/S k10 正式扩展 | 只把 k888 改为 k10×10×10 | `da4918481ee7ad1589ebe644eae74318974eff5c` | INPUT `a70911...` 仅有短前缀，故完整 SHA 未核实 | 125 Job `48050` | 截至证据截止时运行中 | 未完成 |

取消的 r5 Jobs `47684–47690` 和 MPI/OpenMP benchmark `47691–47698` 没有形成科学结果，不应并入结论。

---

## 7. 代码版本

| 分支 | 完整 commit | 父版本/作用 | 测试与正式状态 |
|---|---|---|---|
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` | legacy+full-band Löwdin；增加验证抽样 | 本地 origin ref 可核对；正式用于125长时任务 |
| `codex/current1-lowdin-verify-frequency-f086-20260728` | `28d013be6c9fc552b48fce0a91e6e32e92300403` | Endpoint-A+Löwdin；同样增加抽样 | origin ref 可核对；用于WSL大步长 |
| `codex/current1-legacy-distributed-lowdin-f086-20260730` | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | 把 root gather Löwdin 改为全分布式 | 单测、serial/distributed 对照、RSS短测通过；provenance 记录2026-07-31远端核对 |
| `codex/beta7-current1-distributed-lowdin-hfx-20260730` | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | beta7 + current1 + 分布式 Löwdin + erf/Berry/HSE相位 | HSE smoke、内存短测通过；远端核对记录存在 |
| `codex/current1-endpoint-a-only-f086-20260731` | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | 只改 Endpoint-A，不正交化 | 有完成任务；远端核对与正式指标未核实 |
| `codex/beta7-occupied-propagation-midphase-20260804` | `d10ab1b708e649858fde2a345eccbee63783e025` | 初始占据子空间 + 精确中点相位 | 推送和远端 SHA 已在 provenance 核对；正式47955暴露端点S错误 |
| `codex/beta7-current1-midpoint-observable-ab-20260804` | `71b6606ab466c5ddf7f5c20badca85321d6f6fd9` | 实验性把 current1 相位换成中点 | 后期明确不合并；是否推送远端未核实；未正式采用 |
| `codex/beta7-occupied-midphase-endpoint-hs-20260804` | `da4918481ee7ad1589ebe644eae74318974eff5c` | 中点传播后重新折叠端点 H/S | 11/11 单测、零场/开场短测、RSS、125正式任务通过；远端精确 SHA 已核对 |

关键代码位置：

- 验证频率：`source/source_io/module_parameter/read_input_item_tddft.cpp`
- 分布式 Löwdin：`source/source_lcao/module_rt/norm_psi.cpp`
- 活跃占据带：`source/source_lcao/module_rt/evolve_elec.cpp`
- 传播及端点折叠：`source/source_lcao/module_rt/evolve_psi.cpp/.h`
- current1 时间层实验：`source/source_io/module_current/td_current_io.cpp`

---

## 8. 提出过的方案

| 方案 | 状态 | 停止原因 / 重启条件 |
|---|---|---|
| `td_lowdin_verify_freq=100` | **completed** | 已实现并用于正式版本 |
| 六组 MoS₂ 大步长测试 | **completed** | 已证明 Löwdin 主导改善 |
| 固定2500步的大步长测试 | **abandoned/corrected** | 物理时间不一致；改成固定约25 fs |
| 107/125/235测速后分配长时任务 | **attempted/partial** | 125较快；107认证和RT Studio接线曾阻塞 |
| 旧 root Löwdin 长时内存定位 | **attempted** | 有OOM级证据，但缺少分配栈；由分布式实现规避 |
| 回移官方 PR #7676 | **rejected for this failure** | `out_mat_hs` 路径未激活；不是当前47700的直接解释 |
| 关闭测试输出验证泄漏 | **deferred** | 现有输出规模已基本排除文本输出本身；若要闭环可做同二进制输出开/关 RSS A/B |
| 全分布式 Löwdin | **completed** | 数值等价、内存短测稳定 |
| 32固定占据带代理 | **completed but limited** | 同时改变子空间定义，不是纯带数测试 |
| 真正初始占据子空间传播 | **completed** | 已进入 beta7 路线 |
| 激发后动态重选占据带 | **rejected** | 会造成不连续换轨；固定初始占据子空间更符合封闭绝热/弱激发传播 |
| 精确 sHG 中点传播初版 | **completed then superseded** | 端点状态错配中点 S |
| current1 中点相位 | **attempted then rejected** | 缺少一致中点状态，端点 \(C\)+中点相位不严格 |
| 中点传播+端点 H/S | **completed** | 47995正式验证恢复正确行为 |
| CFM4/更高阶传播器 | **deferred** | 先闭合中点与端点度量接线；重启条件是当前路线跨体系稳定 |
| occupied-only HHG | **planned/deferred** | 现有HHG仍是全带/逐带对照；需新正式任务 |
| 107剩余长时任务 | **未核实** | 是否最终取得 scheduler Job ID 未有完整证据 |

---

## 9. 新知识

1. 全带/占据子空间 Löwdin 的核心仍是

   \[
   M=C^\dagger SC,\qquad C'=CM^{-1/2},
   \]

   但 \(C\) 的列集合决定物理含义；占据子空间版本只在初始占据列内构造 \(M\)。

2. 固定初始占据列不等于禁止激发。每条被传播的 KS 态仍可在 AO 基组中连续变化；禁止的是把某一时刻的瞬时最低本征态重新当作“占据态”。

3. sHG 中点传播必须同时处理中点慢变量和快相位：

   \[
   H_{n+1/2}=
   \mathrm{Fold}\!\left[\frac{H_R(t_n)+H_R(t_{n+1})}{2},
   A_{n+1/2}\right],
   \]

   \(S_{n+1/2}\) 同理。直接平均已经折叠的端点矩阵不等价于精确中点相位。

4. 传播器使用中点 \(H,S\)，不代表所有后处理量也使用中点。终点态必须配：

   \[
   S_{n+1},\ H_{n+1},\ A_{n+1}.
   \]

5. 对近基态微弱 ramp，电流是两个大项抵消后的微小量，因此对正交误差特别敏感；极化本身可能看起来稳定，但 \(J=dP/dt\) 会放大时间层和度量不一致。

6. 线性吸收谱对本次正交修复不敏感，不代表 HHG 也不敏感；高阶频域权重能放大小的相位/轨道变化。

7. Berry 极化对照必须允许极化量子分支差；旧/新 Löwdin 的一个整数量子差不能直接判为物理不一致。

8. MPI/ScaLAPACK 工程上不能假设 `BLACS(0,0)==MPI_COMM_WORLD rank 0`。控制流、错误归并、广播和输出必须以实际 BLACS/池 communicator 为准。

9. RT Studio 的 runtime 显示只是元数据；正式审计必须检查最终提交脚本实际调用的绝对二进制路径。

---

## 10. 结论演化

初始判断：

> 全带 Löwdin 已消除绝大多数近基态平台 shift，下一步主要看时间步稳定性和是否引入新的物理误差。

证据推进：

1. 大步长六组确认：无 Löwdin 快速失稳，两个 Löwdin 版本均稳定，Endpoint-A 增益很小。
2. 吸收谱确认：正交化没有破坏线性激发响应。
3. HHG 表明：非线性强度仍对正交方案有百分之几到数十个百分点的敏感性。
4. 旧 root Löwdin 长时任务被高 RSS 杀死，促成全分布式实现。
5. 32带代理和物理讨论促成真正的固定初始占据子空间传播。
6. 精确中点传播初版出现灾难性 \(J\)–\(dP/dt\) 失配。
7. 端点 H/S 重折叠恢复一致性，定位为明确的时间层/度量接线错误。

结束时判断：

> Löwdin 正交约束对近基态周期电流是实质性修复；全分布式实现解决了旧 root 路线的扩展性和 communicator 假设问题。物理上更稳妥的长期路线是“固定初始占据子空间 + 精确中点传播 + 端点 H/S/observable”。但 occupied-only HHG、更多材料长时验证和 k 点收敛尚未完成，不能宣称最终闭环。

---

## 11. 失败、负结果、未完成事项

- Job `47700`、`47705` 失败；47705 的具体失败原因未核实。
- 旧 root Löwdin 的内存增长没有直接分配栈证据。
- AlP 多窗口剩余电流仍有符号和窗口依赖，不能提取稳健的零步长物理残余。
- HHG 尚未用真正 occupied-only 版本复算。
- 32/42 带比较混合了带数和占据方案两个变量。
- Endpoint-A-only 的正式科学指标未整理。
- current1 中点 observable 没有构造严格中点状态，因此已退出正式路线。
- k10×10×10 Job `48050` 在证据截止时未完成。
- 107 剩余任务是否最终提交、完成未核实。
- RT Studio 的 absorption adaptor 当时只是 placeholder，正式谱由 ABACUS `plot_absorption.py` 后处理。
- 125 多个正式二进制及部分 INPUT 的完整 SHA 未进入本地报告，证据链不完整。

---

## 12. 可复用资产

- 大步长三版本分析：[metrics.json](</E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/metrics.json>)
- 介电窗口拟合：[dielectric_summary.csv](</E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_summary.csv>)
- 吸收谱总结：[RESULTS_SUMMARY.md](</E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/RESULTS_SUMMARY.md>)
- HHG/AlP 综合指标：[metrics.json](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/metrics.json>)
- HHG 频带指标：[hhg_metrics.csv](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/hhg_metrics.csv>)
- \(J\)–\(dP/dt\) 指标：[j_dpdt_metrics.csv](</E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/j_dpdt_metrics.csv>)
- 32/42带分析：[metrics.json](</E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/metrics.json>)
- 中点传播端点修复复核脚本：[analyze_first_step.py](</E:/agent projects/codex/abacus代码检查/tmp/alp_current_validation_20260804/analyze_first_step.py>)
- occupied-midpoint 本地验证：[2026-08-04-occupied-midphase-integration-verification.md](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-occupied-midphase-integration-verification.md>)
- 125 occupied-midpoint provenance：[2026-08-04-beta7-occupied-midphase-125-build-alp-run.md](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-occupied-midphase-125-build-alp-run.md>)
- 125 endpoint-H/S provenance：[2026-08-04-beta7-endpoint-hs-125-build-alp-run.md](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-endpoint-hs-125-build-alp-run.md>)
- endpoint-H/S 设计：[2026-08-04-beta7-endpoint-overlap-lowdin-design.md](</E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/superpowers/specs/2026-08-04-beta7-endpoint-overlap-lowdin-design.md>)
- 125 Review Packet：[125_submission_packet_review_20260729.md](</E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/125_submission_packet_review_20260729.md>)

---

## 13. 证据索引

关键完整源码 SHA：

- `f086efed74b382a84c41516667174f94ef84190c`
- `f20637dcba3b0c0495246e1347169bcd2697f7f0`
- `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`
- `7b99985c083f657d0b98d881084504bb9d59599a`
- `28d013be6c9fc552b48fce0a91e6e32e92300403`
- `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`
- `270d5fb9425c78d3e6f477c2f6041f9cf557ceec`
- `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`
- `d10ab1b708e649858fde2a345eccbee63783e025`
- `71b6606ab466c5ddf7f5c20badca85321d6f6fd9`
- `da4918481ee7ad1589ebe644eae74318974eff5c`

关键 Job ID：

- 长时 r6：`47699–47705`
- 吸收谱：`47722–47729`
- Endpoint-A-only：`47737`
- HHG：`47745–47750`
- AlP dt：`47766–47770`
- 32带代理：`47875–47876`
- 续算：`47885–47889`
- occupied-midpoint：`47955`
- endpoint-H/S：`47995`
- k10扩展：`48050`

关键二进制 SHA：

- 125 legacy verify：`1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`
- WSL distributed f086：`8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2`
- WSL Endpoint-S：`944ea485166580181c14c5c73b64a8537729faa0b12fadd2a4db3e18fa1f2716`
- WSL beta7：`7aa3b9ab277dced8f810798dae0426c39e71e1c0225f1fd45a8f5a2db94caa06`
- 125 occupied-midpoint：`a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783`
- 125 endpoint-H/S：`1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`

---

## 14. 自检

- 没有把 B-20260727 已覆盖的 full-band Löwdin 根因与早期平台结果重复标为新增；只引用它们作为后续版本父节点。
- 大步长、吸收谱、HHG、分布式实现、occupied-only 和 endpoint-H/S 属于基线之后的真实增量。
- 没有把计划中的 107 任务、CFM4、occupied-only HHG 或运行中的 `48050` 写成完成。
- 没有用短 commit SHA 代替完整 commit；无法获得完整 SHA 的 binary/INPUT 均写为“未核实”。
- `Cpxgemr2d` 泄漏、PR #7676、额外输出三种解释均按证据强度区分，没有写成已证明根因。
- 已纳入后期修正：固定物理时间、Endpoint-A 非主因、精确中点初版的端点 S 错配、current1 中点 observable 被正式路线拒绝。
- 精确数值均来自现有 CSV/JSON、provenance 文档、已有工具输出或对现有原始文件执行的只读分析脚本。
