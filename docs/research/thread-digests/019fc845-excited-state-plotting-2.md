---
thread_id: 019fc845-f3b9-7a60-82fa-ddbbe6a7a14f
title: "激发态绘图 (2)"
source_turn_id: 019fe1dd-315c-71f1-b4db-8b93a49a153d
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 来源任务 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`，verified。
- 当前任务性质：只读历史增量提取，verified。
- 分叉点：以 B-20260727 为历史基线，增量主要覆盖 2026-07-28 至 2026-08-05；少量 2026-07-27 当日晚间 Endpoint-A 结果可能晚于基线文档截点，inferred。
- 已检查：
  - 当前完整对话；
  - Git 提交与分支；
  - RT Studio 本地 run registry；
  - `analysis/`、`results/`；
  - 2026-07-31、2026-08-04 provenance；
  - WSL 本地任务元数据。
- 未实时连接 107、125、235；服务器当前文件状态未核实。

## 2. NEW

1. 新增 `td_lowdin_verify_freq`：

   - `0`：初始 SCF 验证，RT 阶段跳过完整 post 检查；
   - `1`：逐电子步验证；
   - `N`：每 N 个电子步验证；
   - 默认值定为 `100`。
   - 未验证步的 `full_post_verified=0`，post 指标写 `nan`，不是零误差。
   - Löwdin 本身仍逐次执行；仅省略昂贵的 \(C'^\dagger SC'\) 完整复核。

2. full-band Löwdin 分布式化：

   - \(M=C^\dagger SC\)、特征分解得到 \(X=M^{-1/2}\)、右乘 \(C'=CX\) 均接入分布式矩阵布局；
   - 不再把完整小矩阵集中到 rank 0 后再广播；
   - 保持 k-point/pool 划分，每个 k 点在所属通信域内独立处理；
   - 256 次 helper 重复测试、ASan/LSan、短 RT RSS 检查未支持“新增代码存在逐步线性内存泄漏”的怀疑。

3. beta7 综合版本：

   - 上游 beta7 原生传播时间层；
   - current1 物理算符分项；
   - 分布式 full-band Löwdin；
   - erf/logistic 电场；
   - RT Berry 三方向；
   - HSE/sHG 输入密度负相位修复；
   - 未移植 Endpoint-A，也未移植历史 `hybrid_alpha==0` 容错。

4. 吸收谱、HHG、AlP 单台阶和大步长压力测试成为新的验证层。

5. 新的 occupied-subspace 方向：

   - 初始 SCF 后确定活动占据带前缀，包含分数占据；
   - 仅传播、正交化活动子空间；
   - 空带列冻结，不再把全带 Löwdin 当作最终物理方案。

6. 新的 sHG 精确中点相位构造：

\[
\bar H_{R,m}\approx\frac{\bar H_{R,n}+\bar H_{R,n+1}}{2},
\qquad
H_{k,m}=\sum_R e^{i[k+A(t_m)]\cdot R}\bar H_{R,m}.
\]

   即先平均去掉快变相位后的实空间慢变量，再用精确 \(A(t_m)\) 恢复中点相位。

7. 后续又发现：中点 \(H/S\) 只应服务传播；传播得到的端点状态 \(C_{n+1}\) 做 Löwdin、电流、能带等端点物理量时，必须重新折叠端点 \(H_{n+1}/S_{n+1}\)。

## 3. REPLICATION

- WSL MoS₂ 大步长六向比较复现了 full-band Löwdin 对 ramp 后电流漂移的强抑制：
  - `dt=0.05 fs`：shift/peak 从母版 `0.8126` 降至 `0.002239`；
  - `dt=0.08 fs`：从 `0.6977` 降至 `0.007217`。
- 分布式 Löwdin 与旧集中式 Löwdin 的 AlP `dt=0.02 fs` 结果接近：
  - 电流相对 RMS 差 `7.32e-5`；
  - 峰值比 `0.9999958`；
  - 极化最大差等于约一个 Berry 分支量化步。
- beta7 HSE/sHG smoke：
  - EXX 初始化与 3 个传播步完成；
  - NaN/Inf 为零；
  - 只证明功能接通，不构成新的 HSE 科学结论。
- 精确中点相位集成本地 MoS₂ 短测：
  - 121 步、4 MPI × 3 OpenMP；
  - exit 0；
  - RSS 约 1.10–1.11 GiB，无线性增长；
  - 活动带数约 13–14/23。

## 4. VARIANT

- MoS₂ ramp 大步长：母版、legacy+Löwdin、Endpoint-A+Löwdin，`dt=0.05/0.08 fs`。
- MoS₂ 吸收谱：
  - 原生传播：`dt=0.0024/0.0048/0.0096/0.0192 fs`；
  - Endpoint-S：同系列任务均完成；
  - Endpoint-A-only：`dt=0.0096/0.0192 fs`；
  - 原分析中所谓 full-band Löwdin 组存在版本标注错误，见第 5 节。
- MoS₂ HHG：legacy、Endpoint-S、分布式 full-band Löwdin；场强 `0.016/0.060 V/Å`。
- AlP 单台阶：分布式 Löwdin `dt=0.01/0.02/0.04/0.08 fs`。
- AlP 32 带 fixed-occ 对照：`dt=0.02/0.04 fs`，只是减少 `nbands` 的代理实验，不是真正 occupied-only 传播。
- beta7 occupied-midphase：
  - 中点相位但端点 Löwdin 尚未修正；
  - 端点 H/S 修正版；
  - 后者另有 k=10×10×10 变体。

## 5. CORRECTION/CONTRADICTION

1. **吸收谱“full-band Löwdin 与原生重合”结论无效。**

   `mos2_k881_dt00024/48/96_abs25_125_r6` 实际绑定的是：

   ```text
   /public/home/hlx/zya/abacus_version_manage/abacus-develop-0520/abacus-develop/bin/abacus_std_para
   ```

   runtime 为 `slurm_125_abacus_std_para_f09748a`，不是 Löwdin 二进制。它与 native 的 \(10^{-10}\) 量级差异，本质上是近似相同算法的复现，不能证明 full-band Löwdin 对激发态吸收谱无影响。

   Endpoint-S 与 native 在 `dt=0.0048 fs` 的近机器精度重合仍是有效结果。

2. 125 的 `*_r5` 七任务确实指向 `7b99985c...` Löwdin 二进制，但全部后来取消。后续 `*_r6` 切换成母版 `abacus_std_para`，且部分任务完成、部分因 exit 127 失败。因此最初“七个 Löwdin 长时任务已正式重提”的叙述不能成立。

3. 32-band fixed-occ 结果不能替代 occupied-only 算法验收。它改变了求解能带数；真正方案是保持完整表示、只传播和正交化初始占据活动列。

4. Endpoint-A+Löwdin 在 `dt=0.01 fs` 没有改善平台 shift：

   - 平台绝对 shift 反而增加约 `1.38%`；
   - 主峰延迟约一个电子步；
   - 大步长下相对 legacy+Löwdin 的差异增大，但未显示更稳定。

5. `71b6606...` current1 中点相位 observable 只是独立实验分支。端点 H/S 设计明确拒绝把端点 \(C_{n+1}\) 与中点相位直接混用，因此它没有并入最终 endpoint-consistent 路线。

6. `lowdin_orthonormalization.txt` 中大量 `nan` 是抽样验证设计的预期输出，不是数值发散；应结合 `full_post_verified` 判断。

## 6. 实际运行表

以下按科学同构组压缩；未记录的 SHA 明确写“未核实”。

| 目的 | 唯一改变变量 | 固定条件 | 完整 commit | binary / INPUT SHA-256 | 服务器、Job ID | 结果路径与指标 | 状态、证据完整性 |
|---|---|---|---|---|---|---|---|
| MoS₂ 大步长母版 | dt 0.05/0.08 | k=12×12×1、约25 fs | `69251a36be34de0674046bc5047a46d7b3eb345d` | bin `da938e03dea5c967b581050d7d0dc4d9bf8b3ee8b849a97ad822dc0741f2b07d`; INPUT `e315…3077` / `6e63…6ffc` | WSL，无调度 ID | `/home/zya/abacus-runs/mos2-current1-ledger-*`; shift/peak 0.8126/0.6977 | 完成，完整 |
| 大步长 legacy+Löwdin | 算法 | 同上 | `7b99985c083f657d0b98d881084504bb9d59599a` | bin `4d06385f636412801602e6c44639ac1640b958171afbb49c74f3f929f2768ebc`; INPUT 同上 | WSL | shift/peak 0.002239/0.007217；J–dP/dt corr 0.99994/0.99983 | dt=.08 exit 0；dt=.05 无独立 exit 文件但500点数据完整，较完整 |
| 大步长 Endpoint-A+Löwdin | 传播时间层 | 同上 | `28d013be6c9fc552b48fce0a91e6e32e92300403` | bin `23b5af9c3e076140e70e85f2fa3b42120c18d49868848a595be3c6e715de6f7f`; INPUT `7051…0d88` / `6e63…6ffc` | WSL | 相对 legacy 最大 J 差/峰 0.00896、0.01442 | exit 0，完整 |
| 125 初始七任务 r5 | 体系、dt、时长 | k、结构、场时刻按 packet | `7b99985c…` | bin `1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`; 实际 INPUT 见 run registry | 125，47684–47690 | 对应各远端 job 目录 | 全部取消，无科学结果，完整 |
| 125 fallback r6 | 体系、dt | 与 r5 输入相同 | 精确源码未核实；runtime 仅标 `f09748a` 母版 | binary 未核实 | 125，47699–47705 | MoS₂ 三组、AlP/AlAs 大步长完成；AlP/AlAs 长步任务 exit 127 | 混合状态；不能标成 Löwdin |
| 107 补充大步长 | 体系 | legacy+Löwdin verify100 | `7b99985c…` | binary/INPUT 分别未核实；INPUT：AlP `d83d…593d`、AlAs `dd1d…06a9`、MoS₂ `bb88…ead5` | 107，29281–29283 | 各远端 work 目录 | AlP 完成；AlAs NODE_FAIL；MoS₂ failed，完整 |
| MoS₂ native 吸收谱 | dt 0.0024–0.0192 | k=8×8×1、25 fs、积分场宽0.0384 fs | 未核实 | INPUT `4186…68f`、`56b9…dd3c`、`0a96…f08`、`b850…863` | 125，47722–47725 | `analysis/mos2_excitation_absorption_20260731/download_new` | 全部完成，频谱指标完整 |
| MoS₂ Endpoint-S 吸收谱 | 归一化方案 | 对应 native 输入相同 | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` | binary 未核实；INPUT 同 native | 125，47726–47729 | RT Studio 远端目录；仅 dt=.0048 已纳入汇总 | 全部完成；部分未后处理 |
| MoS₂ Endpoint-A-only | 时间层 | native 输入 | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | binary 未核实；INPUT `0a96…f08`、`b850…863` | 125，47736、47737 | 对应 RT Studio 目录 | 完成；定量频谱指标未核实 |
| MoS₂ HHG 三方法 | 方法、场强 | 63 fs、dt=.02 fs | legacy `f20637dcba3b0c0495246e1347169bcd2697f7f0`; Endpoint-S `43da…`; Löwdin `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | binary SHA 未核实；各 INPUT 已在 registry | 125，47745–47750 | `results/hhg_alp_20260801`；legacy 相对 Löwdin J RMS 4.20%/4.33%，Endpoint-S 2.00%/3.33% | 六任务完成，指标完整 |
| AlP 分布式 Löwdin dt 收敛 | dt .01/.02/.04/.08 | 50 fs、42 bands | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | binary SHA 未核实；INPUT `53e3…4896`、`8458…784f`、`0a4d…9f2`、`ea8e…a5a4` | 125，47766–47769 | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/*`; 相对 dt=.01 RMS 0、1.77%、8.97%、40.30% | 全部完成，完整 |
| 旧/分布式 Löwdin A/B | 分布式实现 | AlP dt=.02，INPUT相同 | `7b99985c…` vs `1fa1a703…` | INPUT `845847fc…784f`; binary SHA 未核实 | 125，47770 vs 47768 | 相对 RMS `7.32e-5` | 完成，完整 |
| AlP 32-band proxy | nbands 32 vs 42 | dt .02/.04、50 fs | `1fa1a703…` | INPUT `c40c…06eb` / `0774…059`; binary未核实 | 125，47875、47876；前置失败47862/63/73/74 | n32-vs-n42 RMS 0.564%(.02)、2.18%(.04) | 修正版完成；代理证据 |
| occupied-midphase 首版 | 精确中点相位+活动子空间 | AlP dt=.02、k888、50 fs | `d10ab1b708e649858fde2a345eccbee63783e025` | bin `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783`; INPUT `c40c…06eb` | 125，47955 | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs` | COMPLETED 0:0；科学指标未分析 |
| endpoint-H/S 修正版 | 端点物理量时间层 | 其余同47955 | `da4918481ee7ad1589ebe644eae74318974eff5c` | bin `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`; INPUT `c40c…06eb` | 125，47995 | `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_endHS_da491_dt0020_50fs` | COMPLETED 0:0；科学指标未分析 |
| endpoint-H/S k 收敛变体 | k888→k10³ | 其他同47995 | `da4918481…` | 同 binary；INPUT `a709…32f` | 125，48050 | `alp_occMid_endHS_da491_k101010_dt0020_50fs_r1` | COMPLETED 0:0；结果分析未核实 |

## 7. 代码版本

| 分支/版本 | 完整 commit、父版本 | 修改与测试 | 推送/远端 | 正式使用 |
|---|---|---|---|---|
| legacy Lowdin verify100 | `7b99985c083f657d0b98d881084504bb9d59599a`；父 `18cd9f3d…` | 抽样 post-Löwdin 验证；输入解析及 norm tests | 当前本地 remote ref 已核对 | WSL大步长、旧/分布式A/B；r5取消 |
| Endpoint-A Lowdin verify100 | `28d013be6c9fc552b48fce0a91e6e32e92300403`；父 `6b9bcb6e…` | 同上，Endpoint-A传播 | 当前 remote ref 已核对 | WSL大步长 |
| f086 distributed Lowdin | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`；父 `9d50879e…` | 分布式 \(M\to X\to CX\)、ASan/LSan/RSS | provenance 记录远端精确核对 | 大量125正式运行 |
| beta7 综合版 | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec`；父 `a835e5ee…` | current1、分布式Löwdin、电场、Berry、HFX相位 | provenance 记录已核对 | HSE smoke，未形成新科学结果 |
| Endpoint-A-only control | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`；父 `9b71b8be…` | 只改传播矢势时间层 | 当前远端核对未核实 | Jobs 47736/47737 |
| occupied propagation | `5a96e82ee1505832898576d1ff0b873c9f4c37be`；父设计 `e9dae3da…` | 活动占据前缀传播和分布式正交化 | 独立分支推送状态未核实 | 先合并后使用 |
| exact sHG midpoint phase | `b925a3b369359a8388b2f09a0a621b9e48b817cd`；父设计 `e9dae3da…` | 裸 HR/SR 平均并恢复精确中点相位；修复临时矩阵所有权 | 独立分支状态未核实 | 合并测试 |
| occupied-midphase integration | `d10ab1b708e649858fde2a345eccbee63783e025`；代码合并 `ecd3c0b…/8da2fb0…` | 11/11 norm、传播器测试、2-rank BLACS、RT RSS | provenance 记录编译前远端已核对 | Job 47955 |
| endpoint H/S | `da4918481ee7ad1589ebe644eae74318974eff5c`；父设计 `93d0988b…` | 中点传播、端点折叠H/S；测试后误差约 \(10^{-15}\) | provenance 记录远端已核对 | Jobs 47995、48050 |
| current1 midpoint observable | `71b6606ab466c5ddf7f5c20badca85321d6f6fd9`；父设计 `ae743bf5…` | 仅改 current1 DMK→DMR 使用的相位 | 推送未核实 | 未核实；未并入 endpoint-H/S |
| 研究对话账本设计 | `6344d9a800938cebf256b6744d8314b73f9970a5` | 仅文档结构设计 | 未核实 | 未产生科学二进制 |

## 8. 提出过的方案及状态

- `td_lowdin_verify_freq=100`：completed。
- restart 首步额外强制验证：rejected；只依赖正常初始 SCF 正交化。
- rank 0 计算 \(X\) 后广播：abandoned。
- 所有 rank 冗余计算 \(X\)：mentioned，随后被完整分布式方案取代。
- 全分布式 \(M\to X\to CX\)：completed。
- f086 Endpoint-S 原生时间层对照：completed。
- beta7 综合移植：completed。
- Endpoint-A beta7 后续移植：deferred。
- Endpoint-A-only 吸收谱控制：completed run，analysis 未核实。
- full-band → occupied-only：completed code and smoke；正式科学对比尚未闭合。
- 32-band fixed-occ 代理：attempted/completed，但不能替代 occupied-only。
- current1 中点 observable：completed code，后被 endpoint-consistency 方案排除，未正式使用。
- 精确 sHG 中点相位：completed。
- endpoint H/S 修复：completed。
- Magnus/CFM4：
  - 理论讨论 completed；
  - 代码实现 deferred；
  - 原因是两个节点的高阶密度/哈密顿量若联合自洽，成本接近或超过半步长两步，必须先证明效率优势。
- 10个长时/大步长任务跨125/107：attempted；由于慢速、错误 runtime、exit127、NODE_FAIL，仅部分产生有效数据。
- 125 MPI×OpenMP 四组合 benchmark：attempted 后取消；完整定量测速结果未核实。
- 研究对话自动账本：design completed，实际登记未完成。

## 9. 新知识

1. 大步长 ramp 中，正交约束比 Endpoint-A 时间层更主导；Endpoint-A 影响随 dt 增大，但未表现为明显稳定性收益。
2. 近基态 ramp 与激发态吸收谱对算法缺陷的敏感性不同。吸收谱场后以相干振荡为主，不能由 ramp 平台结论直接外推。
3. 强场 HHG 对正交处理更敏感：
   - legacy/Endpoint-S 相对 Löwdin 电流 RMS 可达约 2%–4%；
   - H3 强度差可达约 13%–46%。
4. AlP 单台阶中时间步误差明显：
   - 相对 `dt=.01 fs`，`.08 fs` 电流 RMS 差约 40.3%，峰值高约 39.1%。
5. SCF 收敛阈值只压低同一离散电子步内的非线性残差，不能消除时间积分截断误差、哈密顿量时间层误差或正交流形漂移。
6. sHG 快变相位可精确计算，因此不应和慢变矩阵元一起粗略平均；拆出相位后再平均慢变量更符合规范协变结构。
7. 中点传播和端点 observable 是两个不同的时间层问题：
   - 中点 \(H/S\) 决定传播；
   - 端点 \(C_{n+1}\) 的归一、能带、电流应配端点 \(H/S/A\)。
8. k 点并行没有被取消：不同 k 点仍分配给不同 pool；分布式 Löwdin解决的是每个 k 点内部的带矩阵并行。
9. 当前证据不支持新增分布式 Löwdin存在逐电子步线性内存泄漏。

## 10. 结论演化

- “平台电流 shift 是 observable 时间层问题”
  → 被 Endpoint-S 仅改善约 0.6% 否定。

- “逐带归一化足够”
  → 被非对角误差累积与 full-band Löwdin 的强改善否定。

- “全带 Löwdin 可作为最终算法”
  → 修正为它是强诊断与稳定性方案，但会旋转占据—空带总体子空间；最终方向转为初始占据活动子空间。

- “Endpoint-A 可能在大步长下更稳定”
  → 大步长数据只显示差异放大，没有显示稳定性明显优于 legacy+Löwdin。

- “激发态吸收谱证明 full-band Löwdin没有影响”
  → 撤回；对应任务实际没有使用 Löwdin binary。

- “精确中点相位完成后时间层已一致”
  → 再修正：传播中点矩阵正确，但端点 Löwdin曾错误沿用中点 \(S/H\)，因此增加 endpoint-H/S 修复。

- “下一步直接上 CFM4”
  → deferred；先完成精确相位、一阶中点慢变量与 occupied-only 的闭环测试。

## 11. 失败、负结果、未完成事项

- 125 `47684–47690`：取消，未形成结果。
- 125 fallback：
  - `47700`、`47705`：FAILED，exit `127:0`；
  - 完成任务使用的是母版 runtime，不是预定 Löwdin。
- 107：
  - `29282`：NODE_FAIL；
  - `29283`：failed；
  - 只有 `29281` 完成。
- 四组 AlP/MoS₂ 并行 benchmark 全部取消，量化性能排序未保留在 run registry。
- n32 初始任务 `47862/47863` 失败；fixed-occ 初版 `47873/47874` 因 exit127 失败；修正版才成功。
- endpoint-H/S 正式构建前：
  - 47981：profile/`set -u`；
  - 47982：无 CMake；
  - 47983、47986：依赖配置不完整；
  - 最终 47989 才成功。
- Job 47955、47995、48050 已完成，但本任务未找到正式的电流、极化、能量或力 A/B 定量报告。
- Endpoint-A-only 47736/47737 已完成，但未找到现成的吸收谱差异统计。
- 真正 occupied-only 与 full-band/Endpoint-S/legacy 的长时、强场系统 A/B 尚未闭合。
- current1 中点 observable 分支没有可核实的正式运行。
- CFM4/Magnus 高阶传播未实施。
- 研究对话账本只有设计，没有完成数据迁移。
- 服务器当前源码 clean 状态、远端 Git refs 和结果文件完整性未实时复核。

## 12. 可复用资产

- 大步长分析脚本：[analyze_mos2_bigdt_25fs_sixway.py](<E:/agent projects/codex/abacus代码检查/analysis/analyze_mos2_bigdt_25fs_sixway.py>)
- 介电平台拟合脚本：[fit_mos2_plateau_dielectric_sixway.py](<E:/agent projects/codex/abacus代码检查/analysis/fit_mos2_plateau_dielectric_sixway.py>)
- 吸收谱分析脚本：[analyze_completed_excitation.py](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py>)
- 吸收谱结果说明：[RESULTS_SUMMARY.md](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/RESULTS_SUMMARY.md>)
- HHG/AlP 数据与报告：[hhg_alp_20260801](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801>)
- n32/n42 分析：[alp_single_n32_fixedocc_analysis_20260802](<E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802>)
- 125 packet 历史快照：[125_submission_packet_review_20260729.md](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/125_submission_packet_review_20260729.md>)
- RT Studio run registry：[runs](<E:/cc projects/abacus-preprocess-project/.abacus-workbench/runs>)
- occupied-midphase 设计与实现 provenance：[provenance](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance>)
- endpoint-H/S 设计：[2026-08-04-beta7-endpoint-overlap-lowdin-design.md](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/superpowers/specs/2026-08-04-beta7-endpoint-overlap-lowdin-design.md>)

## 13. 证据索引

- 大步长逐数据集指标：[dataset_metrics.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dataset_metrics.csv>)
- 同 dt 方法差异：[same_dt_method_metrics.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/same_dt_method_metrics.csv>)
- 跨 dt 差异：[cross_dt_metrics.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/cross_dt_metrics.csv>)
- 介电平台拟合：[dielectric_summary.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_summary.csv>)
- 吸收谱运行清单：[completed_runs_summary.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/tables/completed_runs_summary.csv>)
- 吸收谱差异指标：[comparison_metrics.csv](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/tables/comparison_metrics.csv>)
- HHG 指标：[hhg_metrics.csv](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/hhg_metrics.csv>)
- J–dP/dt 指标：[j_dpdt_metrics.csv](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/j_dpdt_metrics.csv>)
- AlP n32/n42 指标：[window_metrics.csv](<E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/window_metrics.csv>)
- Endpoint-A+Löwdin 7/27 指标：[metrics.json](<E:/agent projects/codex/abacus代码检查/results/endpointA_fullband_lowdin_ab_20260727/metrics.json>)
- sHG 中点相位实现记录：[2026-08-04-shg-midpoint-phase-implementation.md](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-shg-midpoint-phase-implementation.md>)
- occupied-midphase 集成验证：[2026-08-04-occupied-midphase-integration-verification.md](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-occupied-midphase-integration-verification.md>)
- 125 occupied-midphase 构建/运行：[2026-08-04-beta7-occupied-midphase-125-build-alp-run.md](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-occupied-midphase-125-build-alp-run.md>)
- 125 endpoint-H/S 构建/运行：[2026-08-04-beta7-endpoint-hs-125-build-alp-run.md](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-endpoint-hs-125-build-alp-run.md>)
- 关键 Git 对象：`7b99985c…`、`28d013be…`、`1fa1a703…`、`270d5fb9…`、`4c8143f0…`、`5a96e82e…`、`b925a3b3…`、`d10ab1b7…`、`da491848…`、`71b6606a…`。

## 14. 自检

- 未修改文件、Git、服务器任务或外部状态。
- 未启动、重启、取消计算。
- 已按 B-20260727 去除基线中已完整覆盖的内容。
- 对运行名称、runtime 和实际 executable 做了交叉核对，并发现吸收谱 Lowdin 标注错误。
- 未把 canceled、failed、smoke、代理实验或未分析任务写成正式科学结论。
- 未找到的完整 commit、binary SHA、科学指标均标为“未核实”。
- 未实时核验服务器及 GitHub 当前状态。
- 未给出统一摘要 PASS。
