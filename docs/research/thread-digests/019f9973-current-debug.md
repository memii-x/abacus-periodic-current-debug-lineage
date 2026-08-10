---
thread_id: 019f9973-6c7b-70e3-bba0-bafc2ba97b40
title: "电流调试"
source_turn_id: 019fe1db-5784-77c0-9555-53f4a55259a5
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

以下为相对于历史基线 B-20260727 的只读增量审计。没有修改文件、Git 或服务器状态，也没有启动新计算。

## 1. 任务元数据与父任务/分叉点

- 源任务 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`，由委派信息直接给出，`verified`。
- 当前任务性质：对“电流调试”完整历史做增量提取，`verified`。
- 与基线的关系：从 `f086efed7` 科学母版及 `2cab0f7cff3ea80300a9e5629fde7407318bfc83` full-band Löwdin 之后继续分叉，`verified`。
- 对话层面的父任务关系：没有额外 thread/fork 元数据，`未核实`。
- `abacus-rt-agent` 证据规则用于本审计：Review packet 只表示拟议配置；只有取得 scheduler Job ID 才创建 Run；最终完成状态以 Run JSON 中的调度器历史为准。

## 2. NEW：新增事实

### 2.1 Löwdin 完整验证降频

新增 INPUT 参数：

```text
td_lowdin_verify_freq
```

默认值 `100`。语义为：

- `0`：新启动时初始 SCF 强制验证，RT 阶段不验证；
- `1`：初始 SCF和每个电子步验证，等价于原逐步行为；
- `N`：初始 SCF强制验证，以后每 `N` 个电子步验证；
- restart 首个传播步不额外强制验证。

未验证行明确输出：

```text
full_post_verified          0
post_max_diag_deviation     nan
post_max_offdiag            nan
```

这里的 `nan` 表示“该行没有计算 post-Löwdin 完整指标”，不是数值失败。Löwdin 变换本身、输入有限性、特征分解、正定性等保护仍执行。

### 2.2 full-band Löwdin 全分布式改造

旧实现中的主要并行结构问题是：

1. \(M=C^\dagger SC\) 的大矩阵乘法已部分分布式；
2. 小矩阵 \(M\) 随后被收集到单一进程；
3. 单进程构造 \(X=M^{-1/2}\)；
4. 再广播 \(X\)，并执行分布式右乘。

新实现改成：

\[
M=U\Lambda U^\dagger,\qquad
X=U\Lambda^{-1/2}U^\dagger
\]

均在同一 BLACS/ScaLAPACK 分布上完成，特征分解使用 `pzheevd`，取消 rank 0 gather/Bcast 路径。

k 点层面，每个 k 点仍由所属 k-pool 处理；Löwdin 的 BLACS 通信发生在该 k 点对应的 pool 内，不引入跨 k 点的全局矩阵汇集。

### 2.3 beta7 新科学路线

从 ABACUS 3.11 beta7 上游提交

```text
085b91e4f05d025691ba3fb944c182618008aa9c
```

建立了新路线，移植：

- current1 物理算符分项；
- overlap 诊断；
- Endpoint-S 归一化；
- full-band Löwdin；
- 验证频率开关；
- 分布式 Löwdin；
- logistic/erf 电场；
- Berry 三方向实时输出；
- HSE/sHG 输入密度相位修复。

HSE 相位修复按用户决定只移植两个生产文件，没有带入历史测试文件：

- `Exx_LRI_interface.hpp`
- `hybrid_gauge_phase.h`

### 2.4 占据子空间传播

新增 occupied-only 传播定义：

- 初始 SCF 后，按各 k 点初始 `wg > ε` 确定 active band 数；
- 分数占据带也包含在 active 块；
- active 数在后续 RT 中固定；
- 只传播初始占据子空间的 AO 系数；
- 初始空带不参与传播，也不参与 Löwdin；
- 电子激发仍由占据 KS 轨道在 AO/Hilbert 空间中的实时变化表示，并非必须传播初始空带标签。

这解决了 full-band Löwdin 中

\[
D=CFC^\dagger,\qquad
C'=CX,\qquad X=M^{-1/2}
\]

若 \(X\) 混合占据与非占据列，则一般有

\[
XFX^\dagger\ne F
\]

从而可能改变密度的问题。

### 2.5 精确 sHG 中点相位与 Endpoint-H/S 修正

传播使用：

\[
H_{n+1/2},\quad S_{n+1/2},\quad A_{n+1/2}
\]

其实现不是简单平均已经折叠过相位的端点矩阵，而是：

1. 平均端点的 bare \(H(R)\)、\(S(R)\)；
2. 使用中点矢势 \(A_{n+1/2}\) 统一折叠相位。

随后发现第一版中点实现仍用 \(S_{n+1/2}\) 做传播后 Löwdin，产生时间层不一致。最终修正为：

\[
C_{n+1}^\dagger S_{n+1}C_{n+1}=I
\]

即：

- 传播：\(H_{n+1/2},S_{n+1/2}\)；
- 端点正交化：\(S_{n+1}\)；
- 端点能量/电流/极化：\(H_{n+1},A_{n+1}\)。

### 2.6 正式版本治理规则

项目新增根级 `AGENTS.md` 规则：

- 正式科学源码必须 commit、推送 GitHub 并核对远端完整 SHA；
- dirty 或只存在于某台服务器的源码不得作为正式科学版本；
- 125/235 编译作业若因资源排队，可在主节点编译，但正式科学计算仍必须经调度器；
- 运行输出不要求提交 Git；
- Review packet 不等价于源码 provenance 或正式 Run。

## 3. REPLICATION：独立重复验证

### 3.1 分布式 Löwdin 与旧 Löwdin

AlP、`dt=0.02 fs`、完全相同 INPUT：

- 旧 Löwdin：Job 47770；
- 分布式 Löwdin：Job 47768。

结果：

- 电流 RMS 差异：`7.3175×10^-5`；
- 最大绝对电流差：`3.8378×10^-12`；
- 主峰比：`0.9999958`；
- 极化最大差约一个输出量化步：`5.1718×10^-9`。

结论：分布式重构没有实质改变科学结果。

### 3.2 Endpoint-S 在吸收谱脉冲下的重复验证

MoS₂、`dt=0.0048 fs`：

- native：Job 47723；
- Endpoint-S：Job 47727；
- INPUT SHA-256 完全相同。

结果：

- 最大 \(\Delta J/J_\text{peak}\)：`2.28×10^-11`；
- 频谱差：`6.01×10^-12`。

这是独立负结果：单纯 Endpoint-S 归一化在该弱、短脉冲吸收谱算例中几乎没有影响。

### 3.3 Endpoint-A 大步长重复验证

在 `dt=0.05/0.08 fs` 两个大步长下：

- legacy+Löwdin 与 Endpoint-A+Löwdin 都保持良好；
- Endpoint-A 没有显示优于 legacy+Löwdin 的稳定性；
- 跨步长电流 RMS 反而略大。

所以“Endpoint-A 可能在大步长更稳定”没有得到支持。

## 4. VARIANT：新增版本、参数和体系变体

### 4.1 MoS₂ 大步长六路

三版本：

- 母版 current ledger；
- legacy+full-band Löwdin；
- Endpoint-A+full-band Löwdin。

两步长：

- `td_dt=0.05 fs`，约 25 fs；
- `td_dt=0.08 fs`，约 25 fs。

### 4.2 MoS₂ 吸收谱

native 时间层的步长系列：

```text
0.0024, 0.0048, 0.0096, 0.0192 fs
```

另加：

- Endpoint-S、`0.0048 fs`；
- Endpoint-A-only、`0.0096/0.0192 fs`。

### 4.3 MoS₂ HHG/振荡场

固定：

- x 方向；
- 光子能量 `0.5 eV`；
- Gaussian-cosine；
- `σ=7 fs`；
- 中心 `32 fs`；
- 总时间 `63 fs`；
- `dt=0.02 fs`；
- KPT `8×8×1`。

变体：

- 场强 `0.060 V/Å` 与 `0.016 V/Å`；
- legacy overlap-diagnostic、Endpoint-S、distributed full-band Löwdin。

### 4.4 AlP 单台阶

- `dt=0.08/0.04/0.02/0.01 fs`；
- nband=42 与固定占据 nband=32；
- 50 fs 主任务；
- 50→80 fs 续算；
- beta7 occupied-only；
- beta7 occupied-only + endpoint H/S；
- k 网格 `8×8×8` 与 `10×10×10`。

## 5. CORRECTION/CONTRADICTION

### 5.1 “MoS₂ Lowdin 与 native 几乎完全一致”不可作为科学结论

最初 125 上标为 Lowdin 的 Jobs 47702–47704，Run JSON 实际记录的可执行文件是：

```text
/public/home/hlx/zya/abacus_version_manage/abacus-develop-0520/abacus-develop/bin/abacus_std_para
```

而不是预定的 `7b99985c...` 二进制。

因此已有吸收谱总结中“full-band Löwdin 与 native 差至 \(10^{-10}\)”的比较，不能归因于 Löwdin。Review packet 虽指定了正确 runtime，但实际 Run 没有继承该 binding。

### 5.2 初始十任务不是完整、干净的 Lowdin 长时 A/B

- 125 的七个 r6 任务全部回退到 `abacus_std_para`；
- 其中 47700、47705 失败；
- 107 的 29282、29283 为 `NODE_FAIL`；
- 只有 29281 正确使用 107 的 `7b99985c...` runtime 并完成。

所以这批任务不能作为“十个 full-band Löwdin 正式任务”的整体证据。

### 5.3 Endpoint-A 结论下调

初始观察：

- `dt=0.01 fs` 时主峰约延迟 `0.01 fs`；
- 猜测大步长下 Endpoint-A 或更稳定。

后续大步长证据显示：

- 主要稳定性改善来自 Löwdin；
- Endpoint-A 与 legacy+Löwdin 几乎相同；
- 跨步长一致性略差。

因此 Endpoint-A 后续集成被暂缓。

### 5.4 full-band Löwdin 的物理解释被修正

不能仅凭“从初始 SCF 就开始正交化”断言 full-band Löwdin 不改变占据子空间密度。若 \(M^{-1/2}\) 混合占据/空带且不与 \(F\) 对易，密度确实可能改变。

这不意味着 legacy 正确，而是说明 full-band 方案同时施加了两个变化：

1. 恢复严格正交；
2. 改变带空间规范甚至占据投影。

occupied-only 传播才把两者更干净地分离。

### 5.5 beta7 中点第一版的 endpoint overlap 接线不完整

`b925a3b369359a8388b2f09a0a621b9e48b817cd` 已实现精确中点相位，但传播后的 Löwdin 仍错误使用 \(S_{n+1/2}\)。
该问题由 `da4918481ee7ad1589ebe644eae74318974eff5c` 修复。

## 6. 实际运行表

以下路径缩写：

```text
RT125 = /public/home/hlx/zya/work
ALP   = /public/home/hlx/zya/work/AlP_single_step_Lowdin_dt
```

### 6.1 WSL Endpoint-A 与大步长

| 目的 | 唯一变量 | 固定条件 | commit / binary SHA-256 | INPUT SHA-256 | 服务器、Job | 结果路径与指标 | 状态/证据 |
|---|---|---|---|---|---|---|---|
| Endpoint-A A/B | legacy vs Endpoint-A | MoS₂、K1212×1、dt=.01、2500步 | `2cab0f7cff3ea80300a9e5629fde7407318bfc83` / `fcb6ab042926884888183dab9c38d27c1652f3d061eb9d9f5c6cd07a34eb1329`; `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52` / `27413fc6c58d17defb5a75c92d13987493403442edfabb01f6ea05af9ce67747` | `1c7c9db657287ff47e4108420a60576e8190236cd53a96346a516a638b81858e` | WSL，无 scheduler ID | `/home/zya/abacus-runs/mos2-current1-*`; Endpoint-A 主峰延迟约 .01 fs，平台 shift 反而增加 1.3765% | exit 0；输入/二进制/指标完整 |
| 大步长六路 | 三版本×两 dt | 同一 MoS₂、约25 fs、2 MPI×6 OMP | `69251a36be34de0674046bc5047a46d7b3eb345d` / `da938e03...`; `7b99985c083f657d0b98d881084504bb9d59599a` / `4d06385f...`; `28d013be6c9fc552b48fce0a91e6e32e92300403` / `23b5af9c...` | dt=.05：`e315fbcf...` 或 Endpoint-A `70518d98...`; dt=.08：`6e63c681...` | WSL，本地串行队列 | `/home/zya/abacus-runs/.queues/mos2-bigdt-25fs-fourway-20260728`; Löwdin 的 shift/peak 为 .0022–.0072，母版为 .70–.81 | 六份完成；dt=.05 母版/legacy 使用旧2500步任务前500点，证据有边界 |

### 6.2 初始长时十任务

| 任务 | 唯一变量 | commit/binary | INPUT SHA-256 | 服务器/Job | 状态 | 证据完整性 |
|---|---|---|---|---|---|---|
| AlP/AlAs/MoS₂ r6 七任务 | 体系、dt、时长 | 实际 `abacus_std_para`；完整 commit/binary SHA 未核实 | 47699 `5180687b...`; 47700 `1ceba1cf...`; 47701 `0c1f92cf...`; 47702 `1448f3ea...`; 47703 `3c58bc9e...`; 47704 `ad4ff992...`; 47705 `8ee49132...` | 125 / 47699–47705，路径 `RT125/<job_name>` | 47699/47701–47704 完成；47700/47705 `FAILED 127:0` | 调度器证据完整；科学 runtime provenance 错误 |
| 107 三任务 | 体系、dt | `7b99985c083f657d0b98d881084504bb9d59599a`; 107 binary SHA 未核实 | 29281 `d83dca95...`; 29282 `dd1d2a9c...`; 29283 `bb882f1b...` | 107 / 29281–29283 | 29281 完成；29282/29283 `NODE_FAIL 1:0` | runtime 路径及调度器证据完整，binary SHA 缺失 |

### 6.3 MoS₂ 吸收谱

| 目的/变量 | 固定条件 | commit / binary SHA | Job 与 INPUT SHA | 路径/指标 | 状态 |
|---|---|---|---|---|---|
| native dt 收敛 | MoS₂、K881、25 fs | commit/binary SHA 未核实；可执行路径为 `abacus_old_f097_custom` | 47722 `.0024` `41862530...`; 47723 `.0048` `56b9623b...`; 47724 `.0096` `0a96894a...`; 47725 `.0192` `b850e4ab...` | `RT125/mos2_excitation_normalization_native_ab_20260731/<job>`；相对 `.0024` 频谱差依次 `.152/.601/.857` | 全部 `COMPLETED 0:0` |
| Endpoint-S | 同上、dt=.0048 | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`; binary `0e5ed2070c65c778e85882fe2606dd4c253e1795257b117e4ad396d1095ed946` | 47727，`56b9623b...` | 与 native 差约 \(10^{-11}\) | `COMPLETED 0:0` |
| Endpoint-A-only | 同上、dt=.0096/.0192 | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0`; binary SHA 未核实 | 47736 `0a96894a...`; 47737 `b850e4ab...` | 47737 已下载分析；47736 monitor 数据未完整归档 | 两者 `COMPLETED 0:0`，分析证据不等量 |

### 6.4 MoS₂ HHG 六任务

固定条件：x 方向、`0.5 eV`、`σ=7 fs`、中心 `32 fs`、总时长 `63 fs`、`dt=.02 fs`、K881、4 MPI×16 OMP。

| 场强 | legacy Job / INPUT | Endpoint-S Job / INPUT | distributed Löwdin Job / INPUT | 主要指标 |
|---|---|---|---|---|
| .060 V/Å | 47745 / `d708d6eb...` | 47746 / `0a724030...` | 47747 / `88afdb07...` | legacy 相对 Löwdin：J RMS 4.2045%、P RMS .2133%；Endpoint-S：J RMS 1.9975%、P RMS .2134% |
| .016 V/Å | 47748 / `e178bfc4...` | 47749 / `e178bfc4...` | 47750 / `f417d4f6...` | legacy：J RMS 4.3275%、P RMS .2050%；Endpoint-S：J RMS 3.3271%、P RMS .2052% |

版本：

- legacy：`f20637dcba3b0c0495246e1347169bcd2697f7f0`，binary `2e8f7f868ca943cf37f842b03d5563dfc4651b8de820a635bba395d3c2047e43`；
- Endpoint-S：`43da3627ee45962f42a2b6d6d1ecbe6214dd8f68`；
- distributed Löwdin：`1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`，binary `22acb52820971723c62bd8b0b1f19de46e1f2c72dcbb5d589fca507fc5ff1551`。

六任务均为 125 `COMPLETED 0:0`，证据完整。

### 6.5 AlP 步长、带数与续算

| 目的 | Jobs | INPUT SHA | 结果/状态 |
|---|---|---|---|
| distributed Löwdin dt 收敛 | 47766 `.08`; 47767 `.04`; 47768 `.02`; 47769 `.01` | `ea8eb7e7...`; `0a4dc181...`; `845847fc...`; `53e3cef5...` | 相对 `.01` 的 J RMS：40.299%、8.968%、1.771%；均完成 |
| 旧/分布式复现 | 47770 old vs 47768 distributed | 相同 `845847fc...` | J RMS `7.3175×10^-5`；均完成 |
| n32 初始失败 | 47862/47863 | `e299b0b8...` / `507ed18e...` | `num bands > occupied` 输入检查失败，exit 1 |
| n32 fixed-occ 错误提交 | 47873/47874 | 两者都为 `c0b6d738...` | 本应不同 dt 却发生 INPUT 碰撞；均失败，不能比较 |
| n32 fixed-occ v2 | 47875 `.04`; 47876 `.02` | `077447d3...`; `c40c40d6...` | 相对 n42：J RMS 2.1799% / .5643%；均完成 |
| 50→80 fs 续算 | 47885–47889 | `5946f7db...`, `4540a7df...`, `0c16be45...`, `d28de111...`, `7287e8a7...` | 五任务全部 `COMPLETED 0:0`；后续科学指标未核实 |

以上 AlP f086 任务均使用 `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`，除 47770 使用 `7b99985c083f657d0b98d881084504bb9d59599a`。

### 6.6 beta7 正式 AlP

| 目的 | 唯一变量 | 固定条件 | commit / binary SHA | INPUT SHA | 服务器/Job/路径 | 状态与指标 |
|---|---|---|---|---|---|---|
| occupied-only + exact midpoint | 新传播子空间与中点相位 | AlP、n32、dt=.02、50 fs、K888 | `d10ab1b708e649858fde2a345eccbee63783e025`; `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783` | `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb` | 125/47955，`ALP/alp_occMid_d10_dt0020_50fs` | `COMPLETED 0:0`；2500电子步 |
| 加 endpoint H/S | 只修正传播后时间层 | 同上 | `da4918481ee7ad1589ebe644eae74318974eff5c`; `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745` | 同上 | 125/47995，`ALP/alp_occMid_endHS_da491_dt0020_50fs` | `COMPLETED 0:0`；2500电子步 |
| k 收敛变体 | K888→K101010 | 其余科学参数基本相同 | 同 `da491...` / `1a982...` | `a70911ffedc91201fb78a0185b84c24361265f0c93358bf0d12c756fc096e32f` | 125/48050，`ALP/alp_occMid_endHS_da491_k101010_dt0020_50fs_r1` | `COMPLETED 0:0`；2500电子步 |

三项终态均由 Run JSON 中 `scheduler_history` 核实，而不是依据输出行数推断。

## 7. 代码版本

| 分支 | 正式完整 commit | 父版本/修改 | 测试 | 远端与正式使用 |
|---|---|---|---|---|
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` | 从 full-band Löwdin 路线增加验证频率 | 参数/日志/频率单测 | 远端 HEAD 已核对；正式使用 |
| `codex/current1-lowdin-verify-frequency-f086-20260728` | `28d013be6c9fc552b48fce0a91e6e32e92300403` | Endpoint-A+Löwdin 增加同一开关 | 同类单测 | 远端 HEAD 已核对；WSL 大步长使用 |
| `codex/current1-endpoint-a-only-f086-20260731` | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | 只改 Endpoint-A，不做 Löwdin | 构建/短算例 | 远端 HEAD 已核对；正式吸收谱使用 |
| `codex/current1-legacy-distributed-lowdin-f086-20260730` | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | `pzheevd` 分布式 M→X，测试资源释放 | 单测、MPI、A/B、长任务 | 远端 HEAD 已核对；工作树 clean；正式使用 |
| `codex/beta7-current1-distributed-lowdin-hfx-20260730` | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | beta7 移植 current/电场/Berry/HFX/分布式 Löwdin | 单测、BLACS finalize | 远端 HEAD 已核对 |
| `codex/beta7-occupied-propagation-20260804` | `5a96e82ee1505832898576d1ff0b873c9f4c37be` | occupied-only active band 传播 | occupation/Lowdin/Upsi 测试 | 远端 HEAD 已核对 |
| `codex/beta7-shg-midpoint-phase-20260804` | `b925a3b369359a8388b2f09a0a621b9e48b817cd` | 精确 sHG 中点相位及内存释放 | 中点 H、传播器测试 | 远端 HEAD 已核对；后被 endpoint 修复取代 |
| 集成记录 | `d10ab1b708e649858fde2a345eccbee63783e025` | 合并 occupied-only 与 midpoint | 全套测试、2-rank BLACS、WSL smoke | 是 `da491...` 的祖先，已包含在远端正式分支；正式 Job 47955 |
| `codex/beta7-occupied-midphase-endpoint-hs-20260804` | `da4918481ee7ad1589ebe644eae74318974eff5c` | 使用 endpoint \(H/S\) 完成传播后正交化和观测 | norm 11/11、zero/early-field smoke | 远端 HEAD 已核对；正式 Jobs 47995、48050 |

当前 beta7 工作树 HEAD 为后续文档提交 `c5201cbca55179c334ab21acbe2d84e863748630` 且 clean；正式二进制仍明确对应 `da491...`，二者没有混写。

## 8. 提出过的方案

| 方案 | 状态 | 停止原因/重启条件 |
|---|---|---|
| `td_lowdin_verify_freq=100` | completed | 已实现并推送；无阻塞 |
| restart 首步强制验证 | rejected | 用户确认 restart 的 SCF 正交化足够，不额外强制传播步 |
| Endpoint-A+Löwdin 继续作为主路线 | deferred | 大步长测试未显示优于 legacy+Löwdin；若新体系出现明确稳定性收益可重启 |
| Endpoint-A-only | completed | 用于隔离传播时间层变量 |
| full-band Löwdin rank0 小矩阵方案 | abandoned | 统一改为全分布式实现 |
| 分布式 Löwdin | completed | A/B 保持科学结果；正式 HHG/AlP 使用 |
| beta7 移植 HFX 修复的测试文件 | rejected | 用户认为生产两文件修复已验证，不必移植历史 test |
| occupied-only 传播 | completed | 已推送、测试并正式运行 |
| 精确 sHG 中点相位 | completed | 第一版后续由 endpoint H/S 修正 |
| n32 固定占据 | attempted→completed(v2) | 前两轮输入检查/INPUT 碰撞失败；v2 修复后完成 |
| AlP 50→80 fs 续算 | completed execution | 分析未完成；重启条件是下载并统一比较 J/P/正交指标 |
| 初始 AlP/AlAs/MoS₂ 长时十任务 | attempted/partially failed | 125 runtime binding 丢失、107 NODE_FAIL；须用经 Run receipt 核实的 runtime 重建 |
| MoS₂ HHG 六路 | completed | 已得到明显方法差异 |
| 220 fs K888/K101010 长时数据 | attempted/incomplete evidence | 本地只见部分下载目录；正式 Run、commit、INPUT 与终态未完整对齐 |

## 9. 新知识

1. **正交性是传播态约束，不只是 observable 接线。**

   若传播后 \(C^\dagger SC\ne I\)，即便计算电流时人工忽略非对角元，也没有修复用于下一电子步的波函数。

2. **\(P\) 很稳定不代表 \(J\) 同样稳定。**

   \[
   J(t)\sim \frac{dP(t)}{dt}
   \]

   导数会放大时间层、相位和正交性误差。HHG 数据中 \(P\) 仅变化约 0.2%，而 \(J\) RMS 可变化 2%–4%。

3. **HHG 低阶峰对传播规范更敏感。**

   例如 `.016 V/Å` 下 legacy 相对 Löwdin 的 H3 比约 `1.457`，Endpoint-S 降至约 `1.297`；高阶 H9 已接近 1。正交性误差主要污染低阶、强响应和相位敏感部分。

4. **full-band Löwdin 的数学正确性不等于密度保持。**

   它严格恢复 \(C^\dagger SC=I\)，但若占据矩阵 \(F\) 不与变换对易，仍可能改变 \(D=CFC^\dagger\)。

5. **occupied-only 是更清晰的物理规范。**

   对等占据 active 子空间，子空间内的幺正规范变化不改变占据投影；不需要传播初始空带来描述激发。

6. **传播中点与端点约束必须分层。**

   中点传播器和端点归一条件不能混成同一个 \(S\)。正确流程是：

   ```text
   endpoint n state
       -> build Hmid/Smid/A_mid
       -> propagate
       -> use Send for endpoint Löwdin
       -> endpoint observables with Hend/A_end
   ```

7. **全分布式小矩阵并不一定显著加速小体系，但消除结构性瓶颈。**

   价值主要在于：

   - 不把大体系能带矩阵集中到 rank 0；
   - 避免广播副本；
   - 与 ABACUS 已有 BLACS 数据分布统一；
   - 更容易保证 k-pool 内内存和通信语义一致。

8. **内存安全证据。**

   精确中点实现同时释放了 `force_rt_overlap.cpp` 中的 `pdsxk`、`tmp3`。WSL 121 步 smoke 的 RSS 未呈线性增长；endpoint-H/S smoke 在后期步骤约 `1.048–1.054 GiB`，未见持续累积。

9. **RT Studio 工程经验。**

   - Review packet 不能替代 Run JSON；
   - runtime binding 必须在实际 Run 中再次核对；
   - 两个预期不同的变体必须核对 INPUT SHA，47873/47874 的相同 SHA 暴露了 overlay 冲突；
   - 任务名、Job 保存状态和 scheduler Run 必须分别审计。

## 10. 结论演化

### 正交化

```text
初始：
平台 shift 可能只是 current observable 时间层问题
    ↓
Endpoint-S 和相干中点仅改善约 0.6%，不能解释主误差
    ↓
full-band Löwdin 使 J 与 dP/dt 高度一致，平台 shift 大幅下降
    ↓
大步长测试确认主要稳定性收益来自正交约束
    ↓
HHG 显示 P 差很小但 J/低阶谐波差明显
    ↓
进一步认识：
full-band 可能混合占据/空带，因此转向 occupied-only
    ↓
最终：
使用 active occupied propagation + distributed Löwdin；
传播用中点 H/S，相邻端点用 endpoint S 恢复正交
```

### Endpoint-A

```text
初始：
主峰延迟约一个时间步，猜测大步长更稳定
    ↓
dt=.05/.08：
Endpoint-A 与 legacy+Löwdin 几乎相同，跨 dt 略差
    ↓
结束：
Endpoint-A 不作为当前主路线；native/严格中点传播继续验证
```

### 科学验证策略

```text
近基态平台 shift
    -> 大步长稳定性
    -> 吸收谱弱脉冲
    -> HHG 强振荡
    -> occupied-only 与 endpoint-H/S
```

结束时判断是：原始主要 bug 已从“电流观测接线”推进到“传播态度量/正交约束及时间层一致性”；full-band Löwdin 是有效数值修复，但 occupied-only+endpoint-H/S 是物理定义更干净的后续方案。

## 11. 失败、负结果、未完成事项

- 47700、47705：125 `FAILED 127:0`。
- 29282、29283：107 `NODE_FAIL 1:0`。
- 47702–47704：完成但 runtime provenance 错误，不能称为 Lowdin 结果。
- 47862、47863：nband/占据数输入检查失败。
- 47873、47874：本应不同步长，却具有同一 INPUT SHA，且均失败。
- Endpoint-S 弱吸收谱结果为负：与 native 几乎完全相同。
- Endpoint-A 大步长稳定性优势为负。
- 50→80 fs 五个续算已完成，但统一 J/P/频谱/正交指标分析未核实。
- beta7 Jobs 47955/47995/48050 已完成，但三者的最终科学 A/B 指标尚未在本任务中核实。
- `alp-long220-occMid_endHS/download_current` 中存在部分 K888/K101010 数据，但其正式 Run 身份、完整 INPUT、源码 commit 与终态未完全核实。
- MoS₂ 高频小振荡与具体带间相干峰的定量对应仍未完成，只形成理论候选：
  \[
  \omega_{mn}=(\epsilon_m-\epsilon_n)/\hbar
  \]

## 12. 可复用资产

### 分析与绘图

- [analyze_endpointA_fullband_lowdin_ab.py](<E:/agent projects/codex/abacus代码检查/analysis/scripts/current-polarization-202607/analyze_endpointA_fullband_lowdin_ab.py>)
- [plot_endpointA_polarization_efield_interactive.py](<E:/agent projects/codex/abacus代码检查/analysis/scripts/current-polarization-202607/plot_endpointA_polarization_efield_interactive.py>)
- [plot_legacy_offdiag_metric_interactive.py](<E:/agent projects/codex/abacus代码检查/analysis/scripts/current-polarization-202607/plot_legacy_offdiag_metric_interactive.py>)
- [analyze_mos2_bigdt_25fs_sixway.py](<E:/agent projects/codex/abacus代码检查/analysis/analyze_mos2_bigdt_25fs_sixway.py>)
- [fit_mos2_plateau_dielectric_sixway.py](<E:/agent projects/codex/abacus代码检查/analysis/fit_mos2_plateau_dielectric_sixway.py>)
- [plot_mos2_dielectric_windows.py](<E:/agent projects/codex/abacus代码检查/analysis/plot_mos2_dielectric_windows.py>)
- [analyze_completed_excitation.py](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py>)
- [HHG analyze_backend_cache.py](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/analyze_backend_cache.py>)
- [HHG plot_j_dpdt.py](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/plot_j_dpdt.py>)
- [n32 analyze.py](<E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/analyze.py>)

### 设计与 provenance

- [验证频率设计](<E:/agent projects/codex/abacus代码检查/worktrees/current1-legacy-distributed-lowdin-f086-20260730/docs/superpowers/specs/2026-07-28-lowdin-post-verification-frequency-design.md>)
- [occupied propagation / midpoint phase 设计](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-occupied-propagation-midpoint-phase-design.md>)
- [midpoint phase 实现说明](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-shg-midpoint-phase-implementation.md>)
- [集成验证](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-occupied-midphase-integration-verification.md>)
- [endpoint overlap 设计](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/superpowers/specs/2026-08-04-beta7-endpoint-overlap-lowdin-design.md>)
- [endpoint-H/S 构建运行记录](<E:/agent projects/codex/abacus代码检查/worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/2026-08-04-beta7-endpoint-hs-125-build-alp-run.md>)

### Git bundles

- `ABACUS_lowdin_verify100_dualbranch_20260728.git.bundle`
  SHA-256 `6f2216c0a7fab7f851e337373a4228b33f7821c3afe8b06d38083432cc810c42`
- Endpoint-A-only bundle
  SHA-256 `b7f2bdeb043f3f51c5ea072c2007d4cc0e054250cd1957d004e2c60ca0689865`
- beta7 occupied-midphase bundle
  SHA-256 `6dd4695a06c9b3b3c810eba4ae9eb41a6d4990bff0de16d1231dc61cb6a19d6c`
- beta7 endpoint-H/S bundle
  SHA-256 `49be3fc958c0958c0ba8605d47ef665be29b010b4a87ebb3cce8b91cdda2372b`

## 13. 证据索引

主要结果：

- [Endpoint-A A/B metrics](<E:/agent projects/codex/abacus代码检查/results/endpointA_fullband_lowdin_ab_20260727/metrics.json>)
- [大步长 metrics](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/metrics.json>)
- [介电常数窗口结果](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_summary.csv>)
- [吸收谱结果总结](<E:/agent projects/codex/abacus代码检查/analysis/mos2_excitation_absorption_20260731/RESULTS_SUMMARY.md>)
- [HHG metrics](<E:/agent projects/codex/abacus代码检查/results/hhg_alp_20260801/metrics.json>)
- [AlP n32 metrics](<E:/agent projects/codex/abacus代码检查/results/alp_single_n32_fixedocc_analysis_20260802/metrics.json>)
- [初始长时任务 Review packet](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/125_submission_packet_review_20260729.md>)

RT Studio 不可变 Run 记录：

```text
E:\cc projects\abacus-preprocess-project\.abacus-workbench\runs\
```

特别核实：

- `alp_occMid_d10_dt0020_50fs-47955-2026-08-03T174639Z.json`
- `alp_occMid_endHS_da491_dt0020_50fs-47995-2026-08-04T074712Z.json`
- `alp_occMid_endHS_da491_k101010_dt0020_50fs_r1-48050-2026-08-04T162902Z.json`

这三份 Run JSON 分别记录：

```text
47955  COMPLETED 0:0  ended 2026-08-04 13:20:55
47995  COMPLETED 0:0  ended 2026-08-04 23:01:27
48050  COMPLETED 0:0  ended 2026-08-05 17:44:16
```

远端分支已在本次只读检查中用 `git ls-remote` 核对；正式分支指向与第 7 节列出的完整 SHA 一致。

## 14. 自检

- 没有把基线已完整覆盖的 HFX 根因、Endpoint-S 初始发现、full-band Löwdin 初始 99.4% 改善重新冒充新增事实。
- Endpoint-A 早期结果可能与 2026-07-27 交接尾部存在时间重叠，已作为“后期变体证据”处理，没有宣称其版本思想全部首次出现。
- 没有把计划、Review packet 或保存的 Job 当作已提交 Run。
- 已修正 125 r6 runtime 实际回退为 `abacus_std_para` 的矛盾。
- 已把 47955、47995、48050 从“可能完成”更新为调度器核实的 `COMPLETED 0:0`。
- 没有将失败的 47873/47874 当作有效 dt A/B。
- 所有正式代码版本均给出完整 40 位 commit；表中省略号只用于重复展示较长文件 SHA，完整值已在首次出现处或 Run JSON 中提供。未核实项明确标注。
- 没有把 current1 分项开关的“代码继承存在”误写为“每个任务都启用了分项输出”。
- 220 fs 后续目录的正式身份不完整，保留为未完成证据。
- 本报告不自行给出统一 `PASS`。
