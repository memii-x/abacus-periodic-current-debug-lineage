---
thread_id: 019fb11a-527a-79d0-afa4-51be941e0f72
title: "提及至107"
source_turn_id: 019fe1de-4d65-7dc2-877a-b206abace009
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 元数据、可能父任务和分叉点

- 任务标签：`提及至107`
- 源任务 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`（verified）
- 审计方式：完整对话、既有工具输出、本地 Git、WSL 结果目录、RT Studio 持久化 Run/Event 账本；本次未修改任何状态。
- 可能父任务：B-20260727 所代表的周期体系电流调试阶段（inferred，父任务 ID 未核实）。
- 分叉点（verified）：
  - 科学母线已到 `2cab0f7cf` full-band Löwdin。
  - `2cab0f7cf` 后存在两个平行分支：
    - 相干中点 observable：`fcef2d57a → 808eee7ed`
    - Endpoint-A 传播：`bf89b94e6 → 7b6a281c6`
  - 本任务新增工作从 2026-07-28 的 Löwdin 检查降频、WSL 大步长六路测试、107/125 迁移及正式任务开始。

## 2. NEW / REPLICATION / VARIANT

### NEW

1. Löwdin 完整后验验证降频

两条传播分支分别新增：

- Legacy：
  `7b99985c083f657d0b98d881084504bb9d59599a`
- Endpoint-A：
  `28d013be6c9fc552b48fce0a91e6e32e92300403`

引入：

```text
td_lowdin_verify_freq 100
```

语义为：

- `0`：初始 SCF 完整验证；RT 阶段不再完整验证。
- `1`：初始 SCF及每个电子步验证。
- `N`：初始 SCF及每 N 个电子步验证。
- 被选中的电子步内，所有 SCF 迭代、所有 k 点都执行 \(C'^\dagger SC'\)。
- 未验证行：
  `full_post_verified=0`，两个 post 指标为 `nan`，表示“未计算”，不是零误差或失败。
- full-band Löwdin 本身每次照常执行；特征分解、正定性和有限值保护不因降频消失。
- restart 首个传播步不额外强制验证。

主要代码位置：

- `source/source_esolver/esolver_ks_lcao_tddft.cpp`
- `source/source_lcao/module_rt/evolve_elec.cpp`
- `source/source_lcao/module_rt/norm_psi.cpp`
- `source/source_io/module_parameter/read_input_item_tddft.cpp`

2. 正式版本管理规则

建立项目级 [AGENTS.md](<E:/agent projects/codex/abacus代码检查/AGENTS.md>)：

- 正式科学源码必须先 commit、推送 GitHub并核对远端 SHA。
- 生产输出、波函数、二进制不上传源码仓库。
- 125/235 编译因资源或优先级排队时，允许在主节点编译；正式科学计算仍必须通过调度器。

3. 107 完整迁移

新增 GitHub 私有仓库、完整科学谱系、107 构建脚本、bundle、二进制及运行入口。该迁移此前不在 B-20260727 中。

4. RT Studio 后端格式修复

长 INPUT 键曾被渲染成：

```text
td_lowdin_verify_freq100
```

根因是固定宽度格式在键长度达到宽度时没有分隔符。修复提交：

```text
8339db6f2270780aa6f68a9b21f4a5c82d3ee260
fix: render long ABACUS input keys with separator
```

当时记录为 362 个测试通过；本次审计没有重跑。该后端仓库没有配置远端，提交未同步 GitHub。

### REPLICATION

- 在 107 上用相同工具链重建了 `2cab0f7cf` 和 `7b6a281c6`。
- 107 上准备了两份 MoS₂ 正式 A/B 输入和脚本，但这两份原始 2500 步 A/B 没有提交。
- WSL 大步长六路实验在 `dt=0.05/0.08 fs` 上再次确认：full-band Löwdin 对消除电流平台漂移起决定性作用。

### VARIANT

1. MoS₂ 三版本 × 两步长、约 25 fs：

- current1 ledger、无 Löwdin
- Legacy + Löwdin
- Endpoint-A + Löwdin
- `dt=0.05 fs` 和 `0.08 fs`

2. 长时/大步长正式任务：

- AlP：8 个台阶，271 fs
- AlAs：两个方向各 6 个台阶，220 fs
- MoS₂：0.0384 fs 阶跃脉冲，约 25 fs 吸收谱传播
- 125 承担 7 个主要任务，107 承担 3 个更大步长任务。

3. MPI/OpenMP 布局测试：

- AlP/AlAs k888：最终选 `32 MPI × 2 OpenMP`
- MoS₂ k881：最终选 `4 MPI × 16 OpenMP`

## 3. CORRECTION / CONTRADICTION

1. 传播路线曾被误说成“Endpoint-A + 相干中点电流 + Löwdin”。最终纠正为：

- Endpoint-A 只改变传播层矢势时间层；
- full-band Löwdin保留；
- 电流 observable 不改；
- 相干中点 `808eee7ed` 是另一独立分支，没有混入最终 Endpoint-A 测试。

2. 最初为 `dt=0.05/0.08 fs` 都安排 2500 步，没有保持总物理时间一致。随后纠正为：

- `0.05 fs × 500 = 25 fs`
- `0.08 fs × 313 = 25.04 fs`

3. “所有任务放到 125”被用户纠正为“大部分放到 125，一部分放到 107”。最终为 7+3。

4. MoS₂ 的 235 候选目录只用于确认算例类型。正式结构改为旧 current-debug STRU：

```text
STRU SHA-256:
da2632d7cec6da3e572cf50f7191615406ce3098db06016d44a762deecd145c0
```

5. 最终 k 网格为：

- AlP、AlAs：`8×8×8`
- MoS₂：`8×8×1`

6. `prepare_107_review.json` 是旧准备态，其中仍有 `td_lcut1/2` 和较小的 `out_freq_td`。最终任务已：

- 删除 `td_lcut1`
- 删除 `td_lcut2`
- 将 `out_freq_td` 设为总电子步数

因此不能把旧 JSON 当作最终 INPUT 证据，应以 Run 账本中的最终 SHA 为准。

7. 初期报告的 10 个任务状态是 queued/running；现有 RT Studio 持久化账本已经记录终态，终态应覆盖早期实时状态。

## 4. 实际运行

### 4.1 WSL MoS₂ 大步长六路数据

服务器均为本地 WSL Ubuntu-22.04，无调度器 Job ID。

| 方法、步长 | commit | binary SHA-256 | INPUT SHA-256 | 状态/关键指标 |
|---|---|---|---|---|
| ledger、0.05 | `69251a36be34de0674046bc5047a46d7b3eb345d`（binary 路径推定） | `da938e03dea5c967b581050d7d0dc4d9bf8b3ee8b849a97ad822dc0741f2b07d` | `e315fbcfaa871a7fc2ee382e55a248b0eed550a050f70013d57a8fe5407f3077` | exit 0；分析前25 fs |
| Legacy+Löwdin、0.05 | `7b99985c083f657d0b98d881084504bb9d59599a` | `4d06385f636412801602e6c44639ac1640b958171afbb49c74f3f929f2768ebc` | 同上 | 已有856点；exit code 未记录；分析前500点 |
| Endpoint-A+Löwdin、0.05 | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `23b5af9c3e076140e70e85f2fa3b42120c18d49868848a595be3c6e715de6f7f` | `70518d988df1fcb5b9d36ea484ddb4d553c26e6e1f18236c99eca7ebf4120d88` | exit 0，500步 |
| ledger、0.08 | `69251a36be34de0674046bc5047a46d7b3eb345d`（推定） | `da938e03…b07d` | `6e63c68101aed8581a81ba245ddb23d4964c9d0e13d9b7d79b4df5a87fcad6fc` | exit 0，313步 |
| Legacy+Löwdin、0.08 | `7b99985c083f657d0b98d881084504bb9d59599a` | `4d06385f…8ebc` | 同上 | exit 0，313步 |
| Endpoint-A+Löwdin、0.08 | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `23b5af9c…6f7f` | 同上 | exit 0，313步 |

结果路径统一位于：

```text
/home/zya/abacus-runs/<上表目录名>
```

核心结果：

| 方法 | dt | shift/peak | \(J_y\) 与缩放 \(dP_y/dt\) 相关系数 |
|---|---:|---:|---:|
| 无 Löwdin | 0.05 | 0.812615 | 0.789600 |
| Legacy+Löwdin | 0.05 | 0.0022389 | 0.9999444 |
| Endpoint-A+Löwdin | 0.05 | 0.0022232 | 0.9999442 |
| 无 Löwdin | 0.08 | 0.697730 | 0.544341 |
| Legacy+Löwdin | 0.08 | 0.0072174 | 0.9998259 |
| Endpoint-A+Löwdin | 0.08 | 0.0071805 | 0.9998241 |

相对无 Löwdin，平台 shift 降幅约：

- `dt=0.05 fs`：99.72%
- `dt=0.08 fs`：98.97%

Endpoint-A 与 Legacy+Löwdin 的差异远小于是否采用 Löwdin 的差异。

平台窗口介电常数：

| 方法 | dt=0.05 fs | dt=0.08 fs |
|---|---:|---:|
| 无 Löwdin | 3.1255616 | 3.1406087 |
| Legacy+Löwdin | 3.1228016 | 3.1281498 |
| Endpoint-A+Löwdin | 3.1228006 | 3.1281489 |

同一步长下两个 Löwdin 传播版本的介电常数差约 \(10^{-6}\)；窗口峰峰波动约 \(5.7\text{–}6.3\times10^{-4}\)。

### 4.2 125 最终 r6 正式任务

共同源码：

```text
commit:
7b99985c083f657d0b98d881084504bb9d59599a

binary:
/public/home/hlx/zya/opt/abacus-patched/current1-legacy-lowdin-verify-frequency-f086-20260729/bin/abacus_current1_legacy_lowdin_verify_frequency_f086_7b99985c0_125

binary SHA-256:
1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a
```

| Job ID | 任务 | INPUT SHA-256 | 远端目录 | 终态 |
|---:|---|---|---|---|
| 47699 | AlP dt0.05、271 fs | `5180687b33ed14b887015217fffb22cd50d2edc2c74c6090927ff3fa049ef4fb` | `/public/home/hlx/zya/work/alp_k888_dt0050_big271_125_r6` | COMPLETED `0:0` |
| 47700 | AlAs dt0.01、220 fs | `1ceba1cf4f7fdf7bf6e06bb9c2a038eb23d632468b12530af138907df1c28532` | `/public/home/hlx/zya/work/alas_k888_dt0010_long220_125_r6` | FAILED；步8735，MPI SIG9 |
| 47701 | AlAs dt0.05、220 fs | `0c1f92cf84dfdc85817a6884f64e7f94544def370b1d3b1ba014705baa19f67a` | `/public/home/hlx/zya/work/alas_k888_dt0050_big220_125_r6` | COMPLETED `0:0` |
| 47702 | MoS₂ dt0.0024、25 fs | `1448f3eaf6254c465f096d1c97372eddf9af0d675e9add97b177df3b0a86b756` | `/public/home/hlx/zya/work/mos2_k881_dt00024_abs25_125_r6` | COMPLETED `0:0` |
| 47703 | MoS₂ dt0.0048、25 fs | `3c58bc9e7229aed4247f3cb9c641383abc29780c56657a6372bd8be7d01265ff` | `/public/home/hlx/zya/work/mos2_k881_dt00048_abs25_125_r6` | COMPLETED `0:0` |
| 47704 | MoS₂ dt0.0096、25 fs | `ad4ff992ae25d34b0b612d0ddb9001ba7e131655e3a336a0dfeef8117abfff9c` | `/public/home/hlx/zya/work/mos2_k881_dt00096_abs25_125_r6` | COMPLETED `0:0` |
| 47705 | AlP dt0.02、271 fs | `8ee4913239211cb98573ebbe47acd8e2ce000f9dc65918bb4865e31aaaa3d2c3` | `/public/home/hlx/zya/work/alp_k888_dt0020_long271_125_r6` | FAILED；步9548，MPI SIG9 |

两个 125 失败任务均有：

```text
ABACUS_RUN_EXIT code=255
scheduler exit=127:0
KILLED BY SIGNAL: 9
```

更具体的系统终止原因未核实，不能直接归因于科学算法。

### 4.3 107 最终正式任务

共同源码 commit：

```text
7b99985c083f657d0b98d881084504bb9d59599a
```

二进制路径：

```text
/home/scc/sa25038033/opt/abacus-patched/current1-legacy-lowdin-verify-frequency-f086-20260728/bin/abacus_current1_legacy_lowdin_verify_frequency_f086_7b99985c0_107
```

该二进制报告 `v3.11.0-beta.2`；SHA-256 未核实。

| Job ID | 任务 | INPUT SHA-256 | 远端目录 | 终态 |
|---:|---|---|---|---|
| 29281 | AlP dt0.08、271 fs | `d83dca95e92385d78701cfea45eb2f3fc97bcf51f27be8a5007e7cc667d0c593` | `/home/scc/sa25038033/work/alp_k888_dt0080_big271_107_r2` | COMPLETED `0:0` |
| 29282 | AlAs dt0.08、220 fs | `dd1d2a9c9bcb14725f7e01fbe2d8acbc2c14a53bc6885323def6b2dd5f306a9a` | `/home/scc/sa25038033/work/alas_k888_dt0080_big220_107_r2` | NODE_FAIL，步810 |
| 29283 | MoS₂ dt0.0192、约25 fs | `bb882f1b24a44533f66349ecb8a9062f9de57192d63a9cba5669165a6b3cead5` | `/home/scc/sa25038033/work/mos2_k881_dt00192_abs25_107_r2` | NODE_FAIL，步372 |

29282、29283 均明确记录：

```text
CANCELLED ... DUE TO NODE FAILURE
```

属于平台节点故障证据，不能视为算法发散。

### 4.4 编译与性能任务

- 107 双版本构建：Job `28429`，COMPLETED。
- 107 `7b99985c0` 构建：Job `28570`，COMPLETED。
- 125 构建：
  - `47682`：因 `set -u` 与 `/etc/profile` 的 `HISTCONTROL` 冲突失败。
  - `47683`：编译完成但安装脚本错误地寻找 `build/abacus`；实际文件为 `abacus_std_para`。之后在125主节点核验源码后手动安装。
- 125 初次正式 r5：Job `47684–47690`，因并行布局过慢而全部取消。
- AlP 布局测试：`47691–47694`，取样后主动取消。
- MoS₂ 布局测试：`47695–47698`，取样后主动取消。

性能结果：

| 体系 | 布局 | 约每电子步 |
|---|---|---:|
| AlP k888 | 4×16 | 12.3 s |
|  | 8×8 | 10.8 s |
|  | 16×4 | 10.7 s |
|  | 32×2 | 8.9 s，稳定段约6.6 s |
| MoS₂ k881 | 4×16 | 2.79 s |
|  | 8×8 | 3.20 s |
|  | 16×4 | 4.33 s |
|  | 32×2 | 4.76 s |

## 5. 代码版本与远端核对状态

GitHub：

```text
git@github.com:memii-x/abacus-periodic-current-debug-lineage.git
```

已实时用 `git ls-remote` 核对：

| 分支 | 完整 SHA | 远端状态 |
|---|---|---|
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` | 本地=远端 |
| `codex/current1-lowdin-verify-frequency-f086-20260728` | `28d013be6c9fc552b48fce0a91e6e32e92300403` | 本地=远端 |
| `main` | `70f5df450f2ad2620ebc8689d22c1526264de870` | 本地历史点=当前远端 main |

科学仓库当前工作树 clean，但当前检出的是后续文档分支：

```text
docs/research-dialogue-ledger-20260805
```

107 已核实的旧迁移二进制：

- `2cab0f7cff3ea80300a9e5629fde7407318bfc83`
  - SHA：`520114258a602bf011eab4cd8ff3052cd6d78408c65d731fae087dd51a6ae4b8`
- `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52`
  - SHA：`8328a5555f6573358e29d87dedfe0c1a6d1264f44aa78505664ae88734db3b18`

完整 bundle：

```text
/home/scc/sa25038033/opt/abacus-patched/packages/abacus-periodic-current-debug-lineage.git.bundle
SHA-256:
d8ae6fef629df3bbf1411fba0c77261882291c673d81d5c26fe58b27a59b0e4c
```

RT Studio 后端提交 `8339db6…` 没有远端；当前后端工作树还含后续 dirty 修改，不能把当前目录整体当作该提交的 clean 快照。

## 6. 方案及状态

| 方案 | 状态 |
|---|---|
| 两条传播分支增加 `td_lowdin_verify_freq` | completed |
| 默认值设为100 | completed |
| restart 首步额外强制验证 | rejected |
| WSL 三版本×两步长25 fs比较 | completed |
| 多窗口介电常数拟合 | completed |
| 原始107 Legacy/Endpoint-A 2500步正式A/B | deferred，未提交 |
| 125七任务 r4 Review Packet | completed as review；后被最终r6替代 |
| 125 r5 正式提交 | abandoned/cancelled，原因是并行布局过慢 |
| 125 MPI/OpenMP基准测试 | completed as sampling；作业随后主动取消 |
| 125 r6七任务 | submitted；5 completed，2 failed |
| 107三个大步长任务 | submitted；1 completed，2 node-failed |
| 107初次提交 | blocked，TOTP环境未安全注入 |
| 107后续提交 | completed |
| 自动化完成后关机 | abandoned/未执行；自动监控因额度没有触发 |
| 将所有任务迁到125 | rejected；最终为125主、107补充 |
| 直接使用235候选MoS₂结构 | rejected |

## 7. 新知识与结论演化

1. 大步长六路结果把“传播时间层”和“正交性约束”的作用进一步分开：

- 是否采用 full-band Löwdin 决定电流漂移是否从 \(O(1)\) 降到 \(10^{-3}\text{–}10^{-2}\) 相对峰值。
- Legacy 与 Endpoint-A 在相同 Löwdin 约束下非常接近。
- 因而截至该阶段，Endpoint-A 不是消除平台偏移的主因；full-band Löwdin 才是强主因。

2. 大步长下 Löwdin 版本仍保持：

\[
J_y \approx \alpha\,\frac{dP_y}{dt},
\]

相关系数仍达到 `0.99982–0.99994`。无 Löwdin 版本下降到 `0.54–0.79`。

3. 介电常数的平台窗口波动显示：

- 两个 Löwdin 传播版本在相同步长下几乎不可区分。
- 从 `dt=0.05` 到 `0.08 fs` 仍存在约0.17%的离散化变化。
- 无 Löwdin 的步长差异约0.48%，且电流自洽性明显更差。

4. 对角/非对角 overlap 误差的历史工具输出显示，大步长会显著加速 pre-Löwdin 误差增长：

- `dt=0.02 fs`：约 `diag 1.73e-9`、`offdiag 3.70e-9`
- `dt=0.05 fs`：约 `diag 4.34e-6`、`offdiag 5.75e-6`
- 周期验证后的 post 值恢复至约 `1e-14–1e-15`

对应原始输出路径未核实，因此这些数值保留为对话工具证据，不升级为独立文件证据。

5. 对长时计算，效率并不能仅由“单次 SCF 迭代约2秒”估计。每电子步包含多次 SCF 迭代、完整 k 点循环和输出成本；错误的 MPI/OpenMP 布局可造成数倍总时长差异。

6. 107 的两个正式失败任务是明确的节点故障；125 两个长时失败任务是 SIG9。两类失败均不能用于否定传播算法稳定性。

## 8. 失败、负结果、未完成事项

1. 125：

- AlAs dt0.01 在8735步被 SIG9 杀死。
- AlP dt0.02 在9548步被 SIG9 杀死。
- 需要从重启点续算还是重新提交，当前任务未完成决定。
- SIG9 的平台层原因未核实。

2. 107：

- AlAs dt0.08、MoS₂ dt0.0192 因同一节点 `anode01` 故障终止。
- 尚未重试。

3. 107 verify-frequency 二进制 SHA-256 未核实。

4. WSL Legacy+Löwdin dt0.05 目录有856个电流点，但没有 `exit.code` 和 `finished_at.txt`；只有前500点进入25 fs比较。

5. 原始107 Legacy/Endpoint-A 2500步 A/B 从未提交，只有构建和脚本。

6. RT Studio 后端暴露的问题：

- Review Packet 准备会持久化候选 Job，放弃 packet 不自动清理候选。
- 没有批量 `start-new-run`，七个任务只能逐个提交。
- `StructuredPatchFamily` 当时不支持 INPUT 删除项。
- 运行时注册允许在远端二进制存在性未预检时进入 review。
- 提交脚本生成器曾把125资源参数硬编码到107。
- 已取消 Job 不能直接清除 scheduler ID 后重提，只能创建 r6。
- 远程连接出现过 ConnectionReset，重试才成功。
- 107 的 TOTP 交互造成重复输入和连接中断；需要安全的凭据注入或挑战机制。
- 默认 `1 MPI × 64 OpenMP` 不适合 k 点丰富体系，后端缺少布局预警。

7. 对话中曾出现敏感 TOTP 种子。本摘要刻意不复制、不保存、不索引该值；建议按用户原计划轮换。

## 9. 可复用资产和证据索引

### 科学分析

- [六路分析脚本](<E:/agent projects/codex/abacus代码检查/analysis/analyze_mos2_bigdt_25fs_sixway.py>)
- [介电常数拟合脚本](<E:/agent projects/codex/abacus代码检查/analysis/fit_mos2_plateau_dielectric_sixway.py>)
- [介电窗口绘图脚本](<E:/agent projects/codex/abacus代码检查/analysis/plot_mos2_dielectric_windows.py>)
- [六路数据指标](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dataset_metrics.csv>)
- [同一步长方法差异](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/same_dt_method_metrics.csv>)
- [跨步长差异](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/cross_dt_metrics.csv>)
- [介电常数汇总](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_summary.csv>)
- [各窗口介电常数](<E:/agent projects/codex/abacus代码检查/analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_window_values.csv>)

### 提交与迁移

- [125提交前审查记录](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/125_submission_packet_review_20260729.md>)
- [107旧准备参数](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/prepare_107_review.json>)：仅可作历史草案，不是最终INPUT。
- [125旧准备参数](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/prepare_125_review.json>)
- [125构建脚本](<E:/agent projects/codex/abacus代码检查/analysis/rt_longtime_review_sources/build_125_7b99985c0.sbatch>)
- [107测速检查脚本](<E:/agent projects/codex/abacus代码检查/analysis/benchmarks/107-alas-speed/inspect-107.ps1>)
- [107 API启动脚本](<E:/agent projects/codex/abacus代码检查/analysis/rt-studio/start-api-107.ps1>)
- [科学仓库工作副本](<E:/agent projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage>)

### RT Studio 原始账本

```text
E:\cc projects\abacus-preprocess-project\.abacus-workbench\runs
E:\cc projects\abacus-preprocess-project\.abacus-workbench\events
E:\cc projects\abacus-preprocess-project\.abacus-workbench\monitor
```

这些账本提供 Job ID、INPUT SHA、远端目录、终态、退出码及失败上下文。

## 10. 与基线的逐项覆盖映射

| B-20260727 已覆盖项 | 本任务处理 |
|---|---|
| HSE/sHG 输入密度逆相位根因与A/B | 无新增；未重复展开 |
| current1 物理算符分项账本 | 无代码新增；仅作为无Löwdin母版本复用 |
| legacy 中点 S / 简单密度平均 | 无新增 |
| Endpoint-S 归一化 | 无新增 |
| 占据分块诊断 | 无新增 |
| full-band Löwdin 数学原理和首次A/B | 基线已覆盖；本任务只新增验证降频、大步长复核和服务器运行 |
| Endpoint-A + full-band Löwdin | 算法本身基线已覆盖；本任务新增平行分支关系澄清、大步长变体及107迁移 |
| 截至2026-07-27版本谱系 | 已覆盖；本任务新增 `7b99985c0`、`28d013be6`、GitHub同步和107/125身份 |
| 截至2026-07-27测试 | 已覆盖；本任务新增7月28日起的六路25 fs、介电拟合、布局基准和10个正式任务 |
| 传播bug与电流observable的层级区分 | 基线已有主体；本任务新增“Endpoint-A未改observable”的纠正证据 |

因此本任务不是“无新增”。新增集中于：

- Löwdin 后验验证降频；
- 大步长稳定性和介电窗口数据；
- GitHub正式化及107迁移；
- 125/107长时任务身份、终态和失败证据；
- RT Studio运行管理缺陷。

## 11. 自检

- 未修改文件、Git、服务器任务、Review Packet或外部状态。
- 未启动、重启、取消任何计算。
- 完整 SHA 均来自 Git 或持久化 Run 证据；无法核实的项目已明确写“未核实”。
- 区分了草案 Review Packet、实际应用后的 INPUT 和真实 scheduler Run。
- 区分了科学失败、主动取消、节点故障和系统 SIG9。
- 未复制或泄露对话中的 TOTP 种子。
- 未把 `808eee7ed` 与 `7b6a281c6` 写成线性继承关系。
- 未将后续终态误写成对话早期的 queued/running 状态。
- 未自行给出摘要 PASS 判定。
