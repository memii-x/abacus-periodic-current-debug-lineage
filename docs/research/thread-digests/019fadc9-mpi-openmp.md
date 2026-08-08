---
thread_id: 019fadc9-d69a-7731-ad23-f3e356d4691a
title: "mpi,openmp答疑分支"
source_turn_id: 019fe1da-eada-7f32-9847-54577f00f061
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`mpi,openmp答疑分支`
- 目标任务 ID：`019fadc9-d69a-7731-ad23-f3e356d4691a`，**verified**
- 发起本次提取的协调任务：`019fcd88-6701-72e3-91d5-6b9b528feb58`，**verified**
- 原始会话文件：[rollout JSONL](C:/Users/15425/.codex/sessions/2026/07/29/rollout-2026-07-29T20-11-53-019fadc9-d69a-7731-ad23-f3e356d4691a.jsonl)
- 科学分支开始时间：约 2026-07-29 20:16 CST，**verified**
- 可能父任务：`019f9973-6c7b-70e3-bba0-bafc2ba97b40`（电流调试主任务），**inferred**
- 推断依据：
  - 本任务包含与该任务一致的长历史；
  - 分叉后第一个独立问题是“为什么 Löwdin 小矩阵仍占 10%–40%”；
  - 系统未提供明确 `parent_thread_id`，因此不能标成 verified。
- 建议分叉点：125 上完成 AlP/MoS₂ MPI×OpenMP 短测速，并按最优布局重新提交 r6 之后。

## 2. NEW：新增事实

相对 B-20260727，本任务新增的主要内容不是新的电流根因，而是性能、活动带和自洽约束边界：

1. 完成了两种不同 k 点规模体系的混合并行测速：
   - AlP：512 k 点；
   - MoS₂：64 k 点；
   - 每个体系测试 4×16、8×8、16×4、32×2。
2. 并行最优点强烈依赖体系：
   - AlP 整体最快为 32 MPI × 2 OpenMP；
   - MoS₂ 整体最快为 4 MPI × 16 OpenMP。
3. AlP 原 1×64 极慢的主要原因不是 Löwdin 本身，而是 Berry 极化、电流及逐步后处理没有充分利用 k 点 MPI 并行。
4. Löwdin 中真正的小矩阵本征分解不是主要成本。主要成本来自：
   - \(SC\)；
   - \(C^\dagger SC\)；
   - \(CM^{-1/2}\)；
   - 根进程收集、串行 `zheev`、再分发；
   - 每 k 点、每 SCF 迭代重复执行。
5. 对固定整数占据绝缘体，严格零占据轨道不直接贡献
   \[
   P=CFC^\dagger
   \]
   ，也不是表达激发所必需的独立传播轨道。
6. 核实了当前 SCF 顺序：最后一次迭代先正交化 \(C\)，再用正交化后的 \(C\) 构造密度，最后才检查 `drho`。不存在“先宣布密度收敛，再正交化却不复查密度”的边界错误。
7. 形成了两份正式汇报文档及其写作规格。

其中并行作业是分叉前父任务运行、本分支继续解释和统计的证据，不能误写成本分支新提交的作业。

## 3. REPLICATION：独立重复验证

- 未对 B-20260727 的电流根因重新做独立科学复现。
- 并行分解的数值不变性得到重复验证：
  - 同体系、相同输入、相同源码，仅改变 MPI×OpenMP；
  - 共同第 30 步主方向电流绝对差约 \(10^{-17}\)；
  - 未发现并行布局改变科学结果。
- AlP 和 MoS₂ 都表明混合并行布局影响性能，但最优布局不同。这是对“必须按体系测速”的跨体系重复支持，不是相同最优布局的重复。
- 全带 Löwdin 每轮正交化、按 100 电子步完整 post 检查的安全性沿用了此前约 133.7 万次通过记录；本短测速未到第 100 个传播步，因此没有新增周期 post 检查样本。

## 4. VARIANT：新版本、参数或体系变体

### 并行变体

- 4 MPI × 16 OpenMP
- 8 MPI × 8 OpenMP
- 16 MPI × 4 OpenMP
- 32 MPI × 2 OpenMP
- AlP 另有 1×64 的近似历史参考，但不是与短测速完全同 INPUT 的严格受控点。

### 体系变体

- AlP：
  - \(8\times8\times8\) k 网格；
  - \(N_{\rm local}=136\)；
  - `NBANDS=42`；
  - `td_dt=0.02 fs`。
- MoS₂：
  - \(8\times8\times1\) k 网格；
  - \(N_{\rm local}=53\)；
  - `NBANDS=23`；
  - `td_dt=0.0048 fs`。

### 算法候选变体

仅提出、未在本任务实现：

- SCF 保留完整 `NBANDS`，RT 只传播活动占据带；
- `td_propagated_bands all|occupied`；
- `td_lowdin_scope all|active`；
- 金属按非零分数占据阈值和缓冲带选择活动空间。

## 5. CORRECTION/CONTRADICTION

本任务对既有叙述作了以下修正：

1. **“未占据带是表示激发必需的”——修正。**

   对固定占据的封闭体系 RT-TDDFT，激发表现为已占据时间依赖轨道在 AO/初始本征态空间中的演化；不必把初始零占据态也作为独立轨道传播。

2. **“全带 Löwdin 混合未占据态，所以人为改变正确密度”——撤回。**

   当前 Löwdin 在 SCF 和 RT 自洽迭代内部执行。正交化后的系数参与密度、哈密顿量和下一轮迭代。最终结果是满足正交约束的自洽固定点，不能把某次中间迭代的密度变化称为对“正确 legacy 解”的扰动。

3. **“全带与占据子空间正交化是正确/错误之分”——修正。**

   两者是约束范围和成本的差异。全带约束整个被求解和传播的轨道框架；活动空间方案只约束参与密度和传播的子空间，仍需 A/B 验证。

4. **“10%–40% 来自小矩阵 `zheev` 太慢”——修正。**

   `zheev` 只是整个 Löwdin 链路的一部分，矩阵乘法、通信、重复次数和后验证才是主要成本来源。

5. **“AlP 1×64 慢主要是正交化”——否定。**

   该布局中主要瓶颈是非 SCF/后处理，估算约 18.26 s/电子步；Löwdin 约 0.607 s/SCF。

未发现与 B-20260727 已确认的两层传播态根因相冲突的新证据。

## 6. 实际运行表

所有严格短测速均使用：

- 源码 commit：`7b99985c083f657d0b98d881084504bb9d59599a`
- 二进制 SHA-256：`1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`
- 服务器：125
- 每作业总 CPU：64
- 唯一改变变量：MPI×OpenMP 分解
- 状态：获得足够稳定段后人为取消，不是科学崩溃。

### AlP，512 k 点

固定 INPUT SHA-256：

`31b3a5b6b553d94909f35630faf376d703b2bd057bc8a4ec17d8fff7bbd2e224`

| Job ID | 布局 | 结果路径 | Löwdin/SCF | SCF迭代 | 完整电子步 | 后处理估算 | 状态 |
|---:|---:|---|---:|---:|---:|---:|---|
| 47691 | 8×8 | `/public/home/hlx/zya/work/alp_k888_dt0020_bench_mpi8_omp8_125` | 0.644 s | 3.213 s | ≈7.45 s | ≈4.24 s | 约31步后取消 |
| 47692 | 16×4 | `/public/home/hlx/zya/work/alp_k888_dt0020_bench_mpi16_omp4_125` | 0.890 s | 4.080 s | ≈7.45 s | ≈3.37 s | 约31步后取消 |
| 47693 | 32×2 | `/public/home/hlx/zya/work/alp_k888_dt0020_bench_mpi32_omp2_125` | 0.727 s | 3.671 s | **≈6.70 s** | ≈3.03 s | 约36步后取消 |
| 47694 | 4×16 | `/public/home/hlx/zya/work/alp_k888_dt0020_bench_mpi4_omp16_125` | 0.872 s | 3.869 s | ≈10.1 s | ≈6.2 s | 约33步后取消 |

证据完整性：高。RT Studio 状态、INPUT、本地脚本、远端日志、Slurm Job ID 和稳定段统计均存在；“后处理”是差分估算，不是 ABACUS 原生 `after_scf` 计时项。

### MoS₂，64 k 点

固定 INPUT SHA-256：

`d767204e947a8facfcb0f27dd61716e4c619ec54b87195d2a869ce6464e72202`

| Job ID | 布局 | 结果路径 | Löwdin/SCF | 单次SCF | SCF次数/步 | 完整电子步 | 后处理估算 | 状态 |
|---:|---:|---|---:|---:|---:|---:|---:|---|
| 47695 | 4×16 | `/public/home/hlx/zya/work/mos2_k881_dt00048_bench_mpi4_omp16_125` | **0.0369 s** | **0.188 s** | 13.42 | **≈2.61 s** | ≈0.08 s | 约70步后取消 |
| 47696 | 8×8 | `/public/home/hlx/zya/work/mos2_k881_dt00048_bench_mpi8_omp8_125` | 0.0404 s | 0.213 s | 13.52 | ≈3.00 s | ≈0.12 s | 约60步后取消 |
| 47697 | 16×4 | `/public/home/hlx/zya/work/mos2_k881_dt00048_bench_mpi16_omp4_125` | 0.0450 s | 0.284 s | 13.66 | ≈3.94 s | ≈0.07 s | 约45步后取消 |
| 47698 | 32×2 | `/public/home/hlx/zya/work/mos2_k881_dt00048_bench_mpi32_omp2_125` | 0.0448 s | 0.284 s | 13.65 | ≈4.07 s | ≈0.19 s | 约41步后取消 |

证据完整性：高，后处理列同样属于稳定段墙钟差分估算。

### 1×64 历史参考

| 项目 | 内容 |
|---|---|
| Job ID | 47684 |
| 路径 | `/public/home/hlx/zya/work/alp_k888_dt0020_long271_125_r5` |
| INPUT SHA-256 | `8ee4913239211cb98573ebbe47acd8e2ce000f9dc65918bb4865e31aaaa3d2c3` |
| 指标 | Löwdin 0.607 s；SCF 2.348 s；完整步20.61 s；非SCF约18.26 s |
| 状态 | 运行约2:23:55后取消 |
| 证据完整性 | 中：对话记录为1×64，但本地提交脚本后来被32×2版本覆盖；不能仅凭现存脚本复原原始布局 |

### 测速后重新提交的正式 r6

这些任务在答疑分支开始前已经提交；本分支只继承其记录。

| Job ID | 任务 | 布局 | INPUT SHA-256 | 分支结束时 | 后续调度状态 |
|---:|---|---:|---|---|---|
| 47699 | AlP dt=0.05 | 32×2 | `5180687b33ed14b887015217fffb22cd50d2edc2c74c6090927ff3fa049ef4fb` | RUNNING | COMPLETED，18:59:00 |
| 47700 | AlAs dt=0.01 | 32×2 | `1ceba1cf4f7fdf7bf6e06bb9c2a038eb23d632468b12530af138907df1c28532` | RUNNING | Slurm FAILED 127，MPI 计算步完成 |
| 47701 | AlAs dt=0.05 | 32×2 | `0c1f92cf84dfdc85817a6884f64e7f94544def370b1d3b1ba014705baa19f67a` | PENDING | COMPLETED，20:17:37 |
| 47702 | MoS₂ dt=0.0024 | 4×16 | `1448f3eaf6254c465f096d1c97372eddf9af0d675e9add97b177df3b0a86b756` | PENDING | COMPLETED，07:11:42 |
| 47703 | MoS₂ dt=0.0048 | 4×16 | `3c58bc9e7229aed4247f3cb9c641383abc29780c56657a6372bd8be7d01265ff` | PENDING | COMPLETED，03:40:47 |
| 47704 | MoS₂ dt=0.0096 | 4×16 | `ad4ff992ae25d34b0b612d0ddb9001ba7e131655e3a336a0dfeef8117abfff9c` | PENDING | COMPLETED，01:51:47 |
| 47705 | AlP dt=0.02 | 32×2 | `8ee4913239211cb98573ebbe47acd8e2ce000f9dc65918bb4865e31aaaa3d2c3` | PENDING | Slurm FAILED 127，MPI 计算步完成 |

上述 r6 均使用同一 `7b99985c...` 二进制。后续终态来自任务结束后的只读调度记录，不应倒写成答疑分支当时已知状态。

## 7. 代码版本

### 科学运行版本

- 分支：`codex/current1-legacy-lowdin-verify-frequency-f086-20260728`
- commit：`7b99985c083f657d0b98d881084504bb9d59599a`
- 父提交：`18cd9f3d675471a3f5efe112e354a1b776c6eec6`
- 根科学父版本：`2cab0f7cff3ea80300a9e5629fde7407318bfc83`
- 修改：
  - 增加 `td_lowdin_verify_freq`；
  - 默认每100电子步执行完整 post-Löwdin 验证；
  - 正交化仍每次 SCF 执行；
  - 未验证行写 `nan` 和 `full_post_verified=0`；
  - 保留每次的 NaN/Inf、特征分解和正定性安全检查。
- 测试：输入解析测试、`norm_psi` 测试及正式 MoS₂ 运行。
- 推送：本地与 `origin/codex/current1-legacy-lowdin-verify-frequency-f086-20260728` 均指向同一完整 SHA，**已核对**
- 正式使用：是，用于上述 benchmark 和 r6。

### 本任务生成的文档版本

分支：`docs/rt-tddft-current-debug-report-20260729`

| commit | 内容 | 推送状态 |
|---|---|---|
| `09cc81bd5427734fb58cb08f5bb96017c15a1a53` | 汇报文档写作规格 | 当时已推送并核对 |
| `7c0929a72b813d6fcadad1fa9661b210b01d2742` | 加入 observable 审查层 | 当时已推送并核对 |
| `0aecdb71b38f9d682971fb70d9618dcdf02b781a` | 两份正式技术/结果文档 | 当时已推送并核对 |
| `6b596d8741dc59209b02d076961f163e5ac3713c` | VS Code 兼容的数学公式格式 | 推送获 GitHub 接受；独立远端 SHA 复核因443超时未完成 |

当前提取过程中未修改任何代码、文档或 Git 状态。

### 后续但不属于本任务的实现

`9d50879e110a76fe9c94a6e06e5b40a9fd63ff8e` 和
`1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`

后来实现并完善了 f086 分布式 Löwdin。这是本任务性能分析之后的独立代码工作，不能记为本答疑分支已完成成果。

## 8. 提出过的方案

| 方案 | 状态 | 停止原因/重启条件 |
|---|---|---|
| AlP 四种 MPI×OMP 测速 | completed | 32×2整体最快 |
| MoS₂ 四种 MPI×OMP 测速 | completed | 4×16整体最快 |
| 按最优布局重新提交正式任务 | completed（提交层面） | 已获 Job ID |
| 分布式 Löwdin 本征求解，消除根进程收集/串行 `zheev` | mentioned/planned | 本任务未实现；后续独立分支完成 |
| SCF `NBANDS` 与 RT 传播带数分离 | planned/deferred | 需新增输入语义及 restart/数据结构处理 |
| 绝缘体只传播整数占据带 | planned/deferred | 需与全带版本做电流、极化、能量和长时稳定性 A/B |
| 金属传播全部显著分数占据态并加缓冲带 | mentioned | 需先验证 `wg` 阈值、丢失电子数和带交叉 |
| `td_lowdin_scope active` | mentioned/deferred | 需确认 OO、OU 块和强激发行为 |
| 金属正交化后同步变换完整占据矩阵 | mentioned | 算法复杂度较高，未实施 |
| SCF 即将收敛时强制完整 post 检查 | deferred | 既有约133.7万次检查均通过，当前不是必要闭环 |
| 两份正式汇报文档 | completed | 已提交；末次格式提交远端独立复核未完成 |

## 9. 新知识

### Löwdin 复杂度

对于

\[
C\in\mathbb C^{N_{\rm local}\times N_{\rm band}},
\qquad
S\in\mathbb C^{N_{\rm local}\times N_{\rm local}},
\]

完整流程是：

\[
Y=SC,\qquad
M=C^\dagger Y,\qquad
C'=CM^{-1/2}.
\]

总成本近似为：

\[
O(N_{\rm local}^2N_{\rm band})
+2O(N_{\rm local}N_{\rm band}^2)
+O(N_{\rm band}^3).
\]

因此不能只根据 \(N_{\rm band}\times N_{\rm band}\) 的本征问题判断成本。

AlP 的规模估算：

\[
N_{\rm local}=136,\quad N_{\rm band}=42,\quad N_k=512.
\]

单 k 点约有：

- \(SC\)：776832 个规模单位；
- \(C^\dagger SC\)：239904；
- \(CM^{-1/2}\)：239904；
- \(42^3\)：74088。

小矩阵本征分解只占算术规模的一小部分。

### 空带与激发

固定占据的 RT 密度为：

\[
P(t)=C_{\rm occ}(t)F_{\rm occ}C_{\rm occ}^\dagger(t).
\]

激发由 \(C_{\rm occ}(t)\) 在完整 AO 空间中的变化承载，不要求同时传播初始零占据轨道。空带仍可能服务于：

- 初始 SCF；
- 费米能级和展宽；
- DOS、能带和激发人口投影；
- 统一容器、restart 和通用算法。

### 金属

初始占据由能量、电子数、费米能级和展宽决定：

\[
f_{n\mathbf k}
=
g\!\left(\frac{\mu-\varepsilon_{n\mathbf k}}{\sigma}\right).
\]

RT 阶段保持初始 `wg`，不会每电子步按瞬时能量重新热填充。金属活动空间必须包含所有不可忽略的分数占据态，而不能简单截取固定条数。

### 自洽约束

实际迭代链为：

\[
\rho_{\rm in}
\rightarrow H[\rho_{\rm in}]
\rightarrow C_{\rm raw}
\rightarrow C_{\rm orth}
\rightarrow\rho_{\rm out}
\rightarrow\Delta\rho
\rightarrow\text{convergence}.
\]

正交性是每轮直接投影保证的不变量；密度是显式收敛判据。最终接受的 \(C\) 已经正交化。

### 源码链路

- [norm_psi.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_lcao/module_rt/norm_psi.cpp)：构造 \(SC\)、\(M\)、`zheev`、收集/分发和右乘。
- [evolve_elec.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_lcao/module_rt/evolve_elec.cpp)：按全部 `nband` 传播。
- [esolver_ks_lcao_tddft.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_esolver/esolver_ks_lcao_tddft.cpp)：固定 `wg` 和密度重建。
- [occupy.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_estate/occupy.cpp)：占据数和展宽。
- [esolver_ks.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_esolver/esolver_ks.cpp)：SCF 调用与收敛顺序。
- [chgmixing.cpp](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/source/source_estate/module_charge/chgmixing.cpp)：`drho` 收敛判断。

## 10. 结论演化

1. 初始疑问：小矩阵为什么占迭代时间的10%–40%。
2. 源码与规模分析：只有最终本征分解是小矩阵；构造、应用和验证仍包含 \(N_{\rm local}\) 维运算及通信。
3. 性能数据：Löwdin 占单次 SCF 约16%–26%，但 AlP 1×64 的主要瓶颈是非SCF后处理。
4. 并行测试：AlP 需要更多 MPI，MoS₂更适合更多 OpenMP；不存在通用最优布局。
5. 活动带讨论：零占据轨道对固定占据绝缘体密度不是必需。
6. 初步担忧：全带 Löwdin 会通过 OU 块影响占据轨道。
7. 用户修正后重新审查：不能把未约束 legacy 固定点预设成正确解；当前程序求的是带正交约束的自洽解。
8. 源码顺序核实：最后接受的密度确实由正交后的系数构造。
9. 结束判断：
   - full-band Löwdin 的物理约束逻辑成立；
   - 占据活动空间主要是性能和适用边界优化问题；
   - 电流 bug 的根因审查可以收尾，后续重点转为多体系、长时间和性能测试。

## 11. 失败、负结果、未完成事项

- 原 1×64 正式任务性能过差，被取消。
- 8 个 benchmark 均为主动停止，不能误判为程序失败。
- `非SCF/后处理` 是差分估算，不是 ABACUS 原生分项计时。
- 短测速未到第100电子步，没有测量周期性完整 post-Löwdin 验证的增量。
- 未实际比较：
  - 全带与占据子空间传播；
  - 全带与活动空间 Löwdin；
  - 金属/有限温度展宽；
  - 强激发下活动空间截断。
- 本任务没有实现分布式 Löwdin。
- r6 中 47700、47705 后来显示作业级 `FAILED 127`；现有记录表明 MPI 计算步骤完成，失败更像包装或后续命令问题，但本任务没有完成根因核实。
- 最后文档格式提交 `6b596d...` 已推送，但独立远端指针查询因 GitHub 443 超时而未完成。
- 没有找到一份独立保存的 MPI/OpenMP 统计解析脚本；表格主要由会话内命令和日志斜率计算得到。

## 12. 可复用资产

- benchmark INPUT、STRU、KPT 和提交脚本：
  - `E:\cc projects\abacus-preprocess-project\projects\alp_k888_dt0020_bench_*_125`
  - `E:\cc projects\abacus-preprocess-project\projects\mos2_k881_dt00048_bench_*_125`
- RT Studio 状态账本：
  - [项目状态 JSON](E:/cc%20projects/abacus-preprocess-project/projects/_state.json)
- 写作规格：
  - [报告设计规格](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/docs/superpowers/specs/2026-07-29-rt-tddft-current-debug-report-design.md)
- 正式技术文档：
  - [正交约束修复技术说明](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/docs/provenance/ABACUS_周期体系RT-TDDFT正交约束修复技术说明_20260729.md)
- 测试汇总：
  - [电流修复测试结果汇总](E:/agent%20projects/codex/abacus代码检查/work/abacus-periodic-current-debug-lineage/docs/provenance/ABACUS_周期体系RT-TDDFT电流修复测试结果汇总_20260729.md)
- 运行时记录：
  - `C:\Users\15425\.abacus-rt-studio\abacus_runtimes.json`
- 正式二进制：
  - `/public/home/hlx/zya/opt/abacus-patched/current1-legacy-lowdin-verify-frequency-f086-20260729/bin/abacus_current1_legacy_lowdin_verify_frequency_f086_7b99985c0_125`

## 13. 证据索引

### 完整 SHA

- 运行源码：`7b99985c083f657d0b98d881084504bb9d59599a`
- 二进制：`1af1adf6db18a39308dd067bff40ab0365c7d7bca00924d41b7a3055f119562a`
- 文档规格：`09cc81bd5427734fb58cb08f5bb96017c15a1a53`
- observable 层：`7c0929a72b813d6fcadad1fa9661b210b01d2742`
- 正式文档：`0aecdb71b38f9d682971fb70d9618dcdf02b781a`
- 数学格式修复：`6b596d8741dc59209b02d076961f163e5ac3713c`
- 后续分布式版本、非本任务成果：
  - `9d50879e110a76fe9c94a6e06e5b40a9fd63ff8e`
  - `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717`

### Job ID

- 初始参考：47684
- AlP benchmark：47691–47694
- MoS₂ benchmark：47695–47698
- 正式 r6：47699、47700–47705

### 原始证据位置

- 会话原文：[原始任务 JSONL](C:/Users/15425/.codex/sessions/2026/07/29/rollout-2026-07-29T20-11-53-019fadc9-d69a-7731-ad23-f3e356d4691a.jsonl)
- benchmark 远端目录：见第6节逐项路径。
- 每个远端目录的关键文件：
  - `job.<JobID>.out`
  - `OUT.ABACUS/running_md.log`
  - `OUT.ABACUS/lowdin_orthonormalization.txt`

## 14. 自检

- 已将 B-20260727 覆盖的端点 \(S\)、full-band Löwdin、电流 shift 和 \(J=dP/dt\) 视为继承内容，没有重新冒充本任务的新根因。
- benchmark 和 r6 是父任务在分叉前完成的运行/提交，已明确标注为继承证据。
- 占据带传播、活动空间 Löwdin、金属方案均标为 planned/deferred，没有误写为完成。
- 所有 Git 提交均展开为完整 SHA。
- 精确性能数值来自原会话中的稳定段统计；“后处理时间”已标注为估算。
- 1×64 的提交脚本后来被覆盖，证据完整性已降为“中”，没有把现存脚本当成原始提交脚本。
- 6b596d 的“推送成功”和“远端 SHA 独立复核失败”已同时保留，没有过度宣称。
- 后续分布式 Löwdin 实现已明确隔离为其他任务成果。
- 未找到可靠来源的项目统一写为“未核实”或明确说明证据缺口。
