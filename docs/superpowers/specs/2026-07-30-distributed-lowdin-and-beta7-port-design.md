# ABACUS 全分布式 Löwdin、归一化对照与 beta7 移植设计

日期：2026-07-30

## 1. 目标

本轮建立三条相互独立、可追溯的科学版本线：

1. 在现有原生/legacy 时间层 + full-band Löwdin 版本上，将
   \(M=C^\dagger SC\) 到 \(X=M^{-1/2}\) 的全过程改为 ScaLAPACK
   二维块循环分布计算。
2. 保留原生/legacy 时间层 + endpoint-S 逐带归一化对照版，用于公平比较
   “逐带归一化”和“全带正交化”；两者采用相同的原生/legacy 时间层。
3. 从官方 `v3.11.0-beta7` 建立新版本，保持 beta7 原生传播时间层和
   原生 sHG 架构，移植 erf/logistic 实时电场、实时 Berry 三方向极化、
   current1 分项输出、全分布式 full-band Löwdin 和已验证的 HSE/sHG
   Fock 输入密度矩阵相位修复。

本轮不实现新的 k 点并行，不改变电流 observable 的时间层，也不实现或移植
任何 Endpoint-A 传播修改。

## 2. 版本与分支边界

### 2.1 原生/legacy 时间层 + 全分布式 Löwdin

基线为已推送的：

```text
codex/current1-legacy-lowdin-verify-frequency-f086-20260728
7b99985c083f657d0b98d881084504bb9d59599a
```

新分支从该提交派生，保留：

- f086 原生/legacy 传播时间层；
- full-band Löwdin 的每次 SCF 迭代调用位置；
- `td_lowdin_verify_freq` 及其抽样完整 post-Löwdin 检查；
- `out_current_components` 开关和 `current_tot_components.txt`；
- 当前电流 observable，不引入相干中点电流。

只替换 full-band Löwdin 内部的 \(M\rightarrow X\) 数据流和相关统计归并。

### 2.2 原生/legacy 时间层 + 逐带归一化对照版

基线为：

```text
43da3627e  endpoint-S per-band normalization
```

该提交本身已经包含 current1 分项开关和 endpoint-S 逐带归一化，并保持
f086 原生/legacy 时间层。本轮不再向该分支移植传播层修改。对照版不包含：

- full-band Löwdin；
- full-band/占据分块诊断；
- `td_lowdin_verify_freq`；
- 相干中点 observable；
- Endpoint-A 矢势时间层。

因此它与 2.1 的核心差异为：

\[
\text{endpoint-S 逐带归一化}
\quad\text{vs.}\quad
\text{full-band Löwdin 正交化}.
\]

### 2.3 beta7 原生时间层综合版

基线为官方标签：

```text
v3.11.0-beta7
085b91e4f05d025691ba3fb944c182618008aa9c
```

该分支移植：

- f086 的 erf 平滑场（`td_error_*`）和 logistic 场（`td_logis_*`）；
- f086 的 RT Berry 三方向实时极化输出；
- current1 物理算符分项开关及输出；
- full-band Löwdin 及 `td_lowdin_verify_freq`；
- 本设计的全分布式 \(M\rightarrow X\)；
- HSE/sHG Fock 输入密度矩阵相位修复。

该分支明确保持 beta7 原生传播时间层及 beta7 已有的 sHG 实现，
不用 f086 旧 sHG 文件覆盖上游重构。Endpoint-A 是否适用于近基态或激发态，
留给后续独立 A/B，不在本轮预判。

所有新分支均使用独立 Git worktree。正式编译前必须提交并推送私有仓库，核对
远端完整 SHA，且工作树必须 clean。

## 3. 全分布式 Löwdin 数学与数据流

对每个 k 点，原有分布式 GEMM 计算：

\[
M_k=C_k^\dagger S_k C_k.
\]

`Parallel_Orbitals::desc_Eij` 已描述全局
\(N_\mathrm{band}\times N_\mathrm{band}\) 矩阵的二维块循环分布；新实现复用
该描述符，不建立第二套带空间分布。

处理流程为：

1. 使用分布式转置/加法将数值误差产生的反 Hermitian 部分去除：

   \[
   M_k\leftarrow\frac{M_k+M_k^\dagger}{2}.
   \]

2. 调用 ScaLAPACK `PZHEEVD`，得到分布式本征向量 \(U_k\) 和本征值
   \(\lambda_j\)：

   \[
   M_k=U_k\Lambda_kU_k^\dagger.
   \]

3. 按每个本地列对应的全局带号，将该列乘以
   \(\lambda_j^{-1/2}\)。本征值数组可以在矩阵 communicator 内复制，
   但 \(M_k\)、\(U_k\) 和 \(X_k\) 始终保持分布。
4. 通过分布式 GEMM 构造：

   \[
   X_k=(U_k\Lambda_k^{-1/2})U_k^\dagger.
   \]

5. 继续使用原有分布式 GEMM 更新：

   \[
   C'_k=C_kX_k.
   \]

新路径不得调用 `Cpxgemr2d`，不得出现 root-only `zheev`，也不得用
`MPI_COMM_WORLD` 传播带空间矩阵或状态。所有必要的归并使用
`pv->comm()`，为未来 k-point pool 保留正确的 communicator 边界。

## 4. 分布式存储与接口

新增一个职责单一的分布式 Löwdin helper：输入本地 \(M_k\) 块、
`desc_Eij` 和带数，输出同一分布下的本地 \(X_k\) 块及统计值。调用者继续负责
构造 \(M_k\) 和执行 \(C_kX_k\)。

不得直接以 `nloc_Eij` 作为通用缓冲区大小，因为当前定义
`ncol_bands * ncol_bands` 隐含局部行列数相同。缓冲区大小应由：

- `desc_Eij[8]`（本地 leading dimension）；
- `numroc(Nband, ...)` 得到的本地列数；

共同确定。实现和测试必须覆盖非方形 MPI 网格及某些 rank 不拥有有效带列的情形。

在公共 ScaLAPACK connector 中增加最小的 `PZHEEVD` 声明/封装和工作区查询，
不引入 ELPA，也不复用带有额外广义本征问题语义的 `PZHEGVX`。

## 5. 诊断、错误处理与输出兼容

保留下列统计语义：

- `pre_max_diag_deviation`；
- `pre_max_offdiag`；
- `lambda_min`、`lambda_max`；
- `max_transform_deviation`；
- `post_max_diag_deviation`、`post_max_offdiag`；
- `full_post_verified`；
- Löwdin 总耗时。

矩阵指标先扫描本地有效块，再在 `pv->comm()` 内执行 max/min 或失败标志归并。
未被 `td_lowdin_verify_freq` 选中的电子步继续写：

```text
full_post_verified = 0
post_max_diag_deviation = nan
post_max_offdiag = nan
```

以下情况必须在 communicator 内形成一致失败结论并终止整个计算，不能让单个
rank 独自退出而使其他 rank 卡在集体通信中：

- 本地矩阵、工作区查询结果或本征值含 NaN/Inf；
- `PZHEEVD info != 0`；
- \(\lambda_{\min}\) 不高于既有正定性安全阈值；
- 被抽样的完整 post-Löwdin 指标超过既有 `1e-10` 阈值。

`out_current_components` 仍为可选能力；关闭时不创建分项账本，开启时继续要求
`out_current=1`、`out_current_k=0`、`nspin=1` 且非 velocity gauge。

## 6. beta7 兼容性移植

beta7 已原生具备 `td_stype=2`、`TD_info::cart_At` 和 sHG 实空间相位基础接口，
因此不整包移植 f086 母版的 16 个定制文件，而是按功能边界适配
beta7 当前接口。

### 6.1 erf/logistic 实时电场

移植 f086 的输入项、单位换算及势场波形计算：

- `td_error_k` / `td_error_t0` / `td_error_amp`；
- `td_logis_k` / `td_logis_t0` / `td_logis_amp`；
- `cal_v_time_error` 和 `cal_v_time_logistic`。

`td_error_*` 即现有科学算例使用的 erf 平滑 ramp；不另造一组
`ramp` 输入关键字。实现应适配 beta7 的输入注册和势场类，不覆盖
beta7 其他实时场更新。

### 6.2 实时 Berry 三方向极化

恢复 f086 中用于 RT-TDDFT 电流核验的 Berry 极化输出：

- 允许 Berry phase 在 RT-TDDFT 路径启用；
- 在 `ESolver_KS_LCAO_TDDFT` 中按电子步调用；
- 输出 x/y/z 三个方向，不只是静态 `gdir` 的单方向路径；
- 保留 sHG 下 `TD_info::cart_At` 对相邻 k 点波函数交叠的相位修正。

该输出用于后续 \(J\) 与 \(dP/dt\) 的自洽性检验，是 beta7 综合版的
正式功能，不是临时调试日志。

### 6.3 HSE/sHG Fock 输入密度相位

只移植两个生产文件的功能：

1. 新增 `hybrid_gauge_phase.h`，对复数实空间密度块施加

   \[
   \exp[-i\mathbf A(t)\cdot\mathbf R].
   \]

   实数密度类型保持 no-op。
2. 修改 `Exx_LRI_interface.hpp`，在 `exx_eachiterinit` 和
   `exx_after_converge` 两条构造 Fock 输入密度的路径中调用该函数。

不移植旧 `exx_hybrid_input_phase_test.cpp` 及其 CMake 注册。此选择不改变相位
公式；它仅避免把覆盖范围有限的旧单测机械复制到 beta7。源码评审必须核对两个
调用点、负号和 beta7 `cart_At` 语义。

### 6.4 明确排除的历史调试改动

f086 将杂化泛函中原有的 `assert(hybrid_alpha > 0)` 改成了零值容错：
当所有 Fock/erfc 交换系数都为零时，将归一化系数静默设为零。该修改是
历史调试遗留，与 erf、sHG 及 HSE 密度相位都无关。beta7 不移植该防护，
保留上游对“选择杂化泛函但精确交换系数全为零”输入的拒绝语义。

## 7. 验证矩阵

### 7.1 分布式数学与 MPI 测试

- 用 Hermitian 正定复矩阵比较旧串行 \(M^{-1/2}\) 与分布式结果；
- 验证 \(XMX=I\) 和 \(X=X^\dagger\)，容差不高于 `1e-10`；
- 覆盖 1 rank、方形和非方形 MPI 网格；
- 覆盖带数不能整除块大小、部分 rank 无有效带列的布局；
- 注入非正定矩阵与非有限值，验证所有 rank 一致失败而非挂起。

### 7.2 现有 f086 原生/legacy 科学线

- 编译并运行已有 `norm_psi`、输入读取和 current1 账本单测；
- 用短 MoS₂ 算例比较 root-LAPACK 与分布式 Löwdin：post 指标均低于
  `1e-10`，电流和极化在数值容差内重合；
- 在 `out_current_components` 开/关各运行一次，核对输出行为不变；
- 用相同 MPI/OpenMP 布局报告每电子步、每次 Löwdin 和完整任务耗时。

23 带小体系不设“必须加速”的门槛，但不得把通信或同步错误伪装成性能改善。
同时使用较大合成带空间矩阵记录分布式求解的扩展趋势。

### 7.3 归一化公平对照

- 确认两个 A/B 版本均保持 f086 原生/legacy 时间层；
- 确认源码中不存在 full-band Löwdin 调用；
- 用同一 MoS₂ INPUT、结构、KPT、赝势、轨道和并行布局，与全分布式 Löwdin
  版本比较电流、极化及平台 shift。

### 7.4 beta7 综合版

- 完整编译并运行与改动相关的已有测试；
- 对 erf/logistic 输入做解析与单位换算检查，并在相同物理时刻将场值与
  f086 参考实现比较；
- 用 PBE/sHG 短算例验证 full-band Löwdin 与 current1 分项开关；
- 验证 RT Berry 按每个电子步输出三方向极化，时间点数与传播步一致，
  并在短算例上检查 \(J\) 与缩放后 \(dP/dt\) 的相位和趋势；
- 至少用一个 HSE/sHG 短算例确认两个 Fock 输入密度调用路径可运行，且不会产生
  NaN/Inf 或相位相关异常；
- 加入一个反向输入检查：杂化泛函的所有精确交换系数为零时，beta7 仍按
  上游语义拒绝，防止历史 `hybrid_alpha == 0` 容错被误带入；
- beta7 与 f086 结果只用于趋势和功能交叉核对，不把跨版本差异解释为单一算法
  效应。

### 7.5 内存安全与长期稳定性

- 分布式 Löwdin 的本地矩阵、特征值和 ScaLAPACK workspace 均由函数内
  RAII 容器持有，不允许使用跨调用增长的静态缓存或失去所有权的裸指针；
- 单测连续调用分布式 (M\rightarrow X) 至少 256 次，并验证每次的数值结果；
- 用 AddressSanitizer 检查越界和 use-after-free；用 LeakSanitizer 区分
  Löwdin 调用栈与 MPI/hwloc 运行库自身的退出残留；
- 用短 RT 算例逐电子步采样各 MPI rank 的 RSS。初始化和首次调用导致的
  一次性增长可以接受，但稳定阶段不得出现与电子步数近似线性的持续增长；
- 任何指向 Löwdin、Berry 或 HSE 相位新增代码的确定泄漏，或 RT RSS 的持续
  线性增长，均视为阻断正式版本发布的问题。

## 8. 版本管理与交付

每条源码线必须：

1. 从本设计指定的完整 commit/tag 建立独立 worktree 和语义化分支；
2. 将源码修改及必要设计说明提交为不可改写的 Git commit；
3. 推送到私有仓库
   `git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`；
4. 核对远端完整 SHA 与本地一致，工作树 clean；
5. 之后才允许编译正式二进制，并记录编译环境和 SHA-256；
6. 之后才允许提交正式科学任务，并记录 INPUT 与二进制 SHA-256。

未经推送的本地编译只能标记为探索性验证。

## 9. 明确不在本轮范围内

- RT 传播的 k 点池并行；
- 任何基线上的 Endpoint-A 或中点传播时间层；
- 相干中点电流 observable；
- GPU/CUBLASMP full-band Löwdin 重写；
- ELPA 依赖；
- HSE/sHG 相位理论的重新推导；
- 旧相位单测文件的机械移植。
- f086 `hybrid_alpha == 0` 静默容错。
