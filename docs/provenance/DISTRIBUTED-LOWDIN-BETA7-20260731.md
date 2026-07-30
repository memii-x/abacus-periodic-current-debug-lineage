# 分布式 Löwdin、归一化对照与 beta7 综合版验收记录

日期：2026-07-31

## 1. 正式源码版本

私有仓库：`git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`

| 版本 | 远端分支 | 完整 commit |
|---|---|---|
| f086 原生时间层 + 分布式 full-band Löwdin | `codex/current1-legacy-distributed-lowdin-f086-20260730` | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` |
| f086 原生时间层 + endpoint-S 逐带归一化对照 | `codex/current1-endpoint-normalization-native-f086-20260730` | `43da3627ee45962f42a2b6d6d1ecbe6214dd8f68` |
| beta7 综合版 | `codex/beta7-current1-distributed-lowdin-hfx-20260730` | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` |

三个远端 ref 均已用 `git ls-remote` 核对，和本地完整 SHA 一致。正式构建源码
从这些已推送 ref 重新 clone，构建前后工作树均为 clean。

beta7 综合版保持上游原生传播时间层和上游原生 sHG，只加入：

- current1 物理算符分项开关；
- 分布式 full-band Löwdin 与抽样 post 验证；
- logistic/erf 时间包络；
- RT Berry 三方向极化；
- HSE/sHG Fock 输入密度的负号相位修复。

没有移植 Endpoint-A，也没有移植历史 `hybrid_alpha == 0` 静默容错。

## 2. WSL 正式构建

环境：Ubuntu 22.04、CMake 3.22.1、G++ 11.4.0、OpenMPI 4.1.2、
ScaLAPACK 2.1、Release、MPI ON、OpenMP ON、LCAO ON、LibRI ON、
FFT two-center ON、native optimization OFF。beta7 HSE 版额外明确启用 LibXC
5.1.7。三份可执行文件的 `ldd` 均无缺失库。

| 版本 | 二进制 | SHA-256 |
|---|---|---|
| f086 分布式 Löwdin | `/home/zya/opt/abacus-patched/formal-20260730/f086-distributed/bin/abacus_current1_legacy_distributed_lowdin_f086_1fa1a7034_wsl` | `8352fab95e8b1942e6677fbe5d94421dafef9b555442bd05a2b31d1feb1c8fc2` |
| f086 endpoint-S 归一化 | `/home/zya/opt/abacus-patched/formal-20260730/f086-endpoint-s-normalization/bin/abacus_current1_endpointS_normalization_f086_43da3627e_wsl` | `944ea485166580181c14c5c73b64a8537729faa0b12fadd2a4db3e18fa1f2716` |
| beta7 综合版（LibXC ON） | `/home/zya/opt/abacus-patched/formal-20260730/beta7-distributed-hfx/bin/abacus_current1_beta7_distributed_lowdin_hfx_270d5fb94_wsl` | `7aa3b9ab277dced8f810798dae0426c39e71e1c0225f1fd45a8f5a2db94caa06` |

前两版报告 `v3.11.0-beta.2`，beta7 综合版报告 `v3.11.0-beta7`。

## 3. 数学、接口和内存验证

- 分布式 Löwdin 与串行参考结果一致；Hermitian、正定性和 post 指标单测通过；
- beta7 输入解析测试与 `norm_psi` 测试共 3 个 CTest 条目全部通过；
- 分布式 helper 连续调用 256 次，结果稳定；
- ASan 在 f086 和 beta7 上均未发现越界或 use-after-free；
- 单测原有 `Parallel_Orbitals` fixture 泄漏已修复；
- LSan 剩余约 14 KB 退出残留全部来自 OpenMPI/hwloc 栈，没有指向 Löwdin、
  Berry 或 HSE 新代码的调用栈。

实际 RT RSS 交叉检查：

1. f086 MoS2 120 电子步，2 MPI × 6 OpenMP，退出码 0，最大 RSS
   `1193008 kB`。80–149 秒稳定段两 rank 拟合斜率分别为
   `-228.31`、`-239.09 kB/s`。
2. beta7 MoS2 320 电子步，2 MPI × 6 OpenMP，退出码 0，最大 RSS
   `1194456 kB`。首次 `td_lowdin_verify_freq=100` 完整验证附近出现一次性
   allocator 高水位；跨越 100/200/300 三个验证点后没有等量重复增长。
   180–400 秒两 rank 仅各增加 `2724 kB`，斜率约 `2.49`、`2.73 kB/s`；
   280 秒以后进一步降为约 `1.43`、`2.52 kB/s`，且期间 RSS 多次回落。

上述增长远小于按电子步遗留一个带矩阵所需的量级，且没有与电子步近似线性的
阶梯累积，因此当前证据不支持分布式 Löwdin 临时矩阵内存泄漏。

## 4. beta7 HSE/sHG 功能 smoke test

目录：
`/home/zya/abacus-runs/mos2-beta7-hse-hybrid-phase-smoke-libxc-20260730`

- 2×2×1 k 网格，2 MPI × 6 OpenMP；
- INPUT SHA-256：`6910783f80ad7707da5f663e1245cf09c06357f80eb1e66420bdbcde2005dbfe`；
- 使用上表 beta7 LibXC ON 正式二进制；
- HSE/EXX 初始化完成，`cal_exx_elec` 调用 14 次；
- 输出电子传播第 1–3 步电流；
- NaN/Inf 匹配数为 0，退出码 0；
- 总耗时 261 秒，最大 RSS `6850332 kB`。

该测试仅作功能验收，不用于科学结论。
