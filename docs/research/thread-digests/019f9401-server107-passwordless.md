---
thread_id: 019f9401-b853-73d3-b6fa-d7411055d9e1
title: "107平台免密登录"
source_turn_id: 019fd0f0-cace-71c1-bfe7-da92c9f3a1ca
source_status: completed
digest_role: unaudited_thread_input
baseline: B-20260727
---

> 本文件是历史任务返回的原始结构化摘要，仅作为统一审计的输入；其中数值、版本、运行状态和推断需经中央证据审计后才能进入正式总账。

## 1. 任务元数据与可能父任务/分叉点

- 任务标签：`107平台免密登录`
- 来源任务 ID：`019fcd88-6701-72e3-91d5-6b9b528feb58`，verified。
- 时间范围：主要发生于 2026-07-28 至 2026-07-29。
- 可能父任务/分叉点：inferred。该任务从 2026-07-27 阶段总结之后分叉，起点是将两条 ABACUS 科学谱系和正式算例迁移到 107，并建立私有 GitHub 版本控制。
- 基线关系：本任务没有重新验证基线 B-20260727 中的电流根因、平台 shift、\(J=dP/dt\) 等科学结论；主要增量是：
  1. 107 登录与 GitHub/Slurm 基础设施；
  2. 两条 Löwdin 路线的新性能版本；
  3. 107 上可追溯编译；
  4. 尚未进行新的正式科学计算。

## 2. NEW：新增事实

### 2.1 107 登录与访问

- Windows 当前进程为 32 位 PowerShell，`C:\Windows\System32\OpenSSH\ssh.exe` 不可见，但 `C:\Windows\Sysnative\OpenSSH\ssh.exe` 存在。
- 本机 RSA 公钥成功加入 107 的 `~/.ssh/authorized_keys`，服务器端识别到的公钥指纹为：
  `SHA256:iHqTn2R28Ahx0t4vTnQaYY9qAJKAEXDyGlWT9HkbwmE`
- 107 实际采用“SSH 公钥 + TOTP”多因素认证：
  - 不再需要账户密码；
  - 每个新的 SSH 认证会话仍需 TOTP；
  - 因此这不是严格意义上的 key-only 登录。
- 首次设置 TOTP 时因复制操作按下 `Ctrl+C` 中断，随后重新执行绑定流程完成配置。
- 时间偏移扩展提示采用默认窄窗口，即对截图所示“是否把允许窗口扩大到约 4 分钟”的问题选择 `n`。
- 账户密码和 TOTP 种子曾在历史对话中明文提供。本报告不复述任何凭据；是否已轮换，未核实。

### 2.2 GitHub 私有仓库与 107 Git 通道

- 私有仓库：
  `git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`
- 仓库 `main` 的 provenance 提交：
  `70f5df450f2ad2620ebc8689d22c1526264de870`
- 107 已创建专用 GitHub deploy key，公钥指纹：
  `SHA256:FT44Ewn3l44Cndahuk/3ZOMMafrEE15TDqXjVjIwcAI`
- GitHub SSH 认证回执确认该 key 可访问目标私有仓库；配置为可写 deploy key。
- 107 网络行为：
  - GitHub SSH 22 端口可用；
  - GitHub SSH 443 端口可用；
  - HTTPS/curl 和 HTTPS Git 操作发生超时；
  - 因此 107 的可靠 Git 通道是 SSH。
- 107 Git 工作副本：
  `/home/scc/sa25038033/src/abacus-periodic-current-debug-lineage`
- 完整 Git bundle 已迁移至：
  `/home/scc/sa25038033/opt/abacus-patched/packages/abacus-periodic-current-debug-lineage.git.bundle`
- bundle SHA-256：
  `d8ae6fef629df3bbf1411fba0c77261882291c673d81d5c26fe58b27a59b0e4c`

### 2.3 新的 Löwdin 完整 post 验证降频功能

相对于 B-20260727，新增参数：

```text
td_lowdin_verify_freq 100
```

语义：

- `0`：fresh-start 初始 SCF 仍完整验证；RT 阶段不重新计算完整 post-Löwdin metric。
- `1`：初始 SCF 和每个 RT 电子步完整验证，等价于原逐步验证。
- `N > 1`：初始 SCF 完整验证；RT 在绝对电子步 `N, 2N, 3N, ...` 验证。
- 默认值为 `100`，负值在 INPUT 校验阶段报错。
- restart 使用包含偏移的绝对 `istep`，不会因新作业重新从相对步数计数。
- 未执行完整 post 验证时：
  - `full_post_verified=0`
  - post 指标输出 `nan`，表示“未测量”，不是数值失败。
- 被抽中的电子步仍对该步全部 SCF 迭代、全部 \(k\) 点执行完整验证。

关键边界：

> 降频的只是修正后重新计算 \(C'^\dagger SC'\) 的完整复核；full-band Löwdin 正交化、\(M=C^\dagger SC\) 构造、Hermitize、本征分解、正定性检查和 \(C'=CM^{-1/2}\) 仍在每次传播 SCF 迭代执行。

因此它是性能优化，不是改变正交化频率或物理传播算法。

### 2.4 107 资源权限

`competition` 账户可使用：

- `P107-RTX5090`
- `P107-A100`

两个 QoS 的个人同时占用上限均为：

- CPU：16 核；
- GPU：4 张；
- 同时运行作业：4 个；
- 已提交作业：10 个；
- 单作业 walltime：4 天。

节点规格：

- RTX5090：128 CPU、约 500 GB、8 GPU/节点；
- A100：128 CPU、约 1 TB、8 GPU/节点。

当前编译的 ABACUS 是 CPU MPI/OpenMP 版本，没有 GPU 后端；申请 GPU 不会使其加速。

## 3. REPLICATION：独立重复验证

没有新增的独立科学重复计算。

已完成的独立工程验证包括：

- 107 从 GitHub SSH fetch 后，分别核对两条新分支的完整远端 SHA。
- 107 上两个独立源码 worktree 均核对为 clean。
- legacy 与 Endpoint-A 使用相同工具链分别重新编译。
- 两个二进制分别执行：
  - ELF 可执行文件检查；
  - SHA-256；
  - `ldd` 缺失库检查；
  - `--version` 启动检查。
- 两者均输出 `ABACUS version v3.11.0-beta.2`，`ldd` 无缺失库。

这些只能证明源码同步和编译可用，不能视为对 B-20260727 科学结论的重复验证。

## 4. VARIANT：新版本、参数或体系变体

### 4.1 legacy 新性能版本

谱系：

```text
2cab0f7cff3ea80300a9e5629fde7407318bfc83
  → be6023ffb475477530788f112eb602b7bac66a18
  → 18cd9f3d675471a3f5efe112e354a1b776c6eec6
  → 7b99985c083f657d0b98d881084504bb9d59599a
```

分支：

```text
codex/current1-legacy-lowdin-verify-frequency-f086-20260728
```

### 4.2 Endpoint-A 新性能版本

谱系：

```text
7b6a281c6ea5560735d878609c7a6dc0cb0f2a52
  → 9ad583034417edd22a6d737d8c7b2c33e032643f
  → 6b9bcb6e382ae4ad8b8827f35c1a00492f3dc7d3
  → 28d013be6c9fc552b48fce0a91e6e32e92300403
```

分支：

```text
codex/current1-lowdin-verify-frequency-f086-20260728
```

两条路线是平行变体：

- legacy 路线继承 `2cab0f7cff3ea80300a9e5629fde7407318bfc83`
- Endpoint-A 路线继承 `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52`
- 没有把相干中点传播层合并进 legacy 版本。
- 两条路线应用相同的 post-Löwdin 验证降频实现。

## 5. CORRECTION/CONTRADICTION：对基线或过程判断的修正

- “本机免密后无需验证码”不准确。实际是免账户密码，但服务器仍要求 TOTP。
- “Agent 只凭本机私钥即可登录”不准确。历史上的自动登录依赖私钥和即时生成的 TOTP。
- 最初把“最新两个版本”误解为相干中点 `808eee7edfe6e8615c604f7b8fb6b7a252c70a74` 与 Endpoint-A；该 worktree 随后撤销。
- 第二次误解为旧的 `2cab0f7cff3ea80300a9e5629fde7407318bfc83` 与 `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52`；用户最终指定应为：
  - `7b99985c083f657d0b98d881084504bb9d59599a`
  - `28d013be6c9fc552b48fce0a91e6e32e92300403`
- 用户第一次指定这两个新 SHA 时，它们仅存在于 WSL，GitHub 和 107 均无法解析；任务按规则暂停。用户推送后，107 fetch 才确认远端分支指向完整 SHA，之后才建立 worktree 和编译。
- “107 上 ABACUS 没有编译”与现有证据冲突。实际二进制存在且可执行；问题是它们没有安装为全局 `abacus` 命令，也没有加入 `$PATH`。
- GitHub Actions 失败不表示 107 的 MPI 正式编译失败。Actions 的首个错误来自非 MPI 配置：
  - `LowdinStats` 受 `#ifdef __MPI` 保护；
  - `evolve_elec.h` 在非 MPI 构建中仍无条件引用该类型；
  - 107 正式构建使用 `ENABLE_MPI=ON`，成功完成。

## 6. 实际运行表

### 6.1 107 编译与运行时验证

| 目的 | 唯一改变变量 | 固定条件 | 完整 commit | binary SHA-256 | INPUT SHA-256 | 服务器 | Job ID | 结果路径/指标 | 状态 | 证据完整性 |
|---|---|---|---|---|---|---|---|---|---|---|
| 迁移后编译旧 legacy Löwdin | legacy 源码 | Release；GCC 13.3；Intel MPI 2021.18；MKL 2026.0；MPI/OpenMP/LCAO/LibRI ON；ELPA/LibXC/native opt OFF | `2cab0f7cff3ea80300a9e5629fde7407318bfc83` | `520114258a602bf011eab4cd8ff3052cd6d78408c65d731fae087dd51a6ae4b8` | 不适用 | 107 | `28429` | `/home/scc/sa25038033/opt/abacus-patched/ABACUS_fullband_Lowdin_f086_2cab0f7cf_20260727/bin/abacus_current1_fullband_lowdin_f086_2cab0f7cf_107`；版本及动态库检查通过 | completed | 完整编译回执；无科学结果 |
| 迁移后编译旧 Endpoint-A | Endpoint-A 源码 | 同上 | `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52` | `8328a5555f6573358e29d87dedfe0c1a6d1264f44aa78505664ae88734db3b18` | 不适用 | 107 | `28429` | `/home/scc/sa25038033/opt/abacus-patched/current-endpoint-a-lowdin-f086-20260727/bin/abacus_current1_endpointA_fullband_lowdin_f086_7b6a281c6_107` | completed | 完整编译回执；无科学结果 |
| 编译新 legacy 验证降频版 | legacy/Endpoint-A 传播层选择 | 与上一轮完全相同的编译工具链；8 编译线程 | `7b99985c083f657d0b98d881084504bb9d59599a` | `82f70e743732631dd425ed02d00e5483182600adda4efdd82b1c3a7b72f65cff` | 不适用 | 107 `anode01` | `28570` | `/home/scc/sa25038033/opt/abacus-patched/current1-legacy-lowdin-verify-frequency-f086-20260728/bin/abacus_current1_legacy_lowdin_verify_frequency_f086_7b99985c0_107` | completed，`00:09:33` 总作业的一部分 | SHA、ELF、`ldd`、版本均核实 |
| 编译新 Endpoint-A 验证降频版 | legacy/Endpoint-A 传播层选择 | 同上 | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `8cb3f1b536158c4f4ca6a2978b89b7482133a44c945a389b2fcf59174ac0e924` | 不适用 | 107 `anode01` | `28570` | `/home/scc/sa25038033/opt/abacus-patched/current1-endpointA-lowdin-verify-frequency-f086-20260728/bin/abacus_current1_endpointA_lowdin_verify_frequency_f086_28d013be6_107` | completed，exit `0:0` | SHA、ELF、`ldd`、版本均核实 |

Job `28570` 日志出现少量 `getcwd()` 警告，但最终链接、安装、退出码和独立运行时检查均成功。警告根因未核实。

### 6.2 已迁移但未提交的正式算例

| 目的 | 唯一改变变量 | 固定条件 | commit/binary | INPUT SHA-256 | 服务器 | Job ID | 结果路径 | 指标 | 状态 | 证据完整性 |
|---|---|---|---|---|---|---|---|---|---|---|
| legacy 与 Endpoint-A 正式 A/B 准备 | 传播层路线 | 两目录 INPUT/KPT/STRU/赝势/轨道一致 | 后续应分别绑定对应正式二进制 | `1c7c9db657287ff47e4108420a60576e8190236cd53a96346a516a638b81858e` | 107 | 无 | `/home/scc/sa25038033/abacus-runs/mos2-current1-fullband-lowdin-f086-dt0010-k1212x1-2500-20260726` | 无 | 未提交 | 输入与路径完整，科学输出不存在 |
| 同上，Endpoint-A 目录 | 传播层路线 | 同上 | 同上 | `1c7c9db657287ff47e4108420a60576e8190236cd53a96346a516a638b81858e` | 107 | 无 | `/home/scc/sa25038033/abacus-runs/mos2-current1-endpointA-fullband-lowdin-f086-dt0010-k1212x1-2500-20260727` | 无 | 未提交 | 输入与路径完整，科学输出不存在 |

本任务没有产生新的平台 shift、\(M-I\)、能量、极化或 \(J=dP/dt\) 指标。

## 7. 代码版本

| 分支/引用 | 完整 commit | 父版本 | 修改 | 测试/验证 | GitHub 状态 | 正式使用 |
|---|---|---|---|---|---|---|
| `main` | `70f5df450f2ad2620ebc8689d22c1526264de870` | 基于 `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52` | provenance 文档及 107 构建/提交脚本 | GitHub 仓库与 107 clone 核实 | 已推送 | 未作为新科学算法版本 |
| `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | `7b99985c083f657d0b98d881084504bb9d59599a` | `18cd9f3d675471a3f5efe112e354a1b776c6eec6`，最终源自 `2cab0f7cff3ea80300a9e5629fde7407318bfc83` | 新增 `td_lowdin_verify_freq`；post metric 周期抽查；诊断状态列；两条传播调用链传递控制位 | 107 MPI Release 编译通过；`ldd`、版本通过；新增单元测试代码；实际执行单元测试未核实 | 107 fetch 后核对远端完整 SHA；worktree clean | 已正式编译；未正式计算 |
| `codex/current1-lowdin-verify-frequency-f086-20260728` | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `6b9bcb6e382ae4ad8b8827f35c1a00492f3dc7d3`，最终源自 `7b6a281c6ea5560735d878609c7a6dc0cb0f2a52` | 与 legacy 路线相同的验证降频实现，同时保留 Endpoint-A 时间层 | 同上 | 107 fetch 后核对远端完整 SHA；worktree clean | 已正式编译；未正式计算 |

相关设计提交：

- legacy：
  - `be6023ffb475477530788f112eb602b7bac66a18`
  - `18cd9f3d675471a3f5efe112e354a1b776c6eec6`
- Endpoint-A：
  - `9ad583034417edd22a6d737d8c7b2c33e032643f`
  - `6b9bcb6e382ae4ad8b8827f35c1a00492f3dc7d3`

实现提交修改 13 个文件，记录为 161 行新增、35 行删除。新增测试覆盖：

- 验证频率判定；
- `freq=0/1/100` 的关键步行为；
- 未验证状态使用 `nan`；
- 完整验证仍满足 post metric 阈值；
- 负 INPUT 值被拒绝。

但 107 构建明确使用 `BUILD_TESTING=OFF`，所以“测试代码已加入”不能写成“107 单元测试已执行并通过”。

## 8. 提出过的方案

| 方案 | 状态 | 停止原因/重启条件 |
|---|---|---|
| 使用 Windows 自带 `ssh` | attempted → blocked | 32 位 PowerShell 看不到 System32 OpenSSH |
| 使用 `Sysnative\OpenSSH\ssh.exe` | completed | 找到真实 64 位 OpenSSH 路径 |
| 把现有 RSA 公钥追加到 107 `authorized_keys` | completed | 服务器端指纹核实 |
| 配置 Google Authenticator/TOTP | attempted → interrupted → completed | 首次因 `Ctrl+C` 取消；重新执行完成 |
| 扩大 TOTP 时间容差窗口 | rejected | 选择 `n`，保留默认 ±30 秒容差 |
| 仅凭 SSH key 实现完全无交互登录 | rejected/unsupported | 107 强制第二因素 |
| Agent 使用私钥与即时 TOTP 自动登录 | completed | 依赖仍有效的 TOTP 种子；安全上应避免长期明文暴露 |
| 直接运行 Ubuntu 22.04 旧二进制 | rejected | 107 为 Ubuntu 24.04，MPI/MKL 等动态库不同 |
| 在 107 重新编译两条科学路线 | completed | 使用统一工具链 |
| GitHub HTTPS clone/fetch | blocked → abandoned | 107 HTTPS 超时 |
| GitHub SSH clone/fetch | completed | 22/443 均可工作 |
| 建立私有 GitHub 科学谱系仓库 | completed | 分支、标签、provenance 和 deploy key 建立 |
| 把相干中点版本当作“最新两个版本”之一 | attempted → abandoned | 用户明确目标不是相干中点 |
| 在两个新 commit 尚未推送时更新 107 | blocked/deferred | 107 无法解析对象；用户推送后恢复 |
| 编译新验证降频版本 | completed | Job `28570` 成功 |
| 提交两份 2500 步正式计算 | deferred | 用户未明确授权提交；设计文档也明确不自动提交 |
| 修复 GitHub Actions 非 MPI 编译 | deferred | 已诊断原因，但没有授权代码修改 |
| 将新二进制加入全局 `$PATH` 或建立 `abacus` 符号链接 | mentioned/deferred | 当前只提供完整路径调用；未授权改变登录环境 |
| GPU 版 Löwdin 编译/迁移 | deferred | 当前实现和正式二进制为 CPU/ScaLAPACK 路线 |

## 9. 新知识

### 理论与算法

- full-band Löwdin 本身不能降频；每次传播迭代仍需恢复 \(M=I\)。
- 可安全降频的是变换后的完整复核：
  \[
  C'^\dagger SC'
  \]
  因为它是诊断/安全复核，而不是构造 \(M^{-1/2}\) 所必需的步骤。
- 未测量的 post metric 必须表示为 `nan`，不能写 `0`，否则会把“没测量”误报为“误差严格为零”。
- 跨 \(k\) 点聚合时，必须先统一 `full_post_verified` 状态；只在已验证时聚合 post 最大值，避免 `std::max` 与 NaN 的不确定语义。

### 源码链路

新增控制从：

```text
Input_para::td_lowdin_verify_freq
  → ReadInput::item_rt_tddft()
  → should_verify_lowdin_post(istep, frequency)
  → ESolver_KS_LCAO_TDDFT::hamilt2rho_single()
  → Evolve_elec::solve_psi()
  → Evolve_psi / norm_psi(..., verify_full_post)
  → LowdinStats::full_post_verified
  → lowdin_orthonormalization.txt
```

fresh-start 初始 SCF 固定执行完整验证；RT 根据绝对 `istep` 决定是否复核。

### 工程经验

- Windows 32 位进程访问 64 位系统程序应通过 `Sysnative`。
- “公钥登录”不等于“完全无交互”，服务端 PAM/TOTP 仍可要求第二因素。
- 私有 GitHub 在受限集群上应同时准备：
  - SSH deploy key；
  - pinned `known_hosts`；
  - 可离线恢复的 Git bundle。
- GitHub Actions 的非 MPI 失败与生产 MPI 构建应分开解释，不能以一个 CI 红灯否定所有构建。
- 版本未推送时必须停止服务器编译；本任务后期实际遵守了这一边界。
- 自定义二进制没有加入 `$PATH` 时，`command -v abacus` 为空并不能证明未编译。

## 10. 结论演化

1. 初始判断：配置本机到 107 的“免密登录”。
2. 证据：公钥安装成功，但服务端继续请求 Google Authenticator code。
3. 修正判断：实现的是免账户密码的公钥认证，仍保留 TOTP 第二因素。
4. 后续目标：把 B-20260727 的两条 ABACUS 科学路线迁移至 107。
5. 证据：107 与旧平台工具链不同，旧二进制不宜直接作为正式产物。
6. 中期判断：在 107 使用相同 MPI/MKL/CMake 配置重新编译两版。
7. 新需求：不是相干中点，而是 legacy/Endpoint-A + Löwdin；随后又指定新的验证降频提交。
8. 证据：新提交最初未推送，107 无法解析；推送后远端完整 SHA 与 worktree clean 均得到核对。
9. 结束判断：
   - 107 登录、GitHub SSH 与版本迁移链路可用；
   - 两个新性能版本已形成远端可追溯 commit 并成功编译；
   - 仅降低完整 post 验证频率，不改变 full-band Löwdin 物理约束；
   - 107 尚无新正式科学运行，因此没有新增物理结论。

## 11. 失败、负结果、未完成事项

- 第一次 SSH 命令失败：PowerShell 找不到 `ssh`。
- 指向 `System32\OpenSSH\ssh.exe` 仍失败：当前进程为 32 位。
- 一次 SSH 连接被服务端关闭，随后通过正确认证流程继续。
- 第一次 TOTP 设置被 `Ctrl+C` 中断。
- 107 HTTPS Git/curl 超时。
- 最初两次对“最新两个版本”的理解错误，错误 worktree 后续均已撤销或替换。
- 两个新 SHA 在尚未推送时无法由 107 fetch；当时没有违规编译。
- GitHub Actions run `30340306310` 失败：
  - 首个失败矩阵项为 `ENABLE_MPI=0`；
  - 其余矩阵项因 fail-fast 被取消；
  - 非 MPI 类型可见性问题未修复。
- 新版本单元测试执行结果未核实；107 编译使用 `BUILD_TESTING=OFF`。
- 107 上没有提交新的正式 MoS₂ 计算。
- 新二进制未加入 `$PATH`，没有通用 `abacus` 命令。
- Job `28570` 日志中的 `getcwd()` 警告根因未核实。
- TOTP 与密码是否已在历史明文暴露后轮换，未核实。
- 当前 CPU 版本没有 GPU 后端。
- GaP 单步耗时和 Ga 赝势问题在本任务历史中被提出，但缺少本任务内完整诊断输出；相对 B-20260727 的可核实增量为“未核实”。

## 12. 可复用测试、脚本、输入、构建与提交资产

### GitHub 仓库内

```text
docs/provenance/ABACUS_周期体系电流bug调试阶段总结_20260727.md
docs/provenance/MIGRATION-107-20260728.md
docs/provenance/SCIENTIFIC-LINEAGE.md
scripts/107/build-abacus-107.sh
scripts/107/run-legacy-107.sbatch
scripts/107/run-endpointA-107.sbatch
```

这些路径在 GitHub/107 clone 中曾得到确认；当前本地临时副本已不存在。

### 107 上

```text
/home/scc/sa25038033/opt/abacus-patched/build-abacus-107-verify-frequency.sh
/home/scc/sa25038033/opt/abacus-patched/build-vfreq-107-28570.out
/home/scc/sa25038033/opt/abacus-patched/build-vfreq-107-28570.err
/home/scc/sa25038033/opt/abacus-patched/packages/abacus-periodic-current-debug-lineage.git.bundle
```

### 本机

- SSH/TOTP 辅助程序：
  `C:\Users\15425\AppData\Local\Temp\abacus107-migration-20260728\ssh107.py`
- 该程序从临时环境变量读取 TOTP 种子，没有把种子写入脚本。
- 基线阶段总结：
  [ABACUS_周期体系电流bug调试阶段总结_20260727.md](<E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流bug调试阶段总结_20260727.md>)
- 旧版完整固化包：
  `E:\agent projects\codex\abacus代码检查\packages\ABACUS_fullband_Lowdin_f086_2cab0f7cf_20260727.tar.gz`

## 13. 证据索引

### Git 与源码

- GitHub：
  `https://github.com/memii-x/abacus-periodic-current-debug-lineage`
- 107 clone：
  `/home/scc/sa25038033/src/abacus-periodic-current-debug-lineage`
- legacy 新 worktree：
  `/home/scc/sa25038033/src/abacus-periodic-current-debug-lineage-worktrees/legacy-lowdin-verify-frequency-7b99985c0`
- Endpoint-A 新 worktree：
  `/home/scc/sa25038033/src/abacus-periodic-current-debug-lineage-worktrees/endpointA-lowdin-verify-frequency-28d013be6`

完整版本：

```text
7b99985c083f657d0b98d881084504bb9d59599a
28d013be6c9fc552b48fce0a91e6e32e92300403
2cab0f7cff3ea80300a9e5629fde7407318bfc83
7b6a281c6ea5560735d878609c7a6dc0cb0f2a52
70f5df450f2ad2620ebc8689d22c1526264de870
```

### 二进制

```text
/home/scc/sa25038033/opt/abacus-patched/current1-legacy-lowdin-verify-frequency-f086-20260728/bin/abacus_current1_legacy_lowdin_verify_frequency_f086_7b99985c0_107
SHA-256: 82f70e743732631dd425ed02d00e5483182600adda4efdd82b1c3a7b72f65cff

/home/scc/sa25038033/opt/abacus-patched/current1-endpointA-lowdin-verify-frequency-f086-20260728/bin/abacus_current1_endpointA_lowdin_verify_frequency_f086_28d013be6_107
SHA-256: 8cb3f1b536158c4f4ca6a2978b89b7482133a44c945a389b2fcf59174ac0e924
```

### 调度与 CI

- 107 旧版编译：Slurm Job `28429`
- 107 新版编译：Slurm Job `28570`
- GitHub Actions：
  `https://github.com/memii-x/abacus-periodic-current-debug-lineage/actions/runs/30340306310`

### 已准备算例

```text
/home/scc/sa25038033/abacus-runs/mos2-current1-fullband-lowdin-f086-dt0010-k1212x1-2500-20260726
/home/scc/sa25038033/abacus-runs/mos2-current1-endpointA-fullband-lowdin-f086-dt0010-k1212x1-2500-20260727
INPUT SHA-256: 1c7c9db657287ff47e4108420a60576e8190236cd53a96346a516a638b81858e
```

两者均未提交。

## 14. 自检

- 继承内容被误当新增：未发现。B-20260727 的平台 shift、Löwdin 根因和 \(J=dP/dt\) 数值只作为基线背景，没有重新计入新增结果。
- 计划被误当完成：已区分。2500 步正式计算、CI 修复、单元测试执行、GPU 路线和 `$PATH` 安装均未写成完成。
- 精确数值无来源：二进制 SHA、INPUT SHA、Job ID、资源上限和完整 commit 均来自本任务已有工具回执或仍可读取的 Git 对象；`getcwd()` 根因和凭据轮换状态明确写为未核实。
- 短 SHA：版本身份均给出完整 40 位 SHA。路径和分支名中保留的短后缀只是既有命名，不作为版本证明。
- 后期修正遗漏：已纳入三次目标修正、提交前暂停、编译完成但未加入 `$PATH`、GitHub Actions 与 MPI 正式构建的区别。
- 凭据泄露：没有复述密码、TOTP 种子、私钥内容或私钥路径之外的敏感材料。
