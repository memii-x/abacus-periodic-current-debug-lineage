# MoS₂ occupied-only beta7 吸收谱对照设计

日期：2026-08-09

## 1. 目标

重新建立此前因 Runtime 身份错误而缺失的吸收谱算法对照。新任务使用
ABACUS beta7 的纯 occupied-only 传播与活动子空间 Löwdin 正交化，不包含
后续精确 sHG 中点相位修正。结果与现有 f097 legacy/native 四个时间步的
MoS₂ 吸收谱比较。

本实验回答的是：

> beta7 occupied-only 版本与已有 f097 legacy/native 版本的吸收谱是否存在
> 可分辨差异？

由于两组来自不同源码母版，不能把全部差异严格归因于 occupied-only 这一处
源码改动。若后续需要严格因果归因，应增加同 beta7 母版的 full-band 对照。

## 2. 固定源码身份

唯一允许的新任务源码版本：

- 分支：`codex/beta7-occupied-propagation-20260804`
- 完整 commit：`5a96e82ee1505832898576d1ff0b873c9f4c37be`
- ABACUS 版本线：`v3.11.0-beta7`

该提交在初始 SCF 后由占据数确定各 k 点固定活动带前缀，只传播活动占据列，
并只在活动子空间执行 Löwdin 正交化。初始空带不传播、不参与正交化。

明确排除：

- `b925a3b369359a8388b2f09a0a621b9e48b817cd`：精确 sHG 中点相位；
- `d10ab1b708e649858fde2a345eccbee63783e025`：occupied-only 与精确中点相位合并版；
- `da4918481ee7ad1589ebe644eae74318974eff5c`：合并版再加 endpoint-H/S 修复。

版本关系已由 Git 谱系和研究总账固定，后续不重复做历史考证。首次构建
`5a96e82...` 时登记 binary SHA-256 与 RT Studio Runtime ID；以后直接复用。

## 3. 对照与运行矩阵

已有 native Runs 保留，不重新提交：

| dt (fs) | 已有 Job ID | 已有 Job |
|---:|---:|---|
| 0.0024 | 47722 | `mos2_k881_dt00024_abs25_base_native_125_r1` |
| 0.0048 | 47723 | `mos2_k881_dt00048_abs25_base_native_125_r1` |
| 0.0096 | 47724 | `mos2_k881_dt00096_abs25_base_native_125_r1` |
| 0.0192 | 47725 | `mos2_k881_dt00192_abs25_base_native_125_r1` |

新增四个 occupied-only Jobs：

| dt (fs) | 新 Job |
|---:|---|
| 0.0024 | `mos2_k881_dt00024_abs25_occOnly_beta7_r1` |
| 0.0048 | `mos2_k881_dt00048_abs25_occOnly_beta7_r1` |
| 0.0096 | `mos2_k881_dt00096_abs25_occOnly_beta7_r1` |
| 0.0192 | `mos2_k881_dt00192_abs25_occOnly_beta7_r1` |

每个新 Job 从对应 native Job 派生，保持其 INPUT、STRU、KPT、结构、轨道、
赝势、k 网格、z 方向 impulse、场参数、物理时长、电子步数和输出频率。
唯一计划内变化是 Runtime/executable。

## 4. RT Studio 科学项目

使用一次 `prepare_sweep` 同时声明科学项目和四个独立 Job：

- workspace Project：`project_4ac21aeef51bc44b`
- scientific Project：`mos2_absorption_occ_only_beta7_20260809`

四个 Job 在创建时即绑定同一个 scientific project，不做事后补绑。

预期远端布局：

```text
/public/home/hlx/zya/work/
└── mos2_absorption_occ_only_beta7_20260809/
    ├── mos2_k881_dt00024_abs25_occOnly_beta7_r1/
    ├── mos2_k881_dt00048_abs25_occOnly_beta7_r1/
    ├── mos2_k881_dt00096_abs25_occOnly_beta7_r1/
    └── mos2_k881_dt00192_abs25_occOnly_beta7_r1/
```

不得把 Job 直接散落在 `/public/home/hlx/zya/work/`。

## 5. 并行与调度

沿用已有 MoS₂ k=8×8×1 吸收谱布局：

- Profile：125 Slurm；
- partition：`64core`；
- account：`hlx`；
- nodes：1；
- MPI ranks：4；
- OpenMP threads per rank：16；
- 总 CPU：64；
- `I_MPI_PIN_DOMAIN=omp`。

即 `4 MPI × 16 OpenMP`。该布局来自已有 MoS₂ benchmark，并且与 native
对照一致，不引入并行布局变量。

Runtime 替换只能修改脚本中可可靠识别的 executable 槽，不得重渲染或改变
节点数、MPI/OpenMP、partition、account 或 walltime。

## 6. 构建与 Runtime 登记

若 RT Studio 尚无纯 `5a96e82...` Runtime：

1. 从已推送 GitHub 的目标 commit 检出 clean 源码；
2. 按 125 已验证 beta7 工具链构建正式二进制；
3. 记录完整 commit、编译环境、二进制绝对路径和 SHA-256；
4. 将该二进制注册成专用 RT Studio Runtime；
5. 验证 Runtime 的 executable 与脚本槽一致。

不得使用现有 `d10ab1b...` occupied-midphase Runtime 代替。

如果编译在 Slurm 因资源或优先级长期 PENDING，可按项目 AGENTS.md 例外取消
编译作业并在 125 主节点直接编译；正式科学计算仍必须经 Slurm 提交。

## 7. Review 与提交门槛

`prepare_sweep` Review Packet 必须证明：

- 四个 candidate 都属于同一 scientific project；
- 每项 candidate validation 无 blocker；
- Runtime 精确指向 `5a96e82...` 构建；
- 每项 INPUT/STRU/KPT 哈希与对应 native Job 一致；
- 仅 executable/Runtime 和 Job/Run 身份变化；
- 远端目录位于统一项目父目录；
- 资源保持 1 node、4 MPI、16 OpenMP。

用户已明确授权提交。若 Review 与本规格一致且无新材料风险，则继续
Review → save → upload → submit，不再重复请求批准。每个成功提交必须获得真实
scheduler Job ID，并执行一次状态查询；PENDING 即足以确认 Run 已创建。

## 8. 运行与科学验收

运行身份验收：

- 四项均取得 scheduler Job ID；
- Run registry 记录正确 Runtime、executable 和输入哈希；
- 任务在同一 scientific project 与远端父目录；
- 完成后 scheduler history 为 `COMPLETED 0:0`。

算法接通验收：

- 输出显示 `active_bands_min/max < total_bands`；
- 没有 NaN/Inf；
- 输出点数和最终物理时间完整；
- 未出现精确中点相位或 endpoint-H/S 合并版身份。

后处理沿用既有吸收谱流程，但使用新的 `occOnly_*` 标签，不修改旧数据身份。
至少比较：

- `J_z(t)` 最大差和相对 RMS；
- `Im ε_zz(ω)` 在 0.5–25 eV 及 0.5–18 eV 的差异；
- 峰位、峰强和时间步收敛；
- 方法差异相对频谱分辨率是否可辨。

结果进入 `docs/research/RUNS.tsv`、`CLAIMS.md` 和 `CURRENT.md`。在结果
完成前只登记为 submitted/running，不提前写科学结论。

## 9. 失败处理

- 某个独立 Job 在获得 scheduler Job ID 前失败，不阻止其他 Job 提交；
- 路径、脚本槽或资源引用错误可在不改变科学意图时自动修复并重提；
- OOM、timeout 或任何科学参数变化需要重新确认；
- Runtime/executable 身份矛盾时停止相关提交，不允许回退到 Profile 默认二进制；
- 失败、取消和重试均保留独立 Run 记录。
