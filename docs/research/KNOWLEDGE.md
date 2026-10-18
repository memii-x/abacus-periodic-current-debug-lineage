# 可复用知识与方法索引

按问题读取本页及对应专题；历史逐次审计积累的原文保存在 [2026-09-28 前知识快照](history/KNOWLEDGE-through-2026-09-28.md)。方法入口不替代源码、输入或原始数据身份核验；科学结论以 [CLAIMS.md](CLAIMS.md) 和 [缺口](AUDIT_GAPS.md) 为准。

## 按问题选脚本

`skill/scripts/` 指 `E:/CodexData/.codex/skills/abacus-rt-analysis/scripts/`；其余路径相对项目根。先核对输入合同，再调用具体函数；表中的材料脚本保留原案例假设。

| 问题/检索词 | 可复用入口 | 输入与适用边界 |
|---|---|---|
| 场零对照、zero、差值图 | `skill/scripts/response_diagnostics.py`: `align_pair`、`compare_zero`、`plot_zero_comparison` | 已明确单位、分量与独立时间轴的数组；只在重叠时间窗插值，原始场/零场共用纵轴，差值主图可独立缩放 |
| 力、Born、原子平均、振荡抵消 | `skill/scripts/response_diagnostics.py`: `force_diagnostics`；`analysis/systematic-rt-p1-20260917/processing/tensor-fit/fit_linear_tensors.py` | 前者用显式原子组/时间窗描述振荡；后者是力/Berry 张量案例，固定 0.10 fs 力间隔与案例清单须重新核对；不自动认证对称等价或 Born 电荷 |
| 时间步、dt、Richardson、曲线比较 | `skill/scripts/response_diagnostics.py`: `align_pair`、`series_metrics`；`TEST_FAMILIES.md` | 同物理初态/场/采样口径，逐观测量比对；函数仅对齐和描述曲线，不自动给收敛阶或 Richardson 通过结论 |
| 批量材料、J/P/F 图集、atlas | `skill/scripts/batch_atlas.py` | 显式 JSON 与规范化 NPZ 数组，保留各原子；原始 ABACUS 加载与单位转换由调用者先完成 |
| 吸收谱、FFT、epsilon、sigma | `work/abacus-periodic-current-debug-lineage/tools/02_postprocessing/rt-tddft-tools/plot_absorption.py` | 电流/偶极与场匹配；核对时间索引、dt、窗口、阻尼和场方向；尚未在本轮真实材料验证，Studio 占位适配器不可替代它 |

`batch_atlas.py` remains a curve/window renderer; it does not fit response tensors.
For requested estimates, `response_diagnostics.py` consumes aligned numerical
arrays and records the declared window, estimator and intercept choice. The
case-specific Dojo extraction at `analysis/sg15-dojo-field-zero-20260929/refresh_atlas_response.py`
adds plateau secants and ramp OLS without symmetry projection; do not treat its
fit as generic skill integration, independent-sample uncertainty or scientific
acceptance. Plot style and reporting limits are summarized in
[`rt-analysis-skill`](../../../../studies/rt-analysis-skill/README.md).

For field/zero pairing, `gdir` is provenance rather than a matching gate; retain
differences in the run record. SG15/PBE and Dojo/PBEsol are separate calculation
families, so cross-family differences are descriptive and do not isolate a
pseudopotential effect.

## 运行身份与作业生命周期

- 运行身份连接源码完整 commit、二进制 SHA-256、INPUT/KPT/STRU、调度器记录和输出。Review packet、Job、Run、调度器完成、产物完整与科学接受是不同状态。
- 直接提交时，Agent 在 pending 只记作业号、目的、关键参数和运行目录；分析后补结果简述、问题及后续。完整身份引用回执与 [RUNS.tsv](RUNS.tsv)，避免重复抄写。
- 项目根 `tools/rt_preflight/check.py` 对最终脚本/输入做只读单例或显式批量预检；共享脚本可覆盖多例，逐例仍需工作目录、调用和输出身份。它不检查 ABACUS 参数的物理合法性。Windows Bash 不可用时语法项为 `not_checked`，须人工复核。
- `tools/rt_run_monitor/status.py` 查询单作业；`tools/rt_run_monitor/batch_status.py` 按 SSH 目标合并 `squeue/sacct` 查询。只读结果默认紧凑，完整收据按需取。历史 53705 的真实调用验证了 FAILED 127:0 与日志提示；单次耗时不是通用性能保证。见项目根 `studies/rt-run-monitor/README.md` 和 `studies/rt-agent-skill/README.md`。
- RT Studio 的 Project/Job/Run 记录只用于其自身管理的任务；直接 Slurm 作业号不会自动生成 Studio Run。Studio 曲线监测与查看器暂缓。见 [作业生命周期学习](../learning/08-reproducibility.md)。

## 材料算例检索与共享资源

历史检索按材料 → 案例 → 关键输入、源码、job/目录；后处理可选，源码不同不自动排除。唯一索引为项目根 `studies/systematic-rt-validation/case-index.md`，选例和资源规则为 `case-selection.md`。已知 bug 输出不作正确性参考，历史复现保持原参数。

全部 Agent 的本地计算/编译共享12逻辑CPU，14需明确批准；普通材料可从2MPI×6OMP起步，并发按余量分配。`tools/rt_resources.py` 原子锁预留、owner/ID核对与确认进程停止后释放；实现尚未测试，不代表实际绑核验证。原最多6核/2任务默认已被用户接受的共享12核政策取代。

## J、P、力与场零对照

- 分析先明确分量坐标、单位、采样时间和相同运行身份，再检查 $J$、$P$、力与场。$J=dP/dt$ 同时报波形相关、幅值比、最大残差与积分闭合；拟合缩放只比较形状，不能代替单位验证。
- 有匹配零场时，对每个物理量和方向保留“场减零场”主图，并在同一组合图中给原始场/零场上下文。原始量小到接近数值噪声时，结合原始分量与绝对尺度判断；文件打印精度不能直接当数值精度。
- Born 有效电荷先看各原子力响应、同物种离散、时间振荡和跨物种抵消。物种平均不等于对称等价平均，也不能把全体系抵消自动归因于稳定单原子响应。极小 $\Delta E$ 会放大 $\Delta F/\Delta E$ 噪声；严格零场值优先用可分辨的 $\pm E$ 中心差分。
- 大批量未知异常优先按材料浏览 J/P/F 分量图；单参数扫描用同轴叠加或明确归一。已实现的 `abacus-rt-analysis` 规范化数组图集只做描述性展示，不自动归类稳定性。真实材料入口、适用边界及脚本见项目根 `studies/rt-analysis-skill/README.md`。
- shifted-erf 的 $k,c,t_0,\eta$、物理时长和实际步数须按版本核对；不同 $\eta$ 的最终 $(k,c)$ 不是简单水平平移。半程镜像的离网格中心和反射时刻必须插值，候选对称性不等于半窗留出或生产节时。见 [场选择与镜像学习](../learning/2026-09-24-field-selection-and-mirror-interpolation.md)。

## 响应、频谱与验收

- 线性吸收谱、非线性响应和强场诊断适用门不同；频谱必须记录电流/偶极分支、时间窗、场谱与单位。RT Studio 的 `abacus_absorption` 仍有 dry-run 占位；不能把工具列表当成实际频谱验收。
- 二阶或交叉张量至少分离匹配的正负场、零场、幅值与步长效应。单正号 E/2E/3E 的代理拟合、失败作业的上升沿和 `COMPLETED 0:0` 都不足以宣布最终 $\chi^{(2)}$。
- 对很小或严格零的横向分量，报告绝对差和可解释的非零尺度；不能仅凭相对百分比。只有固定物理的 $h,h/2,h/4$ 且比值趋于 4 才有二阶外推依据。
- 共享学习入口：[时间离散](../learning/02-time-discretization.md)、[电流/极化/频谱](../learning/04-observables.md)、[科学证据](../learning/07-scientific-evidence.md)、[场单位与零场差分](../learning/2026-09-28-field-units-and-timestep-diagnostics.md)。

## 源码、矩阵与探索性候选

- 非正交基中 ordinary 密度、协变 $SPS$ 与系数空间 $PS$ 不可混用；固定离子/固定交换核条件下的 Fock 线性不能扩展为完整 HSE Hamiltonian 的严格中点等式。
- sHG/HSE 的输入密度 frame 与输出 operator frame 分别处理；端点观测量与传播中点 Hamiltonian 是两个时间层问题。见 [HFX 与规范相位](../learning/05-hfx-gauge-frames.md) 和 [接受态边界](../learning/2026-09-28-rt-accepted-state-boundary.md)。
- Berry link 阶数、q-cache、准静态补偿与 symmetry/DMR 加速均有局部探索结果；未闭合的 P/J、metric/frame、多 MPI、材料和墙时门保持未决。不能由 dirty 树或小矩阵等价推断正式生产改进。
- 外部无顶层 Git 的迁移快照是工作资产，不生成正式源码谱系；历史路径兼容视图不是第二份 canonical 原始数据。见 [版本谱系](VERSION_LINEAGE.md)、[MPI/OOM](../learning/06-mpi-and-oom.md) 和 [复现学习](../learning/08-reproducibility.md)。

## 本地RT源码维护与official-first候选

- 修改入口：项目`studies/rt-code-maintenance/README.md`；official-first迁移路线：`studies/rt-code-maintenance/official-baseline-integration.md`。候选`docs/developers_guide/rt_private_baseline.md`维护源代码合同，旧分阶段“尚未接入”是历史回执；当前摘要查C-087/088与AG-57/58，不按日期段落推断状态。
- 源密度的A、传播A_prop、arrival A_state和旧HR自己的E分别标记；common-phase历史refold不改端点平均为严格中点。纯换像同时作用C、conj-first DMK、HR/SR及accepted EXX；k-only相位不替代连接项。实际代码与支持边界以候选合同为准。
- 固定正占据列、weighted polar（Procrustes）、fractional occupations、cadence、Gram TSV和分布式PZHEEVD/PZGESVD的条件统一查[占据子空间](../learning/03-occupied-subspace.md)，脚本/测试入口为候选`module_rt/test/test_{occupied_lowdin,occupied_lowdin_parallel,fixed_occupied_set,evolve_selected}.cpp`。不把smearing尾部当严格空带，不以小矩阵/局部微基准认证材料精度和净速度。
- physical-time shifted-erf用`td_erf_rate/t0/amp`（fs^-1/fs/V/Å）；保留`td_error_k/t0/amp`兼容，混合别名同一量拒绝，输出canonical names。候选profile/parser来源与范围查VERSION_LINEAGE；旧c-input和电子步t0不能混为此实现。
- 补偿history curvature提取入口为`build_rt_defect_fold_curvature_payload`，位于补偿工作树`rt_defect_fold_derivatives.{h,cpp}`；normal/lagged、common phase与Ry→Hartree合同查维护guide。现有构建/聚焦CTest不认证driver的schema/identity或材料稳定性（C-089、AG-54）。
- Git审查区分ancestor、patch-equivalent和remote ref；无upstream不证明未发布，失败空ls-remote不证明远端删除。固定账本与runtime source是不同职责，不把ledger branch合入源码，不因clean删除工作树。

## 共享记忆写入

使用固定 `.project-memory.yaml`。任务只写稀疏 pending delta；topic 写一次、每条选一个 `@current/@run/@method/@open/@history`，已有 v1 无需改写。统一审计按 `new/refinement/duplicate/conflict/supersession` 分类、核证后立即按主题整理；证据不足保持 provisional/open。细节见 [协议](PROJECT_MEMORY_PROTOCOL.md)，旧记录在 [知识快照](history/KNOWLEDGE-through-2026-09-28.md) 和历次 [审计](audits/) 中可追溯。

任务意图、作业实例和分析产物现在通过 [科研任务与产物治理](../../../../studies/research-ops/README.md) 的旁挂索引关联；方法门集中在项目工具的 [`method-rules.md`](../../../../tools/research_ops/method-rules.md)，不把旧 `RUNS.tsv` 的混合 `state` 当作实时状态。电场协议、全局带隙/k 点和“先结构/参数收敛、再静态带边、再 RT”的经验必须在任务卡中引用对应规则后才能进入正式计算。

## 完整子群、网格、H 闭合和原子残差

共用解释只维护在 [学习页](../learning/sewing-grid-and-scf-closure.md)。可复用入口与条件：

| 查询 | 正文/脚本（相对项目根） | 范围 |
|---|---|---|
| full-field-subgroup / fixed_sewing_frame / grid45/48 | `analysis/full-field-subgroup/analyze_observable_grid_20261011.py`；`studies/shg-kpoint-symmetry/README.md` | 实际网格、共同钟、same-grid symmetry 与 full-grid error 分开；Si 短窗，非长期收敛 |
| causal-curvature / H closure / unmixed / shadow-H | `worktrees/develop-compensation-coupled-20261009/docs/advanced/input_files/rt-accepted-curvature-history-development.md` | current trial 不早晋升；连续 H 差分不认证 unmixed fixed-point error；独立 provider 仍 open |
| LiNbO3 even force / oxygen transverse | `analysis/linbo3-li-even-force-20261009/{analyze_li.py,analyze_other_atoms.py,extract_force_comparison.py}` | +/-Ez 和零场；单幅值/原子对应及收敛未闭合 |
| AlP / AlAs kappa / FCC translation | `analysis/alp-alas-cross-force-coefficients-20261009/{analyze.py,plot_raw_fx.py,translation_spread.json}` | 正号 yz secant，保留异常原子；AlAs 未到平台 |
| ChatGPT research bridge / followup | `C:/Users/15425/.agents/skills/chatgpt-research-bridge/SKILL.md`；项目 `tools/chatgpt_bridge/bridge.py` 仅转发 | 全局正文一处，明确 Project URL；补发新消息/新回执；不停止生成；受限 CLI 拒绝不算成功 |

共享理论导航的 8 份历史同步文档本次 SHA 全匹配；U+0007 arg 排版已修，AG-49/54 不因导航同步关闭。个人 bridge 不作为本项目已发布代码；本次未发送网页消息。

## 当前原始图集、力来源与WS₂后处理

| 查找关键词 | 维护正文 / 脚本入口 | 当前适用门 |
|---|---|---|
| raw-first / separate-dt / force per atom | [原始图集](../learning/raw-atlas-and-signed-response.md)；项目 `analysis/dojo-linear-raw-by-dt-20261014/build_raw_atlas.py` | native初值与逐原子；旧mean-force外推仅历史 |
| natural vnew / actual overlap / clean timing / empty-row | [接受态与力来源](../learning/accepted-state-force-and-clean-timing.md)；`analysis/full-field-subgroup/audit_scc_pair.py`、`compare_clean_timing.py` | accepted身份、on/off、BLACS、打印界、短长窗分开 |
| WS2 shift current / centered T / restart step501 | [WS₂方法](../learning/ws2-signed-current-and-restart.md)；`analysis/ws2_shift_current_summary_20261013/plot_intent_groups.py`、`smooth_rise_2p80.py` | odd/even、窗口/2D单位、正常退出不等于完成 |
| signed J/P / chi_xyz / mirror-x / PRL89 | [符号与约定](../learning/raw-atlas-and-signed-response.md)；`analysis/alp-alas-nonlinear-sign-audit-20261014/audit_sign.py` | 真时钟/取向/factor4仍open |
| endpoint metric / PR8145 / LibRI ordinary NAO | 项目 `analysis/upstream-pr-review-20261014/ci-audit/README.md`、`hse-phase-pr-draft.md` | endpoint非平均S；LibRI需要ordinary-NAO密度表示，Fourier本身不是换基；private f617不能认证upstream staged HSE |

## 2026-10-19 新增按需方法入口

- **RT response solver / native memory**：维护正文在 `studies/rt-response-solver/README.md`；observation pairs 要求同 accepted source/backend/binary/material/mother snapshot/field/layout，F/P 使用实际共同物理时刻，raw、initial-constant、matched-zero 分开，Berry branch 保留 lattice quantum 与整数 branch shift。当前 execution client 的 full-BZ mother、reduced/subgroup、modulo-G 和 lifecycle gates 都是工程合同，不能替代真实 ABACUS 运行。
- **大步长外推**：LiNbO3 `.05/.10 fs` 可作为 Richardson 诊断，但两点 h² 是假设；先分别看 force/Born 与 J/P integral closure，不能把 tight-SCF 改善归因于单一变量。HfO2 `.01/.02` 必须按方向、SCF、场/零场和共同物理钟拆开。
- **任务/作业/分析索引**：固定 `RUNS.tsv` 14 列不改写；使用 `TASKS.tsv`、`JOB_INDEX.tsv`、`ANALYSIS_INDEX.tsv` 记录意图、作业实例和产物，查询时显式区分 scheduler/program/analysis/science 状态。
