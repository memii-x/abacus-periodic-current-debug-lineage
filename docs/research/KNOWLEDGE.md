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

## 母态复用与静态响应估计

维护正文在[静态响应学习页](../learning/static-response-estimators-and-reporting.md)，实现技术入口在项目[RT-BEC METHOD](../../../../analysis/linear-response-convergence/bec-materials/METHOD.md)。原生母态、约简、继续传播及七材料运行已有真实证据；旧“仅合成合同”状态只适用早期工程快照。正式native与controller分开标source/binary身份，已退休exact-image候选不等同于当前native-WFC continuation。

- 方法脚本：`analysis/linear-response-convergence/bec-materials/dojo-235/analyze.py`；`analysis/current-polarization-consistency/dojo-tzdp-jp/plot_hse_51895.py`；`analysis/alp-alas-cross-force-coefficients-20261009/force-extrapolation/report.py`。原始/扣初值/匹配zero、半程预测/实测平台、ASR前后分别保留。
- WS2原生窗：`analysis/ws2_full_comparison_20261017/paper_1fs_windows/{analyze_1fs.py,analyze_cycle_bins.py}`；详细边界见[原入口](../../../../analysis/ws2_full_comparison_20261017/paper_1fs_windows/README.md)及AG-84。论文原文的场幅约定和强度疑点未由本审重新查证。

<a id="research-routing"></a>
## 研究方向、分析复用与展示版本

[10方向/五主线](../../../../studies/research-directions/README.md)与[分析总入口](../../../../analysis/README.md)负责导航。问题/观测量/判定标准不变时复用canonical分析，作业/日期/参数变化不自动新建顶层；历史快照放所属history。891029ed只同步74条中央分析路径字段，不改变科学状态；40旧链接删除/34保留是该次库存，不自动清理剩余入口。组会v4、稿件和结果表保留各自原始版本/条件；用户展示删减不删原始科学数据。

<a id="bridge-state"></a>
## 浏览器与桥接会话状态

连接器、provider ID、JS对象与标签生命周期按实际会话重新发现；原MCP回执不能证明新回合端到端成功。继续消息保留新的user identity，不冒认原回合verify；全文hash/网页完整结束与callback分别核对。权限拒绝和后续人类明确授权是不同事件；本审未发送网页、MCP或跨聊天消息。

## 匹配响应、初值与因果history

[维护入口](../learning/matched-response-and-causal-history-boundaries.md)集中导航own-Q0、签名/三幅值拟合、PYATB截断和补偿负结果。正文保留在原分析；逐条科学状态由C-110/111、AG-86–89限定。旧C-109为历史交付，不覆盖当前Note；初值、方法、采用和物理接受分别记录。

<a id="alas-periodic-force"></a>

## 匹配系数、周期力与偏置谱

[统一方法入口](../learning/bias-probe-and-coefficient-boundaries.md)导航原脚本与适用条件，结果正文留原分析。AlAs给定频率八组统计已复算；全窗选频/平移窗是敏感性，不是held-out验证，不替换Note系数。当前逐阶ASR见C-112；BTO原dark与paired response分开，网格、窗长、线性和程序终态分别核验。

## 当前方法入口补充

- 保持阶跃的离散Laplace电导转介电采用同一$s=\gamma-i\omega$：$\epsilon(s)=1+\sigma(s)/(\epsilon_0s)$；有限脉冲必须使用实际有限场分母。唯一[脚本及报告](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-k14-final-20261103-laplace/REPORT.md)，旧实频分母版本已被取代。
- 不默认追加完全无场dark或扣背景；零偏置加脉冲对照与dark不同。用户要求、first-order和14/20fs母态条件统一在BTO PLAN，不另建流程。
- PT相同候选fresh/原方程/Gram/H门与材料P/J误差分开；same-step previous-SCF猜测只作初值，跨源码比较须显式身份过渡及相同实际场。脚本和结果只维护在frontier原入口。
- Note选用MoS2图B（轴标倍率），未据此替换unsuffixed主图；benchmark文稿不能将斜场+对称重构写成逐分量相除，两个步长不证明普遍h²，O(dt⁴)余项需额外假设。复用[Note原目录](../../../../analysis/systematic-rt-manuscript-20261021/)。
- WSL独立监督与资源终态释放见[唯一方法](../../../../studies/research-ops/local-wsl-runs.md)。本轮旧6核预留消失后新4核预留再次残留，原负责人实查后释放；不能仅用消息送达证明修复有效。

三篇实验论文的 2×2 阅读盲评与窗口交接见[11/12 审计](audits/2026-11-12-unified-project-memory-audit.md)；模型观察限于本组论文和提示。

11/19受影响方法入口包括 [移动离子源码审查](../../../../studies/rt-code-maintenance/rt-md-audit-20261119.md)、[CPU/GPU逐步与整段计时](../../../../analysis/rt-code-maintenance/gpu-local/CPU-GPU-general-acceleration.md)、[PYATB约0.05Å⁻¹网格措辞](../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/pyatb-mesh-wording-update.json)。PYATB官方floor与项目ceil来源差异留原审查；半程误差须用同设置完整轨迹验证，旧跨批0.3%不再作协议误差界。查账摘要仅定位，缺条件时展开原入口，token节省仍未实测。

11/23受影响入口。逐原子同一步比较保留SCC/重叠力及原始净力，跨机器/前缀差异单列；[传播阈值诊断](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/README.md)、[电荷外推配对](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/coarse-hfo2-mos2/mos2-force-stability/733621.mu01/no-extrap-local/README.md)。基组与网格附件见[教师交付包](../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/basis-and-pyatb.zip)。文件定位与WSL操作按[当前项目规则](../../../../AGENTS.md)和[后台任务专题](../../../../studies/research-ops/local-wsl-runs.md)按需查阅。

近期任务看板复用集群队列和独立监督回执，区分运行状态、明确待分析和分析证据缺失。125补查近30天历史，235未登记且未被观察的短作业可能遗漏；前台刷新、离线快照和证据链接见[原使用入口](../../../../studies/rt-run-monitor/README.md)。本审核4项刷新/证据回归通过，未重开桌面服务。

12/2按源用户授权同步11/30已核证结果及新增动态，解决旧主表停在11/26的交接。写者认领的年龄只作定位信息；归档以原任务交付、后台进程/作业终态及用户授权为据，暂停范围保留。逐项证据见[本次同步与认领报告](audits/2026-12-02-authorized-sync-and-claims.md)。

12/3开发入口补链。[在位Hubbard电流实现与受限验证](../../../../analysis/rt-code-maintenance/history/rt-hubbard-current/REPORT.md)；[非共线混合规范力交付](../../../../data/rt-spinor-hybrid-force/delivery.json)；[普通full-k与固定框架三路同条件计时](../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/history/three-route/README.md)。V3续算保存自旋双分量、四分量密度和预测历史，旧V2兼容实读条件见[原恢复回执](../../../../analysis/full-field-subgroup/soc-native-performance-20261202/verification.json)。测试通过范围与材料闭合分开记录。

12/7 后继：实时光电导归一所用场面积须能与传播中 A 的区间场闭合，检查 Heaviside 端点采样与传播实际区间的差异。[CoF₂ 同数据双口径](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/day1-rt/REPORT.md)。Slurm 分配下的点号 step ID 查询使用不带 -X 的 sacct，顶层 allocation 仍用原分支。[项目只读查询说明](../../../../studies/rt-run-monitor/README.md)。

12/10 后继。SnSe 首轮卡在 BLACS/MPI 接收，单 rank 试探与仅切 OFI 均未放行；按 /proc 核对 rank 实际分核及连续 GV 迭代后恢复。区分启动门和 SCF 科学收敛。[最小诊断/重试顺序](../../../../studies/autonomous-rt-research/snse-day1-repair-20261210.md)。看板完成态入口沿用 [回执中的任务分组、说明和分析链接](../../../../studies/rt-run-monitor/README.md)。

### 12/14 可复用入口

- sHG 分开检验同几何、同极化分支、相同收敛精度。Si₂ 后续六步热启配对 113.32→65.47 s，CoF₂ 旧配置一次对角化回退反而 208.11→263.26 s。曾有移植版 18 个 S(k) 全部非正定，不能凭动态库检查替代材料检查。[初猜对照](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/convergence-study/REPORT.md) · [重叠矩阵](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/convergence-study/overlap-comparison.json)
- 小网格上冻结 XC 符号和同支力差分用于定位问题。[残差诊断](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/cof2-floor/REPORT.md)仅限 18 点。移动计算用原生含场力，跨胞时核周期像，电流积分与离子极化分开。
- [看板](../../../../studies/rt-run-monitor/README.md)按完整作业步、目录与实际输入区分保留节点上的并行轨迹。看原生终态和取消证据，防止旧快照或外层假零覆盖。Hub 完成唤醒仅限可确认归属，跨窗口续办复核同一交付。
- [项目约定](../../../../AGENTS.md)与[研究入口](../../../../studies/research-ops/README.md)按用途留记录。临时分析直接交付，回执关联实际输入，摘要不抄身份链。查作业保留原作业和后继的区别。

### 12/17 复用方法

- [量子核与 RT 并行教学](../../../../studies/rt-tddft-dialogue-knowledge/12-quantum-nuclei-and-rt-parallelism.md)区分构型采样和持续核动力学。
- [续算拼接](../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533-resume40-20261216/segments.json)按绝对电子步和离子步对齐。40 fs 重放只保留旧轨 q4000，新轨从 q4001 起。Hub 核缓存锚点及完整前缀再增量读，按分钟串行采样。外层 STOPPED 时查数字作业步，续算仅计 6000 个新步。归属并列先核回执的 source_session。
- 零偏置固定离子可直接开探针。有场支减暗态后按探针起点配对，核矢势、后窗与展宽。[BTO 复算](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/RE-zero-58719/compare.py)
- [项目入口](../../../../AGENTS.md)按需直用项目记忆工具。每日协调与审计并发时由每日统一派发，审计记录证据与待办。

### 12/21 工作方法

- [TD10 开发共识与排错](../../../../studies/rt-code-maintenance/td10-development.md)由主题写者维护。比较时配对体系、原子数、实际 k 点、核数、时窗、阈值和存档节奏，推进与整次分别计时。[v0.3.1 规模扫描](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/full/README.md)只看 23 组推进，64 核有 21 组快于 32 核，中位 1.172 倍，选单轨速度和整机吞吐时分开判断。
- Hub v3.7.7 从 Windows 默认 WSL 发行版与已运行列表判断能否读取，关机沿用缓存。仅为查看状态不唤起 WSL。[看板入口](../../../../studies/rt-run-monitor/README.md)

### 12/24 排错与阅读入口

- [开发指南](../../../../studies/rt-code-maintenance/td10-development.md)区分输出策略、传播条件与存档兼容性。out_freq_elec 按自洽迭代计数，estep_per_md 为电子步与离子步关系。拒绝试算不能推进时钟或发布端点。参考[输出和续算审查](../../../../studies/rt-code-maintenance/td10-architecture/gemini-round2.md)。
- 核速度相位要同步处理轨道、非局域赝势与连接项，中心位移导数只计一次。[单中心氮模型](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/velocity-boost/README.md)与[空间块一阶余项](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/velocity-phase.md)限协变性和近似诊断。周期体系用 [CLAIMS](CLAIMS.md) 所列三组对照。
- Hub v3.7.8 在 125 核数字步及输入，235 由 PBS 输出、回执与 START_CASE 追子目录。初帧不计作已推进的一步，电子迭代单独显示。[监控入口](../../../../studies/rt-run-monitor/README.md)
