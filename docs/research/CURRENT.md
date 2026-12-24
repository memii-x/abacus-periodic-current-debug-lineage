# 当前研究状态

更新：2026-12-24。此页只放跨任务启动所需的状态和导航；逐项证据以 [CLAIMS.md](CLAIMS.md)、[RUNS.tsv](RUNS.tsv)、[AUDIT_GAPS.md](AUDIT_GAPS.md) 为准。此前按日期累计的原文保存在 [2026-09-28 前状态快照](history/CURRENT-through-2026-09-28.md)，其中旧调度状态不能当作今天的状态。

[12/24 增量审计](audits/2026-12-24-unified-project-memory-audit.md) · [12/21 增量审计](audits/2026-12-21-unified-project-memory-audit.md) · [12/17 增量审计](audits/2026-12-17-unified-project-memory-audit.md) · [12/14 增量审计](audits/2026-12-14-unified-project-memory-audit.md) · [12/10 审计](audits/2026-12-10-unified-project-memory-audit.md) · [12/3增量审计](audits/2026-12-03-unified-project-memory-audit.md)；[12/2认领核查](audits/2026-12-02-authorized-sync-and-claims.md)。

## 科学主线

- HSE/sHG 的 density/history frame 与 cached-left EXX 缺陷已有版本和运行证据；固定离子 49283 完整结束，但 projection 文件不直接给出 $N_\mathrm{exc}(t)$，不能以固定离子结果认证 TD+MD。见 C-036、C-059 与 [版本谱系](VERSION_LINEAGE.md)。
- 当前传播方向为 occupied-only、精确 sHG 中点相位与 endpoint H/S 一致性。准静态补偿已有受限短窗材料结果；AG-49/54的历史门保留；用户恢复后，PT已发布aa13并取得MoS2同INPUT 1.12fs材料对照，随后再次暂停；旧history负结果保留，Si后段Hermitian门失败及闭环预测精度/成本仍open（AG-86）。
- $J$ 与 $dP/dt$ 的幅值、波形、残差和积分闭合须分别验收；TZDP k12 改善幅值比，k24 仍有约 0.78% 差异。不能套统一缩放或据此改电流单位。见 [可复用方法](KNOWLEDGE.md)。
- 弱场、Born 电荷、二阶响应和吸收谱必须按对应的零场、符号、幅值、时间步、k 网格及运行身份门解释。HfO₂ Dojo 横向 $\Delta P_z$ 的两步长结果仅强烈指示 $h^2$ 离散误差（C-079）；AlP 正号交叉场与 AlAs 失败作业的上升沿/力值只作筛选（C-080、C-081、C-083）。
- LiNbO₃ Dojo order-2 jobs 53756–53758 已核实 exit 0、436 个电子步与 88 个力帧，运行日志报告 `BERRY_LINK_ORDER active=2`；单幅值奇偶分解和 E²+E⁴ ramp fit 仍是探索性诊断，不验收静态张量（C-082；AG-51）。
- Berry order-2/3 与 q-cache 保持 opt-in 候选；局部 link 精度或矩阵等价不等于完整 P/J 精度、端到端净加速或生产放行。见 C-078、[缺口](AUDIT_GAPS.md)和[谱系](VERSION_LINEAGE.md)。

- 正式main当前为`06e679f01ca1727939663c2da08d580c960c60b4`，GitHub完整ref本轮匹配；clean checkout为此前核验。完整finite-A fixed-frame子群在独立develop9c8f发布，source-bound消费者、空行/列与MoS2干净短窗计时已有工程证据；补偿旧65b暂停快照与后继aa13材料结果分开，当前仍暂停；集成候选cf44已发布但未进入main，旧36741/97fd状态仅属历史快照。详见 [谱系](VERSION_LINEAGE.md)、C-090/091/092；发布和局部工程门不代表材料精度。

## 共享工作状态

- 固定账本位于此工作树；正式源码位于项目根 `work/abacus-periodic-current-debug-lineage/`。源码 commit、二进制、输入、运行和输出须形成完整身份链。`RUNS.tsv` 是运行索引，调度器终态不代表科学验收。
- 125/235 提交前按[项目规则](../../../../AGENTS.md)核最终输入并预检。按作业步读原生输出和调度记录，区分退出、交付与科学验收。临时查询或画图直接给结果，日常入口见 [KNOWLEDGE](KNOWLEDGE.md)。
- 科学后处理入口为 `abacus-rt-analysis` skill；J/P/F、零场差分、力/Born 稳定性、频谱和多例图集是模块，真实材料/频谱适用边界按 [知识索引](KNOWLEDGE.md) 和 [审计缺口](AUDIT_GAPS.md) 查询。
- Pending delta 使用 topic 与单条 `@route` 提示归属；统一审计逐条核证后立即按主题整理。运行提交的轻量记录为作业号、目的、关键参数、运行目录，分析后再补结果与问题。见 [协议](PROJECT_MEMORY_PROTOCOL.md)。
- 检索已支持紧凑作业事实、待审补充、问题到脚本索引及配置历史页回查；后续审计可用正文哈希定位变化。六项真实查询已验证，跨聊天自主复用率尚未评估。见 [检索改进](audits/2026-09-29-retrieval-improvement.md)。
- 旧 Berry 身份/精度冲突、部分会话 transcript 缺失、AlAs缺四符号/零场与h²假设、BTO网格/光谱及新工具的广泛真实算例验证仍未闭合；对应外部队列保持待审。见 [本轮审计](audits/2026-11-05-unified-project-memory-audit.md)。

## 按需查找

| 任务 | 入口 |
|---|---|
| 查作业号、输入/二进制身份、重试关系 | [RUNS.tsv](RUNS.tsv)；未合并记录用 `project_memory.py lookup --route run` |
| 查物理结论及适用范围 | [CLAIMS.md](CLAIMS.md) |
| 查未决冲突或下一步 | [AUDIT_GAPS.md](AUDIT_GAPS.md)、[IDEAS.md](IDEAS.md) |
| 查源码版本或候选分支 | [VERSION_LINEAGE.md](VERSION_LINEAGE.md) |
| 查测试矩阵 | [TEST_FAMILIES.md](TEST_FAMILIES.md) |
| 查方法、脚本与学习资料 | [KNOWLEDGE.md](KNOWLEDGE.md)、[docs/learning](../learning/README.md) |

- 任务、作业和分析的关联入口为 [科研任务与产物治理](../../../../studies/research-ops/README.md)：`TASKS.tsv` 记录科研意图，`JOB_INDEX.tsv` 分开记录调度器/分析/科学状态，`ANALYSIS_INDEX.tsv` 导航历史分析目录。旧 `RUNS.tsv` 维持 14 列，不从缺失的历史记录猜测对话来源或实时状态。
## 当前主题与下一步

- **E01 / R01 RT-BEC**：原生母态复用、约简、native WFC/Restart_td和稀疏采样已有真实运行；C-104旧“无真实SCF/RT”边界已被后继证据取代。Dojo235七材料/十四分支本地终态和196文件hash核对通过；半程反射+双步长估计仍是方法假设，FD匹配、MoS2面外ASR敏感性和介电差异保持open（C-108、AG-81）。复用 [技术说明](../../../../analysis/linear-response-convergence/bec-materials/METHOD.md)，不要新建另一套分析。
- **R02 J/P与HSE**：51895 HSE/SG15/TZDP615点从raw复算，严格峰差+0.0339895%、积分+0.0178703%、RMS0.0352376%；PBEsol/Dojo/TZDP728467完整14.4fs则为−3.08783%/−5.11970%/4.38007%。不同泛函/场/基组/网格不能作单变量归因（C-107）。NaClK12重试728607仅有提交证据；HSE RI的一段1fs配对已交付；新鲜进程重启缺陷、EXX力与新731199截断分别open（AG-83）。
- **R05非线性与E03稿件**（观察11/18）[K16新三幅值双步长结果](../../../../analysis/alp-alas-cross-force-coefficients-20261009/ilp64-k16/README.md)完整交付。AlAs外推χ²均值−83.45989pm/V，但峰峰/均值13.29%，Al二阶力系数对应37.14%；沿用h²假设，保留旧C-111/C-112条件。[稿件光学网格文字与交付](../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/pyatb-mesh-wording-update.json)已核；半程法仍需同设置完整轨迹检验。
- **运行与交付**（观察11/18）[AlP54935/AlAs54936快场12/12及慢场54944分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/ilp64-k16/README.md)已交付；[旧22³批次12支全失败](../../../../data/fd-matched-linear-20261106/nonlinear-k22/failure-audit-20261116-final.json)、0完整科学对照，部分signal9原因未核。[MoS₂54805/6→54841/2新配对](../../../../analysis/hse-bvk-boundary-audit-20261018/fresh-pair-20261108/continue-to14fs-20261112/README.md)已覆盖0–14fs，旧731199截断保留。BTO六谱已交付。
- **R03/R04/R06**（观察11/19 12:39）R04原负责人01a004fc已按用户要求暂停；MoS₂补偿长轨迹在5.42fs中点拒绝，已接受至5.40fs，两条原始参考先按用户要求SIGSTOP，12:39核实进程丢失、内存态中断；原owner已释放两份预留，恢复需用户指示及磁盘重启核查。[中断回执](../../../../analysis/quasistatic-defect-theory/history/pt-material-20261104/mos2-raw-9p6fs-post-pause-interruption-20261119.json)。[frontier §32.72–32.74](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)；R03同网格/逐原子门与R06旧约定继续保留。
- **R07 BaTiO₃** 12/17，58719 零偏置补算及[电子与结构分解](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/RE-zero-58719/REPORT.md)已交付。C-113 补充两种分解顺序。734859 的 50 fs 后继 736237 已按用户决定于 12/11 停止，实际至 79.66 fs，75 fs 保存齐。撤销 100 fs 打包目标，等待新指令。56060 保持暂停。新增[零场两构型对照](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/pyatb-zero-field-20261211.md)。125 的 58096_0/_1 已于12/10核验两支正常结束，与原构型的完整20 fs后窗配对谱交付，3–10 eV相对差23.997–28.762%，3–4 eV减弱、7–9 eV增强。[最终图与报告](<E:/CodexData/.codex/visualizations/2026/11/05/01a1ac3e-4e91-7173-9505-75a0bdb52746/E100-final-20261210/REPORT.md>)。弱、中场沿用已交付结果，内部强场固定离子弛豫 56060 仍停在原净力门。[续算回执](../../../../submissions/bto-bias-probe-20261029/mobile-direct-three-bias-20261123/ilp64-retry-20261125/extend-E100-100fs-20261205/submission-receipt.json) · [外部构型谱回执](../../../../submissions/bto-bias-probe-20261029/relaxed-three-bias-20261119/external-E100-spectra-20261208/submission-receipt.json)。
- **治理与导航**：用户明确E01/R01/R03/R04/R06五条主线，既有10方向和canonical位置保持；中央74条分析路径在891029ed已定向同步。当前来源/重试事件见 [运行事件](history/rt-response-run-events-20261026.md)，旧启动叙事见 [历史快照](history/CURRENT-before-2026-10-26.md)。


- **R01 PYATB**：HfO2同矩阵10/40eV截断改变epsilon；40eV上限收敛与旧参考身份未核，不直接归因RT（AG-87）。
- **R02 Note示例**：PBE/SG15/TZDP强场377点raw复算及英/双语替换已核实（C-110），旧HSE保留。
- **E03续办**：F3已落实、F2 AlAs产物及来源已核，F1原因未定；本审不重复派发。Note ASR采用及图件A/B选择见C-112。

- **E02加速与移动离子**（观察12/2）GPU/R04暂停保持。MoS₂零/300K初速85.04fs已交付；.100V/Å直接/原Born释放84.56fs已齐，共窗约.78拟合周期，更新构型超门按计划跳过释放，[制备矩阵](../../../../submissions/primitive-force-threshold-screen-20261120/mos2-finite-t-ey-ramp/bias-preparation-20261124/submission.json)。私有main后继HSE集成d8629ce9已交付固定离子标量复RI与续算回归，[版本与实测范围](../../../../analysis/full-field-subgroup/hse-exx-20261105/main-integration-20261202/README.md)。
- **R02上游修复**（观察11/20）PR8321最终head b361de08已合入官方develop，合并f9e35837，9条工作流和2个文档检查通过，评审/CI等待关闭。[完整版本与合并回执](../../../../data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/hse-threshold-20261119/pr8321-merged.json)。私有main及既有运行二进制按各自回执核对。
- **R08** 七点静态力已交付，数值标尺敏感，后继见[原分析](../../../../analysis/ta2nise5-shear-force/README.md)。

- **E03正文及附件**（观察11/26）教师正文最终minimal-r3替代早期v2/r2，BEC原分组及三位小数、MoS₂图1和引用修复已交付。[最终正文包](../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/v2-red-update-20261126-minimal-r3.zip)；[数值及模型核查](../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/main-text-benchmark-audit-20261126.md)。此前基组/PYATB附件保持原交付。
- **逐原子力与运动对照**（观察11/22）AlAs/GaP原胞阈值、HfO₂/MoS₂同一步拆分及本机无外推配对已交付；[原问题入口](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/README.md)，不同算例和截断历史分列。

- **R07扭转双层石墨烯**（观察11/24）首轮小模型未过泵后选层判据，独立层也复现主要吸收层反转，层能排序受键能分摊影响，按既定停止条件等待用户决定；[模型及负结果](../../../../analysis/autonomous-rt-research/tbg-thz-layer-energy/REPORT.md)。
- **任务看板** 近期任务与已结束分析入口见[使用和覆盖范围](../../../../studies/rt-run-monitor/README.md)，235未被观察且无登记的短作业仍可能漏收。

- **用户当前判断与待实施方向**（源会话12/2）用户初步将J与dP/dt幅值差归因于轨道截断和基组完备性规模，作为待进一步隔离验证的判断记录；SOC固定离子代码已有后继集成与Si回归，用户当时的推导计划保留为历史背景，当前范围见下条。[已交付推导提示词](../../../../studies/shg-kpoint-symmetry/soc-rt-symmetry-pro-prompt-20261202.md)。

- **R03固定离子SOC**（观察12/2晚）主线已推进f43a9d2d，spinor sewing、四分量密度、PBE 电流、力和 Berry 极化，以及 HSE 复数 RI 交换、电流和 Berry 极化、V3原生续算已通过所列Si短窗；16CTest与四组接缝通过，旧V2实读保留。[集成和限制](../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/README.md)。
- **E02 实时电流与非共线力**（观察 12/6）Hubbard 电流与混合规范力已合入私有主线。Si SOC 采用 gga_grad=2 后通过短窗证据；有限场同态总力差分、CoF₂ 力及移动离子验收待做。FeO 对易流扩大基组后的残差比较见 CLAIMS，常规电流闭合问题仍开放。[合并与测试](../../../../data/rt-spinor-hybrid-force/unified-main/delivery.json)。
- **R07 CoF₂**（12/9 14:00）Day 1 零偏置谱已交付。Day 2 强暗 .142 与 4.68/5.33 eV 泵浦 .140/.141 均完成 50 fs，已归档对照，定量范围见 [CLAIMS](CLAIMS.md)。弱暗 .143 按源会话用户决定在 33.89 fs 停止，末窗强弱比无法计算。5.33 eV 的 .144 四帧接缝通过。方向对照 .145/.150 和 70 fs 续算 .147 已收，见 [CLAIMS](CLAIMS.md)。[Day 1 光谱](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/day1-rt/REPORT.md) · [Day 2 结果与后继](../../../../submissions/cof2-bias-photomagnetism/day2-bias/core-533-dec09/launch-receipt.json)。

- **E02 sHG** 用户选 B，自动 Wilson 选支保留，历史基准按分支分开。纯虚时、离子回退和跨胞修复后，移动种子接续已到 08a3dd71。[方法与版本](VERSION_LINEAGE.md) · [工程验证](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/ENERGY_BRANCH.md)。
- **R07 CoF₂ 含场弛豫** 生产采用 57638.159 的 de11020d 终态。737388 复用该构型的加密单点超过原力阈值，未隔离初猜和极化分支。外部构型 737430 硬件中断，唯一重试 737579 同样超阈值，见 [静态力复核](CLAIMS.md)。旧 737313/314 不重提。[逐原子力](../../../../data/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/dense/force-comparison.csv) · [缺口](AUDIT_GAPS.md)。
- **R07 CoF₂ 可动离子** 12/18，01a23b3c 已交付[100 fs 自旋对照](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/rt-mobile-533/REPORT.md)。两轨末窗接近，未见持续增强。轨道矩的零场标定未通过，先对齐投影定义，见[缺口](AUDIT_GAPS.md)。57638.177/.178 在 40 fs 接续至 .179/.180。12/18 释放 cu05 分配 57638，737350 保持停止，737364 仅作零场对照。
- **E02 TD10**　12/24 13:39，125 cu06 的 58735 外层仍为 STOPPED，保留节点。01a273d1 的 v0.6 CPU 探索暂停。01a29874 交付的 [816d9881 内部候选](../../../../submissions/rt-code-maintenance/td10-integrity/joint-layout/README.md)没有替换生产包。v1.0 暂缓发布，[b04 返工交接](../../../../submissions/td10-v1-repair/b04-review/README.md)后由 8d24fd3e 接手源码和 cu06 调度。等待后继独立验收，不重复启动。GPU 旧队列保持暂停。
- **E02 电流与速度相位**　01a29d38 完成周期 AlN 2 fs 三组对照。[原报告](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/velocity-boost/three-way/README.md)与[读出边界](CLAIMS.md)分列，先前 GCC 构建的结果只留作诊断。
- **E02 光学对照**　01a273d1 的[夜测 28 组](../../../../submissions/td10-optics-20261222/night23/results/复核.md)已交付。原停测范围保持不动。
- **R07 SnSe** 12 组静态与 Berry、反场和真空对照、D3(BJ) 弛豫及 [q48/q96 层谱](../../../../analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/README.md) 已交付。旧强反差随构型改变明显衰减。保留弱双色候选，等激发数的受力判别待决定。58295 未启动即取消。
