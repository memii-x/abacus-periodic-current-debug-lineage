# 当前研究状态

更新：2026-10-19。此页只放跨任务启动所需的状态和导航；逐项证据以 [CLAIMS.md](../CLAIMS.md)、[RUNS.tsv](../RUNS.tsv)、[AUDIT_GAPS.md](../AUDIT_GAPS.md) 为准。此前按日期累计的原文保存在 [2026-09-28 前状态快照](CURRENT-through-2026-09-28.md)，其中旧调度状态不能当作今天的状态。

## 科学主线

- HSE/sHG 的 density/history frame 与 cached-left EXX 缺陷已有版本和运行证据；固定离子 49283 完整结束，但 projection 文件不直接给出 $N_\mathrm{exc}(t)$，不能以固定离子结果认证 TD+MD。见 C-036、C-059 与 [版本谱系](../VERSION_LINEAGE.md)。
- 当前传播方向为 occupied-only、精确 sHG 中点相位与 endpoint H/S 一致性。准静态补偿仅有探索性原型；AG-49/54旧树门仍open；新的accepted-history/jet/midpoint探索性链与default-off H差分已实现，但未混合output-density shadow-H、误差界和生产caller仍缺（C-092、AG-64）。
- $J$ 与 $dP/dt$ 的幅值、波形、残差和积分闭合须分别验收；TZDP k12 改善幅值比，k24 仍有约 0.78% 差异。不能套统一缩放或据此改电流单位。见 [可复用方法](../KNOWLEDGE.md)。
- 弱场、Born 电荷、二阶响应和吸收谱必须按对应的零场、符号、幅值、时间步、k 网格及运行身份门解释。HfO₂ Dojo 横向 $\Delta P_z$ 的两步长结果仅强烈指示 $h^2$ 离散误差（C-079）；AlP 正号交叉场与 AlAs 失败作业的上升沿/力值只作筛选（C-080、C-081、C-083）。
- LiNbO₃ Dojo order-2 jobs 53756–53758 已核实 exit 0、436 个电子步与 88 个力帧，运行日志报告 `BERRY_LINK_ORDER active=2`；单幅值奇偶分解和 E²+E⁴ ramp fit 仍是探索性诊断，不验收静态张量（C-082；AG-51）。
- Berry order-2/3 与 q-cache 保持 opt-in 候选；局部 link 精度或矩阵等价不等于完整 P/J 精度、端到端净加速或生产放行。见 C-078、[缺口](../AUDIT_GAPS.md)和[谱系](../VERSION_LINEAGE.md)。

- 正式main当前为`06e679f01ca1727939663c2da08d580c960c60b4`，clean checkout与GitHub完整ref匹配。完整finite-A fixed-frame子群在独立develop9c8f发布，source-bound消费者、空行/列与MoS2干净短窗计时已有工程证据；新补偿develop36741仅本地，Hartree probe四文件dirty保留。详见 [谱系](../VERSION_LINEAGE.md)、C-090/091/092；发布和局部工程门不代表材料精度。

## 共享工作状态

- 固定账本位于此工作树；正式源码位于项目根 `work/abacus-periodic-current-debug-lineage/`。源码 commit、二进制、输入、运行和输出须形成完整身份链。`RUNS.tsv` 是运行索引，调度器终态不代表科学验收。
- RT 作业优先走直接提交；Agent 人工核最终文件，可用项目根 `tools/rt_preflight/check.py` 一次预检单例或批次，用 `tools/rt_run_monitor/batch_status.py` 按 SSH 目标批量只读查状态。RT Studio 路径保留，曲线实时监测已暂缓。工具输出是证据或检查提示，不自动提交、重提、重跑或判定科学接受。
- 科学后处理入口为 `abacus-rt-analysis` skill；J/P/F、零场差分、力/Born 稳定性、频谱和多例图集是模块，真实材料/频谱适用边界按 [知识索引](../KNOWLEDGE.md) 和 [审计缺口](../AUDIT_GAPS.md) 查询。
- Pending delta 使用 topic 与单条 `@route` 提示归属；统一审计逐条核证后立即按主题整理。运行提交的轻量记录为作业号、目的、关键参数、运行目录，分析后再补结果与问题。见 [协议](../PROJECT_MEMORY_PROTOCOL.md)。
- 检索已支持紧凑作业事实、待审补充、问题到脚本索引及配置历史页回查；后续审计可用正文哈希定位变化。六项真实查询已验证，跨聊天自主复用率尚未评估。见 [检索改进](../audits/2026-09-29-retrieval-improvement.md)。
- 旧 Berry 身份/精度冲突、部分会话 transcript 缺失、AlAs 零场匹配分析及新工具的广泛真实算例验证仍未闭合；对应外部队列保持待审。见 [本轮审计](../audits/2026-10-15-unified-project-memory-audit.md)。

## 按需查找

| 任务 | 入口 |
|---|---|
| 查作业号、输入/二进制身份、重试关系 | [RUNS.tsv](../RUNS.tsv)；未合并记录用 `project_memory.py lookup --route run` |
| 查物理结论及适用范围 | [CLAIMS.md](../CLAIMS.md) |
| 查未决冲突或下一步 | [AUDIT_GAPS.md](../AUDIT_GAPS.md)、[IDEAS.md](../IDEAS.md) |
| 查源码版本或候选分支 | [VERSION_LINEAGE.md](../VERSION_LINEAGE.md) |
| 查测试矩阵 | [TEST_FAMILIES.md](../TEST_FAMILIES.md) |
| 查方法、脚本与学习资料 | [KNOWLEDGE.md](../KNOWLEDGE.md)、[docs/learning](../../learning/README.md) |

下一步按主题查：

- [接受态/力来源和干净计时](../../learning/accepted-state-force-and-clean-timing.md)：短窗净耗时比1.18449已核，15fs双方Jz/Fz共同振荡及逐原子力差仍open，不能套短窗通过（C-096–098）。
- [原始曲线与有符号响应](../../learning/raw-atlas-and-signed-response.md)：72组/648图保留初值与逐原子；旧mean-force不验收收敛。54126–33八例dt.01已提交待只读核验，取向/factor4与瞬时闭合仍open。
- [WS2窗与续跑](../../learning/ws2-signed-current-and-restart.md)：54071–73正常退出仅一行，不是50fs；54089–91/fresh54067当前未核。PR8145最新11ee远端一致，HSE upstream仍staged，与private f617服务器验证分开（AG-70）。
- 125本审27项查询被SSH关闭；Dojo70已有本地exit0/完成/input链，HSE377样本和HfO2 SCF已有本地报告，分别保留范围。51937/49120身份、AG49/54/64、Berry/原子残差仍open；I-054 EFISH未批准。不自动重跑、重提或取消。

- 任务、作业和分析的关联入口为 [科研任务与产物治理](../../../../../studies/research-ops/README.md)：`TASKS.tsv` 记录科研意图，`JOB_INDEX.tsv` 分开记录调度器/分析/科学状态，`ANALYSIS_INDEX.tsv` 导航历史分析目录。旧 `RUNS.tsv` 维持 14 列，不从缺失的历史记录猜测对话来源或实时状态。
## 2026-10-19 审计后的当前边界

- 10/15 以后新增的 RT response solver 工作已形成独立工程链：native-memory observation/adapter、full-BZ mother snapshot、reduced/subgroup 与 modulo-G 规划、生命周期/资源/执行客户端测试均为本地或隔离 worktree 工程证据；没有真实 SCF/RT、正式推送或材料验收。入口见 `studies/rt-response-solver/README.md` 与 `KNOWLEDGE.md` 的 RT-response 条目。
- LiNbO₃ 54165–54172 与 HfO₂ 54155–54156 的本地收集和两步长诊断已整理；LiNbO₃ force/Born 局部结果较旧松阈值窗口改善，但 Richardson 两点假设仍未证明，J/P 积分未闭合；HfO₂ dt=.01/.02 与方向/SCF 设置不构成单一收敛序列。见 C-105、AG-75。
- 八例 AlP/AlAs 非线性作业 54126–54133 的提交身份仍保留为 bounded scope；有符号 J/P、取向和 factor-4 定义冲突没有被本审解决。上游 PR8145 保持 review/hold，11ee6f9 的本地测试不能代替最新 CI、完整可执行文件或材料验证。
- 本轮只按 10/15 manifest 审查 18 个变化/新增 delta 文件和 68 个变化/新增 marker；其余 188 个输入对象按原 hash 分类复用。外部队列未清理：多数新条目仍 provisional/open，marker transcript 覆盖不完整，且没有为本次审计发起 scheduler 查询、提交、重提、重跑或取消。
