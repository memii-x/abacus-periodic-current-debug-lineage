# 方案与决策记录

| ID | 状态 | 方案 | 决策依据/后续 |
|---|---|---|---|
| I-001 | completed | `td_lowdin_verify_freq`，默认100 | 只降低完整 post 检查频率，不跳过 Löwdin。 |
| I-002 | completed | full-band Löwdin 全分布式 `M -> X -> CX` | 取代 rank-0 gather/eigensolve/broadcast。 |
| I-003 | superseded | full-band Löwdin 作为最终物理算法 | 保留为诊断/稳定性方案；最终路线转向 occupied-only。 |
| I-004 | completed-code | 初始占据活动子空间传播 | 代码和 smoke 完成，正式科学 A/B 待闭合。 |
| I-005 | completed-code | 拆出 sHG 快变相位，平均 bare H(R)/S(R)，再以中点 A 折叠 | 已与 occupied-only 集成。 |
| I-006 | completed-code | endpoint-H/S 一致性修复 | Runs 47995/48050 完成，科学指标待分析。 |
| I-007 | rejected | 传播后端点状态继续用中点 S 做 Löwdin/observable | 时间层不一致。 |
| I-008 | isolated | current1 midpoint observable 分支 | 未并入 endpoint-consistent 主线，未核实正式运行。 |
| I-009 | deferred | CFM4/Magnus 高阶传播 | 两节点联合自洽成本高；先完成 occupied-only/时间层闭环。 |
| I-010 | hypothesis | HFX current2 cell mapping A/B | 需构造仅改变映射/相位次序的最小受控测试。 |
| I-011 | deferred | beta7 移植 Endpoint-A | 先由 Endpoint-A-only 控制和 endpoint-H/S 结果判断价值。 |
| I-012 | completed-run | Endpoint-A-only 吸收谱控制 | Runs 47736/47737 完成，尚未定量后处理。 |
| I-013 | completed-diagnostic | 双精度并行 TD restart checkpoint/read | final commit `439aaccc...`；短 smoke 和长时 A/B 48368/48371-72 已完成；仅改善极小横向噪声，未消除主接缝。 |
| I-014 | active | full `norm_psi/evolve_psi` 分配归因 | isolated PZHEEVD 11M稳定；100k full-norm replay稳定，下一步做成本受控长 replay/阶段 RSS。 |
| I-015 | needs-decision | WS₂分阶段频率/赝势基组验证 | 49028已取消且不满25 fs；SG15/论文NAO单频交叉验证是新候选，需先核原文与资源身份，不自动提交。 |
| I-016 | planned | fresh same-version `.05/.025/.0125 fs` 平滑窗口时间阶验证 | 旧 dt 家族有 metric 时间层缺陷，不作为正式二阶验收；`.10 fs` 仅在门槛通过后短筛选。 |
| I-017 | candidate | 等占据块的 occupation-aware Cholesky-QR2 | 等占据时与 symmetric Löwdin 密度等价；分数占据必须分块或保持 occupation-aware。 |
| I-018 | candidate | 一步 predictor + residual gate 减少每步 SCF 修正 | AlP 基线已约2次迭代/步；需报告一步接受率及 J/P 误差，不能只放宽阈值。 |
| I-019 | retracted | 5.2M isolated PZHEEVD replay 已超过 AlP 失败阈值并排除 eigensolver | 调用数曾少算 SCF迭代×k点；11M corrected test 才真正跨过约10M阈值并稳定。 |
| I-020 | completed-diagnostic | PZHEEVD workspace 长度取 communicator-wide maxima | synthetic non-diagonal 4×8 A/B 消除 PDLASRT错误/挂起；是通用正确性修复，但未证明是 AlP OOM 唯一原因。 |
| I-021 | implemented-validation-open | HSE各源密度先回ordinary P0，再混合history；补齐cached-left EXX | d742及db1已核对远端；49283固定离子615步完成，但直接Nexc标量缺失。不能把该轨迹外推到移动离子。 |
| I-022 | planned | corrected-A 谱系保存/恢复完整传播状态 | 从 fresh 初态运行，并在 checkpoint 后保留短 uninterrupted overlap；只增加文本小数位已无高诊断价值。 |
| I-023 | planned | HfO₂ Born 电荷低幅 `±E` 中心差分 | 现有 erf 全程割线稳定但极端尾部不可分辨；以零场漂移、偶残差和跨幅一致性确定噪声下限。 |
| I-024 | active | hard-event Hamiltonian 双侧 `H_q^- / H_q^+` cache 与 restart side 语义 | 单 cache 会把有限跳变涂抹成一个 `dt` 的过渡；平滑窗口严格用 `t<t_cut`，事件本身尚未放行。 |
| I-025 | completed-run-audit-open | MoS₂ k采样/ramp验证附带投影输出 | 49118–49120已完成；输出及汇总存在。严格激发仍缺同k同窗零场/E²校准，不再等待调度完成。 |
| I-026 | planned-review-first | 多台阶J/P→多材料弱场Z/chi→代表材料高阶响应 | 老师审阅完整材料/场/步长/控制/验收计划后再测试；代表台阶多步长校准保留独立验证窗，不采用统一5%修正。 |
| I-027 | candidate | 固定离子ordinary P0端点平均密度，复用线性Hartree/EXX，单独构造半局域XC和连接 | 不能再把midpoint EXX减半；endpoint接受态和传播stage分开；需call counters与筛选阈值/残差对照，不承诺2倍收益。 |
| I-028 | exploratory | plateau-normalized F,k,c与共同场自动选择；内部.01 fs anchor、候选h1/h2 | 新增步长只诊断冻结场，不自动重优化；新分支amp语义与旧教程不同。选择谱为G_h^S，eta不是物理安全证明。 |
| I-029 | exploratory-implemented-validation-open | PBE固定离子空间幺正保场k-star恢复 | Si与HfO₂已在保守static-sewing子群闭合DMK/DMR/rho/current，HfO₂力在同binary短A/B闭合；源树仍dirty，HSE/多MPI/移动离子/Berry/完整时变sewing未验收。 |
| I-030 | candidate | 完整密度矩阵和同frame速度算符下闭合Jdiag+Jcoh | 旧投影导出不含完整速度算符；population和coherence范数不足以认定振荡成因。新导出分支未正式验收。 |
| I-031 | next-discriminating-test | MoS₂同k=.55、dt=.1 fs直接`c=1e-4`短平台验证 | 优先检查S1/S2 Fy与Jy；当前`1e-4–1e-3`只是工程工作区间，未授权新计算。 |
| I-032 | active-terminal-open | WS₂ SG15/user-W-2f 4x4 TD线 | 本地relax和primitive PyATB locator已闭合；49451上次见PENDING，本轮SSH超时，终态与科学产物保持open。 |
| I-033 | completed-scoped | 外部TZDP 12x12x1与24x24x1 k收敛复核 | 已导入带SHA的三例包并核current/field/log/分析；完整运行身份仍缺独立KPT、binary SHA和资源bundle，结论范围见C-054。 |
| I-034 | reference-only | field-symmetry多MPI Route-A复制full-k参考路径 | KPAR=1、2/4 rank多步current与离线layers通过相对门；默认仍fail-closed，DMR max-abs及EDMK/力/Berry/HSE未闭合。 |
| I-035 | frozen-exploratory | full-DMR可复用workspace与in-place DMK refresh | HfO₂同binary生命周期A/B只证明restore局部降本，总墙时无材料收益；在DMR严格门闭合前不推进Route B。 |
| I-036 | completed-screening-controls-open | MoS₂ 20×20多台阶`chi_yxx`五例矩阵 | 49899-49903已完整；只支持强场正向筛选，负场/零场/三步长与同current定义比较仍open。 |
| I-037 | partial-controls-open | HfAlO三方向`.10/.05 fs`六例Born响应矩阵 | 49721/22未过dt门，49724取消并由49919替代；49741/43零场相减可用但仍缺`+/-E`和三步长。 |
| I-038 | exploratory-validation-open | Berry原路径分项诊断与固定64核布局A/B | Phase 2A已加入default-off诊断并得到一条32×2分项样本；先闭合同binary重复性、baseline-baseline和diagnostic-diagnostic，再谈数值无扰动或优化。 |
| I-039 | rejected-current-model | 用最初1 fs的endpoint $E,\dot E$系数预测完整平台误差 | 严格冻结前缀回测失败；后续如继续须改用midpoint stage、因果history与更高精度输出，并对未见窗口评分。 |
| I-040 | active-controls | HfAlO零场相减与固定物理三步长/中心差分 | 49741/49743已把共享零场背景分离出来，但平台仍不稳；需要同幅`+/-E`及`h,h/2,h/4`，不从`.05/.10`两点提取BEC。 |
| I-041 | theory-complete-implementation-open | 单生产轨迹准静态缺陷补偿 | 解析与非正交自洽模型支持full-curvature四阶和history替代；实际ABACUS metric/frame、startup、稳定性与成本未闭合，不用未来benchmark拟合系数。 |
| I-042 | active-running | systematic RT P1弱场矩阵 | 19个`1e5 V/m` case已提交；本轮只读快照为9完成/2运行/8排队。先等自然终态并做逐观测量分析；P2保持未提交。 |
| I-043 | exploratory-validation-open | Berry local cache/OpenMP优化 | 单MPI Si短回归闭合且prepare局部加速；多MPI、HSE/LibRI、大体系与提交/推送均open。 |
| I-044 | completed-scoped-controls-open | MoS₂ HSE+TZDP `20x20x1`响应与同帧激发投影 | 51895已完成并有完整运行身份、J/P闭合和Nexc后处理；下一步若继续只能做同source/同binary的signed或多台阶控制，不能把旧8x8比较当纯k收敛。 |
| I-045 | diagnostic-controls-open | Mo/S赝势、场幅和dt联合隔离 | PBE1.2、S1.1、FR与`1e6/10`控制已给出边界；仍需固定本地binary和单变量资源后再判断UPF/场尾/时间步因果。 |
| I-046 | prototype-integration-open | 单轨迹准静态缺陷补偿生产接线 | adapter/history/stage/startup/workflow原型和短材料控制已存在；生产metric/frame/HContainer、INPUT默认门和正式source/binary/input provenance仍未闭合。 |
| I-047 | lifecycle-complete-science-open | systematic RT P1产物清单与终态核验 | 17个case图集可复现，但51943--51947只有调度终态；逐观测量J/P/F、J-dP/dt、对称性与零场控制仍待独立分析，P2不提交。 |
| I-048 | operational-failure-open | GaP `13x13x13`启动失败后的证据边界 | 53533失败且无current/MD_dump；下一步若要诊断需新的明确授权，当前不重提、不把失败作k收敛点。 |
| I-049 | provisional-validation-open | shifted-erf 在物理中心`t0`附近只传播半窗，再以`P/F`中心点对称和`J`左右对称恢复另一半 | 排除 GaP、铌酸锂、HfO₂后，MoS₂ x/y、AlP x/y/z、NaCl x 的完整单场原始曲线给出候选门：场残差不超过`0.031% RMS`，J左右对称 RMS `0.709--2.335%`，P/F中心对称在约`0.591--2.119%`与`<0.062%` RMS范围；MoS₂ z 的`P_parallel`为数值零，剔除。下一步仍需同一输入截断/留出、`t0`网格偏移、raw-J噪声门及步长/场尾控制；不提交新作业，不把单正场结果写成生产加速。 |
| I-050 | provisional-validation-open | Berry occupied-subspace link 的 order-2/order-3 与直接指数参考比较 | MoS₂ `10x10x1`、2 MPI×2 OMP 的首四条 x/y link 已发现相位、行列式幅值和方向门不一致；order-3 不构成统一精度改进。下一步加密直接求积并扩展方向、link、k 网格及同输入 P/J 容差；order-1 保持默认。 |
| I-051 | provisional-performance-open | Berry order-2 q-contraction cache候选的正确性与净性能门 | clean候选branch `codex/berry-order2-qcache-candidate-20260927`，commit `7692afe4c286608b0fac9bf01ea40f9a9dbb859e`；600项矩阵等价对照通过，短小体系layout计时有改善候选。下一步在同一MPI/OMP绑定下对cache/no-cache做交错完整墙时A/B，并通过可分辨P/J门；不把layout差异等同cache净加速或生产精度。 |

| I-052 | published-material-validation-open | official-first共同基线 | 原ca5f本地阶段已被main78b发布后继取代；原工程事实保留历史。发布状态查VERSION_LINEAGE，材料精度、完整restart与后端范围仍open（AG-57/59）。 |
| I-053 | exploratory-material-validation-open | 固定正权重的weighted polar和隔步occupied-block修复 | 不取逆occupation；等权快速路径、MPI分布式小矩阵和每trial的raw/repaired诊断已实现。下一门为实际接受SCF材料diagnostic及步长/观测量/成本检查，不能用临时NumPy微基准声称ABACUS净速度。见C-088、AG-58及占据子空间学习页；本审计不执行计算。 |
| I-054 | selected-topic-open | 先在一个课题跑通科研闭环 | 用户已选择阶段一；Si EFISH 的符号/暗场/光幅只是未批准示例。先确认首课题与可检验假设，再估算参数与资源。正文保留项目根 studies/autonomous-rt-research/README.md。 |
| I-055 | engineering-validation-open | 完整fixed-frame子群与实际grid候选 | 先真实LCAO Gint/H/S及消费者，同网格/同精度再比较性能；24/48候选和外部15例几何咨询不是通用规则。见AG-63、源码分支3f99与本地selector spec。 |
| I-056 | provider-evidence-open | 独立未混合输出密度的shadow-H | 首门固定离子PBE、独立potential/operator/spin缓存，再建立响应/收缩误差界；现有succ-H TSV不替代。见C-092/AG-64；dirty Hartree probe不由审计修改或复跑。 |

| I-057 | validation-open | 先以full路径诊断共同z振荡，再归因子群误差 | 复用已有accepted-state、natural SCC、actual overlap和保留矩阵端点；长窗/SCF/dt/物理网格门各自独立。不得把source闭合或短窗净速度当total-force验收；任何新算例需另行授权（AG-68）。 |
| I-058 | submitted-bounded-scope | 八例dt.01非线性先行与WS2续跑完整性检查 | 先只读验54126–33、54089–91/54067真实进度/输入/算法/zero；纸面坐标/定义另审，不自动扩张20/30-case计划或重提（AG-69/73）。 |

| I-059 | engineering-validation-open | RT response solver 从 full-BZ mother snapshot 的固定离子 semilocal same-layout slice 开始 | 先闭合真实 native state transfer、branch isolation、step0/step1 与资源峰值，再考虑 reduced/modulo-G；不把 synthetic tests 当材料验收。 |
| I-060 | user-review-open | 上游 PR8145 两个 patch 先完成用户 review，再决定 publication | 保留 11ee6f9/私有 f617 分离、最新 CI 未核与 full executable/material gate；不自动提交或创建 PR。 |
| I-061 | candidate-selection-open | 评估 GaAs 瞬态电吸收而非已选 EFISH | 先做文献/带隙/SOC/响应提取能力与成本核对；不把 0.5 fs 短探针或 Dojo Gamma 近零间隙当物理结论。 |


<a id="I-062"></a>

| ID | 状态 | 记录 | 证据 | 边界与下一步 |
|---|---|---|---|---|
| I-062 | fixed-ion-pilot / mechanism-open | BTO/MoS2先固定离子偏置态→匹配探针谱，再检模式投影力如何改变光学响应；制备历史为对照，偏置弛豫非前置。 | [唯一候选审查](../../../../analysis/autonomous-rt-research/candidate-review.md)；[既有机制分解](../../../../analysis/autonomous-rt-research/bias-field-literature-20261030/mechanism-decomposition-20261030.md) | 接受版Gu/Tangney PDF身份已核，原作者阅读范围不外推为普遍文献空白；VoR/SI与新颖性未本审复核。固定光子能与同carrier+energy比较回答不同问题；C-113/AG-90网格/谱门优先。 |

## I-062 后继范围

全文与Pro意见综合入口为[原综合稿](../../../../analysis/autonomous-rt-research/bias-field-literature-20261030/fulltext-cycle-20261104/synthesis-draft.md)：A保留待修模型干预，B优先理论基准，TPA当前重叠H1/H2停止推进。作者全文/勘误/近邻证据与Pro意见分开，13篇入库不等于本审独立完成全文科学复核；不据模型意见提交科学作业。用户要求解释论文同时交代计算方法和偏置耦合，复用现有paper-evidence约定。

I-062 后续从全文中尚未解释的现象、关键引用及判别对照形成候选。三幅值有限脉冲已交付，物理归因限制见 [AG-90](AUDIT_GAPS.md#AG-90)。

I-062制备补充（11/17）保持上升沿释放、平台后释放、有场弛豫/阻尼三路候选，保留相干声子与有限温问题。六谱长期偏置均.001V/Å，.01V/Å为短探针上限。[软件包审查与时序问题](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/rt-charge-relax-review-20261117/REPORT.md)。

I-062后继制备试算（11/23）已从软件包审查进入用户授权计算。MoS₂ .06V/Å构型修正及同偏置谱已交付，BTO固定离子预弛豫和直接可动离子两条路线分别记录。[结构对照](../../../../analysis/excitation-spectra/history/mos2-strong-bias-20261120/REPORT.md)；[BTO制备时序与力门](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。

R07扭转双层1THz首轮模型（11/24）85kV/cm、100fs动量弛豫下约12–13%暗态空穴可达混合区，但匹配独立层复现吸收层反转，泵后层能排序依赖层间键能分摊；模型加密维持停止判断。是否扩大范围由用户决定。[原方案与计算结果](../../../../analysis/autonomous-rt-research/tbg-thz-layer-energy/REPORT.md)。

12/2源用户方向判断。轨道截断和基组完备性为J/P幅值差的当前主要解释，后续按原研究问题检验；SOC对称性应用先完成推导，再交实施窗口。当前提示词交付见[原入口](../../../../studies/shg-kpoint-symmetry/soc-rt-symmetry-pro-prompt-20261202.md)，未登记为SOC实现或材料验收。

CoF₂ 光磁响应方向（12/7 审计）沿用 R07 的 question-excitation-spectra。早期 3 eV 及 6 暗+6 泵保留为方案历史。当前 R₀ 基线、Day 1 泵色约束及 Day 2 的推进条件见 [CURRENT](CURRENT.md)；原负责人按[现有主题](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/README.md)更新方案。

12/14 更新。用户选 B，保留自动 Wilson 选支，旧支和新支分别建基准。噪声尾段已实施，早先的候选方案留作历史。[同支验收](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/REPORT.md)。按 12/12 决定优先交接 .159，保留原 RT 传播，静态力的分支归因独立跟进，暂不立项漏电筛选工具。

SnSe 继续沿用 R07。若开展光致力判别，应先匹配激发数与同场暗态，在同一构型比较两色。判据为受力方向能否互换，不能由层谱异号直接推出。

12/17　沿用[TD10](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/TD10.md)。生产续算可开预测，严格计时关闭预测，短测通过后再判断长窗价值。实空间与自适应 k 布局的后续独立开发已取代“暂不派发”，尚待集成验收。[GPU 研究](../../../../analysis/rt-code-maintenance/gpu-local/cof2-mobile-gpu/REPORT.md)先比较逐带、密度矩阵迹与占据态端点电流，再评估分批传播。未有 GPU 实测，保持暂停。

12/21　TD10 延续[按问题选实现的共识](../../../../studies/rt-code-maintenance/td10-development.md)。先识别计算、数据传输和等待成本，再用另一种材料与同材料不同规模检验。跨步初猜与步内拟合保留完整精度验收。[几何预计算与重叠估算](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/next/README.md)仍属原型，未实现时间并行。跨步割线在极化 GaP 减少一轮，在 SOC NaCl 反增六轮，保留[反例](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p89/README.md)。

12/24　[架构调研](../../../../studies/rt-code-maintenance/td10-architecture/README.md)以 d4aa869c 为基线。用户选择数值原子轨道与混合规范，停止跨 k 共享压缩基组，TD 专用轨道暂缓。平面波只作可比条件下的参照。[分工讨论](../../../../studies/rt-code-maintenance/td10-architecture/v1-design/README.md)后获授权分阶段实施，保留原方案及反例。AlN 网格多目标合并 4/8 像组中位 39.90/48.07 ms，均慢于原核 30.17 ms，[该方案已停](../../../../submissions/rt-code-maintenance/td10-integrity/realspace-gemm/README.md)。AlAs 投影探针 72→79 轮，未采用。
