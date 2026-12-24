# 审计缺口与待办

按优先级排序：

1. **闭合 occupied-midphase / endpoint-H/S 主线。** Runs 47955、47995、48050 仍缺同一脚本的 J、P、能量和正交指标 A/B；长时 48234/48235/48273/48274 提供了新证据，但不能替代这三个同条件控制。
2. **闭合 MoS₂ k/dt与严格时间轴验收。** 8月31日补审已复现k12–k24全部产物，撤销“k20/k24尚未处理”的旧待办。比例0.95264→0.94388未趋近1；当前只能排除“加密到k24即可消除幅值差”。旧脚本的500样本标签0.05–25 fs与物理初态对齐仍需统一，严格积分/微分和dt联合验收保持open；见C-033。
3. **闭合 WS₂ 低场/频率扫描。** C-031已有匹配正负场晚期估计209.41；48423只有5 fs，49028已取消（最终2302行），两者均不是完整25 fs控制。SG15与论文轨道交叉验证待原文/资源核对；仍需负场、匹配零场和幅值控制，不自动重提。
4. **定位 AlP OOM 的 full-path 分配点。** eigensolver-only 11M 负控已排除简单 call-count 泄漏；48375/48376 只证明100k full-`norm_psi` replay稳定。下一步需按投影成本做带2 GiB/rank stop的长 replay或阶段分配归因。
5. **恢复完整 TD 传播状态。** dual-precision 48368/48371/48372 已完成并排除“仅提高文本精度即可消除主接缝”。下一步须在 corrected-A 谱系 fresh 起算，保存前一层波函数、H/S、时间层与场相位等完整状态，并保留短 uninterrupted overlap。
6. **严格解释 `J`–`dP/dt` 幅值差。** 当前 AlP约0.933、MoS₂约0.95，不是统一常数。需联合 k、dt、积分/差分和 current/Berry convention 收敛，禁止提前改单位或应用拟合修正。
7. **修复吸收谱历史身份并保留边界。** occupied-only 对 native 的四 dt A/B 已闭合；旧 `download_old/*_r6` 仍不是 full-band Löwdin。若需 full-band 吸收谱结论，仍要用已核验 binary 重跑。
8. **后处理 Endpoint-A-only 47736/47737。** 运行完成，尚缺与 native 同 dt 的 Jz 和 Im epsilon 差异统计。
9. **设计 HFX current2 最小 A/B。** 仅改变 `cell_nearest` 映射与 A 相位次序，验证 C-013；完成前保持 hypothesis。
10. **修复 RT Studio 资源与生命周期边界。** 首批 48316–48320 因轨道路径渲染失败；derived-r2 可工作，但 clean-rerun 仍受 legacy `job_id` 阻塞，提交成功后 Run snapshot 必须原子持久化。
11. **闭合 HSE/LibRI三项修复。** density/history frame加cached-left EXX缺项；d742/db1已推送核对，49283现已确认615步HSE/EXX完整结束且输入哈希匹配。它没有直接`N_exc(t)`标量输出，仍需定义离线projection后处理、constant-A/矩阵回归及源码随版本设计说明。49497/49498的k敏感性结果不认证TD+MD；移动基未启用、跨胞HR/SR cache未同步仍是独立问题。
12. **闭合 HfO₂ 严格零场 Born 电荷。** 48419 只支持全程近线性与稳定平台割线；极端小场局部斜率不可分辨。需同一初态的可分辨 `±E` 中心差分、零场漂移和偶残差。
13. **实现 hard-event 双侧 Hamiltonian cache。** 现有单 `H_q` cache 不能同时表示到达区间的 `H_q^-` 与离开区间的 `H_q^+`；修复前硬切换端点及 restart side 保持 open。
14. **闭合 MoS₂ excitation projection。** 49118–49120及49188/49191已完成，但新网格/长窗校准仍缺。现有coherence范数与sqrt(Nexc)近同义，需Jdiag+Jcoh重构闭合而非多报一个范数；三角门控汇总和WSL五k扫描尚待全原始provenance闭合。不得把y场的z图当y响应，也不能用混源码/混采样的反对称力dt点证明Richardson阶数。
15. **约束迁移 `abacus zstar` 资产身份。** 根目录导入快照无顶层 `.git`，只完成路径/大小迁移核验；其中源码、输入或结果若要进入正式结论，必须单独恢复 Git、哈希和运行 provenance。
16. **限定草案传播时长公式。** `studies/field-design/README.md` §1 的 `estep_per_md*(md_nstep-1)` 及“md_nstep=1只得初态”未限定版本，与da491谱系WS₂ 48422/48423的实际输出不符。只采纳本轮核验的场指标定义，不把该时长公式推广；逐版本以INPUT、源码循环和输出端点闭合。
17. **会话覆盖阻塞已处置。** 用户明确放弃三个无transcript marker，并确认任务归属修复；不冒充独立验证。三个有记录任务的136条去重历史final已分成19组，证据、排除及未决项见 `audits/2026-08-31-history-followup-audit.md`。在推送核对后清理本批marker/delta；科学缺口转入具体条目，不再把整个会话列为未审计。
18. **保留待整理历史资产。** 两个f086缓存含 `b7ddf1a1ad8fa55570458cafd4f394817fe2a92e`；`.tmp/lowdin-metric-capture-20260811/metric-capture.incremental.bundle` 实测SHA-256为 `8bce41c37a1bcb12a53123817a1962b774b185866a48e8ea4f5de7b0047e8e1b`。本轮未证明远端覆盖，不能整目录删除。迁移到 `submissions/hfo2_e003_dt_sweep_20260817/legacy_staging/INPUT_dt015` 的输入现为first-order，不得冒充原始基准dt015。

19. **HfO₂历史精度与原始证据边界。** C-034已复现`.05/.10 fs`曲线外推仍有11.42%峰值归一残差，不能用比值外推认证电流收敛；c1e-4截断通过不是时间步通过。48743–46的投影缺匹配零场/E²控制，残差不能当真实激发或严格上界。48442/48443原始MD_dump/efield尚未在本轮目标资产树匹配，旧CSV不能替代原始重算；部分力扫描只下载过力/场，缺本地完整log。逐文件身份见历史input manifest；需要复用相应结论时先补只读证据，不自动重跑。

20. **9月3日队列覆盖边界。** 185项delta已逐条分类；未能完成证据闭合的delta保持pending。3个新marker为null transcript，另2个所指文件缺失；不得沿用8月31日对不同ID的放弃授权。其他marker按审计清单保留未覆盖原历史、论文资源或复杂Run链，不把有摘要等同于已覆盖。
21. **对称性测试树和结论范围。** 早期错误的overlap congruence/minus-A解释已撤回；正确operator sewing通过，但full-BZ自身DMK仍在27/33失配。缩小static-sewing群后通过的数据本轮复算，仍只是未提交树的探索性证据。原结果README未更新最终14线程值，EDMK/力被阻断；不可把缩群当完整目标实现或自动改源码。
22. **共享对话误差数字冲突。** D19的百分比0.9908/0.4878/0.2448直接log2为1.022304/0.994686，不等于另报0.967/1.003。本轮复算支持算术差异，尚缺原指标定义，保留open而非推测归一化；不撤销C-024的一阶缺陷趋势，也不引用对话附件作为已核原始证据。
23. **场教程与新接口的版本边界。** 旧amp*(1-c)与新平台归一化amp=F不可混用；已冻结场追加步长只做advisory谱诊断。eta/c/k建议不保证无激发或传播收敛；G_h^S是场代理，不是整个非线性Hamiltonian的精确谱。
24. **MoS₂场尾逐观测量阈值。** `c=.001/.01`同k对照只支持两点插值/外推。DeltaPy/Mo力约把千分之一放在`c~1e-3`，但S力和Jy外推到`1e-4`量级；下一步必须直接测`c=1e-4`，不把区间当成收敛证书。
25. **对称性候选源与发行边界。** 当前`747e9d26...`上有7个用户未提交文件；HfO₂力与canonical性能是指定binary的探索证据，不是该commit的可复现发行验收。完整保场群、EDMK/HSE/Berry/多MPI/移动离子仍open。
26. **WS₂ SG15 TD物理闭合。** Job49451本地产物已核为500样本/25 fs与`COMPLETED 0:0`记录，正场phase-balanced估计为174.35；但它是直接SLURM提交且只有`+E`，缺匹配`-E`、零场、幅值和dt闭合，不能升级为最终shift conductivity。
27. **TZDP外部数据身份。** 三例数据包已导入并核验INPUT、raw current/field/log、分析与包SHA；k24确实降低残差和积分差，但全曲线幅值比仍为1.007773。包内缺独立KPT文件、binary SHA和完整资源bundle，故只升级为本地可审计的scoped结论，不认证完整Run identity。
28. **HSE k点与横向响应。** 49497/49498的Jx、DeltaPx和Nexc峰值差仍在`1.1e-3–4.7e-3`；下一点若获授权应为匹配24×24，但横向Jy物理归因还必须用`±E`/零场分离允许的偶响应与数值背景。
29. **field-symmetry MPI/DMR边界。** Route-A只在显式环境门、KPAR=1与短程2/4 rank reference中通过；DMR相对门通过但max-abs在full/full rank噪声同量级，阈值尚未正式重定义。源树仍dirty，Route B、EDMK/力、Berry、HSE与移动离子保持关闭。
30. **新提交矩阵状态更正。** 49721/49722已有完整本地产物且未过dt门；49723完成、49724卡死后取消、49725/26取消。49730-49734为轨道路径启动失败；49899-49903修正路径后均完成45.76 fs并已分析，但只支持强场正向筛选，缺`-E`/零场/三步长与同current定义比较，不自动重提。
31. **Berry Phase 2A重复性与正式身份。** default-off诊断树仍未提交/推送，49724.143只给一条32x2探索样本；严格比较在约`1e-13`极化和`4.5e-18`电流差处失败。需同环境baseline-baseline和diagnostic-diagnostic重复性、构建身份及64x1/16x4完整矩阵，不能把分项timer直接升级为优化结论。
32. **HfAlO控制链。** 49721/49722正场对明确未过dt门；49741/49743零场相减虽显著改善信号归因，平台仍有残差。49742与49919未在本轮逐产物复核，保持既有scope。严格BEC仍缺`+/-E`与三步长。
33. **MoS2 20x20有符号控制。** 49899--49903终态与正场分析已闭合，旧PENDING缺口关闭；仍缺匹配`-E`、零场、三步长与同current定义比较，故最终`chi^(2)`保持open。
34. **TZDP身份剩余边界。** 数据包已补足三条INPUT、raw current/field/log、分析脚本和指标并核SHA，旧“完全无本地产物”阻塞解除；但包内没有独立KPT文件，运行binary SHA与完整资源bundle仍未登记，源码commit来自当前dirty开发谱系，故只支持scoped J--dP/dt/k比较。
35. **短窗预测器边界。** 最初1 fs严格回测失败；6--8 fs附近局部拟合成功是后验、状态依赖证据。若继续，必须使用midpoint-stage特征、因果累积/history和未见窗口评分，并先确认输出精度足以辨识目标误差。
36. **Systematic RT P1尚未终态/分析闭合。** 51933--51941已完成并通过ABACUS结束标记及current/field/force计数门；51942--51943在2026-09-17约12:52仍运行，51944--51951排队。P2 25例未提交。等待自然终态后统一核输入/产物、下载并逐观测量分析；不由`sacct`状态推出科学有效。
37. **MoS2 HSE+TZDP探索Run未完成。** 51621 HSE cell-relax按用户授权在首离子步取消；51795固定PBE几何RT在2:10:48后取消且只到电子步31。两者均保留远端partial目录，不作为结构或614步响应结果；如继续须新的明确授权与独立Run身份。
38. **Berry local优化仍缺正式版本与多MPI门。** 单MPI Si短跑已闭合legacy/cached数值与局部prepare时间；4MPI smoke异常慢后停止，源码dirty/unpushed。需同binary重复性、MPI布局、HSE/LibRI和代表大体系后才可讨论通用性能。
39. **Workspace兼容视图与未决清理。** root commit `146f38c...`尚未推送；`tmp/build-trees`、`tmp/stage-summary-ppt-20260802-revision3`、`tmp/TotpAskPass.exe`仍UNDETERMINED。兼容junction/hardlink不可递归清理，dirty或本地unique worktree不得释放。
40. **HSE+TZDP同身份范围。** Job 51895 的 20x20 轨迹、投影和J/P闭合已核实，但历史8x8在赝势、轨道、结构和source上不匹配；HSE sHG force path未接通，后续只能以同身份signed/multistep控制推进。
41. **MoS₂输入控制仍非纯因果隔离。** Mo PBE1.2、S PBE1.1、FR包、`1e6/10`和`.04 fs`均有本地产物，但二进制、布局、source或资源组合存在混杂；S/FR初始单原子Fz异常必须独立核查，不能写成已证实UPF缺陷。
42. **准静态缺陷原型未进入正式版本。** dirty worktree中的adapter/history/stage/startup/workflow测试与`.01`短控制只支持探索性组件契约；生产metric/frame/HContainer接线、INPUT行为、提交/推送source、正式binary/input和材料级长窗验证仍缺。
43. **P1生命周期与科学产物分层。** 51933--51951及51995--51997的scheduler终态已刷新，但本地canonical图集只有17个case/153图；51943--51947没有对应本地原始输出。`COMPLETED 0:0`和图集完整都不等于响应科学验收，且现有P1 README仍写“10 cases”，需后续修订索引。
44. **53531--53533终态更正。** LiNbO3 zero和HfO2 Dojo是完成运行但未分析的操作证据；GaP k13是启动失败且无current/MD_dump。任何重提或补资源动作均需新的明确授权，本审计不执行。
45. **Berry精度队列暂不合并。** stable-phase/order2、HSE smoke和current-source order3 delta及三个source-identity JSON仍有临时binary/log缺失、dirty snapshot或无法独立复现的部分；相关pending与25个缺transcript/identity不完整marker继续保留，不能用推测补齐。
46. **53546/53547/53548终态未核实。** 本轮只读SSH到125的22端口连接超时；本地receipt只证明提交时身份和初始状态，不能替代`sacct/squeue`终态或远端输出。相关delta、提交证据和35个pending-review marker继续保留，不重提、不取消、不解释科学结果。
47. **Berry source-identity快照冲突。** 三个待审JSON都记录旧的`203b229b...` dirty-tree身份；当前Berry工作树已是clean `9c75554dae69db0d50007637d9555d18fb5f3952`，且清单文件哈希不一致。不能把这些临时binary/日志升级为当前源码可复现实验。
48. **半程镜像仅通过候选包络筛选。** 用户指出 HfO₂ 电流结果有问题，故本轮不再使用 HfO₂、GaP、铌酸锂；剩余 MoS₂ x/y、AlP x/y/z、NaCl x 的单正场原始曲线给出 J 左右对称 RMS `0.709--2.335%`、P 中心对称 RMS `0.591--2.119%`、同向力最大 RMS `0.062%`，但 MoS₂ z 的场向 P 为数值零而剔除。修正图采用精确 `t0` 与反射时刻插值；仍缺同输入留出窗、`t0`网格偏移、raw-J噪声门、步长/场尾控制和实际截断重建验证，不得宣传已节约一半生产时间。

49. **准静态补偿场系数存在未决公式冲突。** 9/24 对 dirty exploratory sHG map 的复核反对旧 `+E² L_AA/12`，给出当前 endpoint-average common-phase stage 的 `-E² L_AA/24` 与 `-E_dot L_A/12`；旧 focused test 使用同一旧预期，不能作独立验证。独立两能级例及新增多占据delta中的解析、two-level oracle与timed-map测试支持新系数候选，但证据仍来自dirty exploratory tree，末次schema/identity编辑已于10/1构建并有2/2聚焦CTest记录（AG-54），但fresh-driver输出仍缺；这缩小候选解释范围，不消除旧账本与新记录的冲突。尚无人对源码约定、完整测试和推导作最终审阅；不修改 C-060 的模型级边界、不判断材料不稳定根因，等待科学判断及独立 map 测试。
50. **Berry 高阶link参考与q-cache净性能仍未闭合。** 首四条MoS₂ x/y link中order-3的phase、`log|det|`改善方向不一致；新增同波函数`60→70` y-link参考对Lebedev角网格仍敏感，变化约`1e-5 rad`，超过预声明`3e-6`门，直接参考尚未收敛。q-cache候选已有600项矩阵等价PASS及小案例layout计时，但缺同布局cache/no-cache端到端比较和可分辨信号P/J门。保持order-1默认、order-2/3 opt-in；不宣称净加速或生产精度。详见[9/28审计](audits/2026-09-28-unified-project-memory-audit.md)。
51. **Slurm生命周期按查询时间解释，科学输出仍分层未闭合。** 9/28、9/29状态快照见[历史记录](audits/2026-09-28-scheduler-snapshot.txt)及[9/29审计](audits/2026-09-29-memory-organization-audit.md)。2026-10-01 03:37 CST 只读批查：53756–53758 为 `COMPLETED 0:0`，本地 RUN_IDENTITY/INPUT、ABACUS exit 0、输出 SHA、436 current 行、88 力帧及 `BERRY_LINK_ORDER active=2` 均已核对；单幅值奇偶/拟合结果仍不是静态张量验收（C-082）。53763 为 `FAILED 127:0`、日志与失败原因未读；53764 为 `COMPLETED 0:0`、日志和输出未核；零场响应仍 open。53705–53707继续是无匹配零场/符号的失败 partial 数据（C-081、C-083）；错误工作目录批次53727–53730仍不得作为 RT 证据。本审计未提交、重提、重跑、取消或改动作业。

52. **LiNbO₃线性批次的错误工作目录已隔离。** 53727–53730调度器均报`COMPLETED 0:0`，但submit脚本在`sbatch --chdir`之后执行`cd "$SLURM_SUBMIT_DIR"`；53730实际INPUT SHA-256 `2f0ce4bf74853f8020389f8aad3b6df8a256e674507ff67e9a7ff944ae69724e`对应W/S PBE+SG15 cell-relax。四个旧作业均不得作为LiNbO₃ RT结果。修正作业53740–53743的INPUT/KPT/STRU与回执匹配，9/29只读`sacct`为完成；delta报告精确退出标记和产物计数，但匹配场/零场J/P/F响应尚未分析。
53. **K16 AlAs轨迹中断且仅有短窗筛选。** 53705–53707 为 `FAILED 127:0`；原日志记录的 signal 9/ABACUS exit 255 和近资源上限状态不确认 OOM 根因。本地 hash 匹配轨迹的31个共同上升沿点、快/慢滤波和新增六帧力值都只作 partial screening（C-081、C-083）；无平台、匹配零场或反号，不给最终 AlAs `χ_xyz` 或力响应，失败原因仍 open。零场53763在2026-10-01 03:37 CST为 `FAILED 127:0`、日志未读；53764为 `COMPLETED 0:0`、输出未核，不能替代匹配零场曲线。不得重提。
54. **准静态多占据原型已补本地构建，driver诊断验收仍缺。** 10/1维护完成曲率helper提取；本轮复核4个源文件哈希、binary `50c9ed30bd69515ea2ca1efed8cb6b070b54d254ffffc1a7abed57292e64ed36`及2个聚焦CTest（6个GTest）日志，替代末次schema/identity未编译状态。尚无fresh-OUT driver验证schema/identity/DMK标签；SCF accepted-frame、材料精度/稳定性、startup和正式发布仍open，源码dirty。见C-089、[原边界](history/RT-candidate-before-2026-10-05.md)。

55. **LiNbO₃ ramp 的 E²/E⁴ 参数分解仍病态。** C-084 的单轨迹窗口拟合对窗口敏感，10–99% 残差 lag-1 相关为0.999、平台设计矩阵条件数379，且晚窗四次项变号。将其保留为探索性拟合诊断；单幅值 ramp 不能证明静态 `χ₂/χ₄`，更不能据此改正文献值。现有后续判断需要独立的多幅值/场历史证据；本审计不提交新作业。

56. **五种历史 PBE/SG15 材料缺同家族零场。** AlP/GaP/AlAs/MoS₂/NaCl 的历史单场图仅作 field-only reference；当前匹配零场 Dojo/PBEsol 图集属另一计算家族，跨家族图像差异不能隔离赝势影响。NaCl 的 Dojo 匹配也仅有 +x。见 C-085 及相关 field-zero 清单。

57. **Official-first发布门已关闭，科学门仍open。** 本轮main78b/developc899均clean且远端完整SHA匹配；此前ca5f dirty/unpublished是10/5历史。C-087/088旧工程事实保留；正式发布不认证材料精度、完整restart、GPU、变晶格或file-stage-A。入口见 VERSION_LINEAGE。

58. **占据、cadence与材料闭合。** f617把sHG正交频率限制为every1，78b修复manual ocp_set冻结/验证；不能把10/5候选every2当当前默认。PBE .04 matched field/zero结束并有局部J/P诊断，.01中断且原因未知；HSE未核当前结果。Gram pre-repair来自每次trial，smooth Berry不能证明密度/力不受正交化影响。完整SCF/步长/物理精度与净速度保持open；项目根 analysis/mos2-shg-metric-repair-20261006/README.md维护正文。

任何新科学结论若命中仍开放的上述缺口，必须在 CLAIMS 中保持 `provisional` 或 `hypothesis`；源码缺项和调度事实可以明确限定为source-only或operational证据。

59. **Berry与子群材料门。** main endpoint-A已接入；旧96a Berry结果保留diagnostic限制。原order1→2中心残差改善但积分比约0.958575，q-cache三对full-Berry减时不代表总程序净加速。c899 fixed23短测、current2/order2、resolved response与repeat/zero均为局部工程证据；raw J/P闭合残差、z-force漂移原因未解决，不认证HSE/长时/绝对精度。详见VERSION_LINEAGE和对应原报告。

60. **Dojo/HSE本地产物已补，当前远端状态仍未核。** 70个Dojo raw输入/exit0/完成/current已核，图集完整；53971/72已有377样本summary（C-103）。这取代10/8–10/12完全缺产物状态，旧SSH超时见相应审计。10/15的27项125查询被SSH关闭，不能把历史scheduler报告改成当前查询；科学dt/力/响应门仍open（C-095/102）。

61. **历史身份和本地重试。** 49120已有唯一RUNS行但旧orbital原始hash缺失；51937没有独立行，case metadata和批次回执来源/状态有歧义。不可倒填f617 replay source。DZP首次空间路径失败、pathfix中断、detached完成保留retry链；main78b同INPUT回归exit0但指标未分析。

62. **本地资源预留与单课题设计未验收。** rt_resources.py实现未测试，原子并发/owner拒绝/停止后释放需验证。用户选择先一个课题闭环；EFISH假设/材料/预算未批准，I-054保留下一步。本轮无新测试/编译/科学作业。

63. **完整子群当前门。** develop已到9c8f，空行/列工程测试与四次干净短窗计时闭合（C-096/097），取代先前prepared-only/空行缺口。物理网格、一般材料、长零场、dt、total-force及15fs共同z振荡仍open（AG-68）；原Si45/48/C-091证据保留。

64. **未混合 H provider 与新补偿链。** develop36741 局部未发布，Hartree probe 四文件 dirty 原位保留。连续 SCF H 差分及 drho 不能充作 $H[\rho_{out}^{unmixed}]$ 残差/误差证据；独立 potential/operator/spin cache 与响应界尚缺。新三节点队列和 nullable midpoint 无生产 caller；MPI 断言过而 launcher 非零或 death-test hang 的记录不升级。AG-49/54 的旧树问题保留；新 toy/C++ 门不替代 fresh-driver/材料科学验收。

65. **LiNbO3 原子/位点及有限差分对应。** Li 偶次 z 半差是对称性残差，不是统计误差；氧允许 transverse-even，odd 含线性 Born。完整10原子弱/强及外部FD site/settings/geometry/MoS2 vacuum 对应仍需核实；表格美化/立方NaCl补全不制造实测方向。

66. **AlP/AlAs 逐原子平移一致性。** 正号 yz E/2E/3E 存在稳定阴离子偏差，根因未定，物种平均不验收。AlAs 部分轨迹与匹配零场、符号/幅值/步长门未闭合，保留源文件和全部原子。

67. **网页与会话覆盖边界。** 不把Chat自述source review当独立复算；本审不发送消息。冻结164marker中152无可读transcript、12可读。只针对前次统一审计session01a12e1d读取用户请求及final并核报告/发布身份；其余无独立完整覆盖，保留。详见本审marker-review/session-coverage。

68. **MoS2力来源和15fs共同振荡。** 短窗SCC/overlap source-bound回放与OMP/坐标/SCF控制缩小故障范围，但15fs双方Jz/Fz振荡与4.33e-4eV/A力差仍open；不单归因fractional grid。旧矩阵只保留选定8/5端点，其余已永久删除。见C-097/098及[方法](../learning/accepted-state-force-and-clean-timing.md)。
69. **WS2时间/符号/续跑门。** 54071–54073报告exit0只有step501单行，不是50fs；54089–54091/54067当前未核。缺SG15匹配符号/zero、2D单位与足够长窗；不补猜或自动重跑。见[维护正文](../learning/ws2-signed-current-and-restart.md)。
70. **Upstream发布与验证谱系。** PR8145现11ee6f9完整remote匹配；保留旧abaf CPU/CUDA通过及abacuslite初始SCF负结果，不推断CPU型号因果，也不宣称最新CI全绿。HSE upstream仍dirty/staged待54115/54117检查；private f617与upstream beta10 candidate不同。私有fallback norm、DMcopy和late real-RI问题保留用户defer，不擅改源码。
71. **HfO2 SCF对照边界。** C-102支持受控现象的已记录局部结果，dt.01 Ex不能代替dt.02 Ez；是否普遍收紧阈值与最终力精度均open。原C-079横向dt诊断不因新Ez结果关闭。
72. **AlAs替换链与Berry占据兼容。** 54082–85 guard失败→54100–03→54108–11取消→54139–42 gdir0/time0；每次identity单列。65d leading-band视图保留density权重，不认证材料收敛。原54108生成输出已按用户授权删除、不可恢复；本审不删除任何科学数据。
73. **非线性符号/取向/归一化。** PRL89,117602 exact坐标未核、chi定义factor4差和瞬时J/P残差仍open。54126–33八例dt.01先行，未经批准的大符号/双步长矩阵不得启动；见C-099及[方法](../learning/raw-atlas-and-signed-response.md)。

74. **上游 PR 与私有 HSE 链仍分离。** 11ee6f9 的 PR8145 分支与本地 CPU/聚焦测试可复现，但最新 CI、完整 executable/GPU/material/TD+MD 仍未核；私有 f617/d92f 服务器链不能认证 upstream candidate。用户 review hold 保持。
75. **LiNbO3/HfO2 新控制不能合成单一收敛序列。** LiNbO3 `.05/.10 fs` 使用 tight-SCF，旧 `.02 fs` 设置不同；HfO2 `.01` Ez 与 `.02` Ez/Ex 方向和 SCF 不同。force 结果可作局部诊断，J/P 积分、h² 阶数和匹配零场仍 open。
76. **RT response solver 仍是工程原型。** native-memory state/observation/adapter/execution/lifecycle 测试均为 synthetic 或 source-bound；真实 step0→step1 imported-branch equivalence、独立 worker propagation、material BEC/epsilon 和 measured peak memory 未闭合。
77. **full/reduced sewing timing 批次缺当前 scheduler 结果。** 54278/54279 与 54292–54303 的输入/二进制/preflight 身份可追溯，但本审不把 queued/completed 历史快照升级为科学验收，也不新增 RUNS 结果。
78. **GaAs 仍是待评估候选。** Dojo Gamma 近零间隙和 0.5 fs 短探针不足以支持吸收结论；需用户确认 SG15/SOC、k 网格和时间窗后才可设计下一步，当前不提交。
79. **EFISH 方向已撤回。** Si EFISH 不再是推荐课题；GaAs/瞬态电吸收只是候选，材料、假设、预算和文献差异尚未确认。


<a id="AG-80"></a>
80. **RT平台历史工程记录与正式发布边界。** 原始BEC线当前7a74fd91、native continuation9d50af5b、Li sweep bd4299df、covariance224103ed、recovery5b16aa05远端完整SHA已核；不同功能线不可合成一个“最新后端”。本地/服务器旧测试、exact-image退休、RSS/NumPy/NFS/MCE及重试链按[逐条审计](audits/2026-10-26-item-classification.json)保留，未逐项独立重现即provisional/open。无transcript或会话覆盖不足的marker保留；不能以某delta合并替代。当前运行方法见C-108，历史状态不再覆盖当前摘要。

<a id="AG-81"></a>
81. **半程静态估计与独立参照。** Dojo235七材料十四分支本地完整证据已核，半程固定t0反射、各步长独立估计再h²、几何恢复和uniform ASR仍需匹配FD/完整平台控制。MoS2面外及HfO2的ASR敏感性不能掩盖；HfO2 FD已知跨设置，Li FD原子映射和PYATB匹配导出尚不足。Nb2O5无匹配FD；大材料平均约1e-3e不是逐分量误差界。用户提供FD计时与RT耗时可作工作流比较，缺原始计时/节点记录时不作净kernel加速。

<a id="AG-82"></a>
82. **同网格约简、阈值与重启须分开。** AlAs54300–03与AlP54292/54298的逐量比较、SCF与TD阈值区别、兼容网格自动选择和actual MPI布局仍按原分析条件解释。部分AlP/AlAs失败端点与241–242GiB RSS只提供线索，不自动归因OOM/LP64。Li covariance绝对/相对/单位化门与科学阈值不同；已有224103ed修复和短窗/启动证据不证明所有材料长期闭合。项目中仍活跃的R03/R05写者原文件未改。

<a id="AG-83"></a>
83. **HSE RI image与力/重启边界。** 728145/728190的14–15fs小差异仅限定该窗；共同父轨迹0–14fs缺Berry且端点归一化版本不同，不能画作两个完整修复run。冻结D(k)/EXX映射须先映射中心物理R并施加source-A phase，禁止沿用错误19.8%差异。该diagnostic源码目录Git身份未核，保留exploratory；public PR与RI prototype分开。静态psi→DM→EXX force数据流证明非冻结初始密度，不证明完整HSE移动基/Ehrenfest力正确；use_td_moving_gauge未启用的具体baseline范围保留。

本审补充AG-83：RI mesh twist、RT EXX force skip带缺失贡献warning及对象编译均为有范围的工程记录，不支持总力验收。11/2私有A/B回执已核；A54626构建成功后在`--check-input` Bus error，scheduler FAILED7:0；B54627正常收尾exit0，不构成配对改善。缺A有效同窗轨迹及完整产物比较，由原负责人排障；本审不重提。[只读原始日志](audits/2026-11-02-remote-terminal.txt)。

<a id="AG-84"></a>
84. **WS2时间窗、场幅与论文比较。** 实数峰值sigma_eff=I_even/(Lx E_peak²)与论文复振幅sigma的4倍换算是条件关系；论文Fig2强度/表I电流的数值一致性线索不是已证勘误。1fs非整数周期，1T/2T精确积分改善快振荡展示但50fs慢变/下滑仍在；旧单正场五频点不是匹配正负场频谱。仍需保留二维几何、basis/PP、实际场/频率、窗口和论文定义的未决性；不以eta最佳形状拟合验收寿命或稳态。

<a id="AG-85"></a>
85. **补偿后继实现与科学门。** 旧36741 get_vnew更新output-density势不等于独立HR assembly；后继默认关闭trial-H/Gint、三层容差、MPI同key失效和exact-zero K修复已有记录。当前97fd74c干净但本地未发布，远端没有对应branch ref；原GTests/CTest/actual-map计数本审未重跑。它缩小工程缺口，不自动关闭AG49/54/64或证明材料稳定/误差界。旧95个MoS2 INPUT为1e-7，不能冒认1e-10材料验收。

<a id="AG-86"></a>
86. **补偿/PT暂停与材料门。** 本地clean `65b03e335241e67284850c07983fff2396a493c3`保持用户10/31暂停；旧bc76/9f6/adaptive启动叙述仅属历史。实际producer General原native55+5skip/MPI2每rank60日志及42源blob身份本审核对；它是vnl0工程种子/两步/重建，不是KS基态、MoS2含Nonlocal、最终False/True caller或材料F/J/P精度。Strict order2 raw moment4.32438e−12>2e−12拒绝保留；GeneralAmbient显式扩展数学域，不修D/S、不放宽generator门或隐式fallback。全D合成Q/P~4但两rho细pair低于预设floor，22/24 resolved不等于全量通过。split/sign解释已被独立projector/顺序oracle取代，不当确证history/X bug；旧材料零场增长负结果保留。唯一正文为[frontier §17](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)，[逐条历史](audits/2026-11-02-item-classification.json)。恢复先解除暂停/认领，再最终源码发布、同SHA clean整版/CLI，后材料；本审不恢复。

<a id="AG-87"></a>
87. **PYATB参照与截断。** HfO2同矩阵1.1.2/K13/eta.1的10eV/.01结果xx/zz=4.448131/4.051542，40eV/.01=5.132643/4.751867；细步长和版本对比不能替代上限收敛。当前Note K35结果5.132619/4.751847的文件hash已核；旧参考的实际Input/矩阵未知，其他材料SCF1e-7、Li K10对RT K12、MoS2真空约定继续保留。见[唯一参照分析](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/hfo2-pyatb-matched/README.md)、[光学方法](../../../../studies/rt-tddft-dialogue-knowledge/10-pyatb-optical-convergence.md)。本轮125 SSH关闭，未更新作业终态。

<a id="AG-88"></a>
88. **TZDP短窗不补成平台。** LiNbO3单幅值signed有效64.378635pm/V含高偶次且两个初态独立；AlP54381/AlAs54382失败短窗原因未核。AlAs9.99fs/6.87%平台场的TZDP/DZP比.919574只支持条件预测−77.6656pm/V，不是实测平台或误差区间；设置、阈值、k和binary差异保留。原始链接和hash见[逐条覆盖](audits/2026-10-29-item-classification.json)。

<a id="AG-89"></a>
89. **续办与独立会话覆盖。** [唯一登记](../../../../studies/research-ops/followup-pilot-20261028.md)：F1历史signal9根因未定；F2 AlAs交付及44来源已核(C-112)，F3既有交付保留。轻量单线程复算未因他人预留停止，未修改资源登记。VPN首次no_saved_server后启动已确认iWAN恢复125，不混淆iKuuu或改未知网络。335markers逐个记录路径/ID/hash/可读状态；仅10/29自身审计会话独立完整覆盖，不能以相关delta清理其他会话。见[marker覆盖](audits/2026-11-02-marker-review.json)。旧F2未分析/125不可达为被取代状态，原文留10/29报告。

<a id="AG-90"></a>
90. **偏置谱与网格门。** MoS2 early/mid/late native剩余窗不同，共同4fs/1–11eV采样alpha差<.041%、mid/half归一sigma差<.01%仅是该分辨率pilot。BTO旧8³ probe/half在24.25/25.42fs日志SIGTERM，run.exit0为shell trap，不认证完整30.28fs；zero_probe730025与729748重试关联保留，最新PBS状态未本审核实。C-113支持同12³子群恢复及明显网格依赖，13³残余变号；14³虽本审核程序完成，仍需原负责人按compare_bias_current.py/compare_subgroup_meshes.py形成完整匹配比较再定谱网格。不提前验收吸收或k收敛，不建另一套分析。

## 受影响缺口的现行覆盖

- **AG-83**（观察11/23）HSE14fs新配对及共同J−dP/dt残差17.7242%沿用原处置。spin8285的PR8321最终版本已合入上游，[合并回执](../../../../data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/hse-threshold-20261119/pr8321-merged.json)；首次ASE偶发失败原因未据重跑通过认定修复，原731199截断保持历史。
- **AG-86**（观察11/19 12:39）R04有新的同二进制MoS₂短窗对照，长.04fs在5.42fs中点相容门拒绝。已接受5.40fs内相对有限.005参考，P/J/MoF误差较raw.01的比值为0.4383/0.5896/0.2453。平台未完成。用户暂停后两条raw进程丢失、缺原生退出，已由owner核实释放预留；[中断回执](../../../../analysis/quasistatic-defect-theory/history/pt-material-20261104/mos2-raw-9p6fs-post-pause-interruption-20261119.json)；[原方法与暂停回执](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)。
- **AG-90**（12/14）736237 用户停止，100 fs 目标撤回。[75 fs 状态与终点](../../../../data/bto-bias-probe-20261030/mobile-E100-100fs-20261205/stopped-20261212/verification.json)。内部候选 56060 净力超门，暂缓该路线。58096 两支固定构型谱已交付（见 CLAIMS），外部构型缺同方法独立 RT 有场验力。虚时 BTO 8³ 另有电子收敛而力未过门的盲测，条件见 [静态诊断](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/LEAN_REPORT.md)。

<a id="AG-91"></a>

- **AG-91 / spin-current**：nspin2 out_current2自旋标签交换复现1.5529%末端Jz差，issue8285；SOC nspin4短Si旋转/零场控制通过并不证明绝对电流完整或电连接项抵消。out_current1遗漏通道为源码发现，未本审数值复现。复用[自旋回归](../../../../analysis/hse-bvk-boundary-audit-20261018/spin-current-20261104/README.md)与[SOC](../../../../analysis/hse-bvk-boundary-audit-20261018/soc-current-20261104/README.md)；此前“无SOC runtime”仅历史，不能据nspin2缺陷外推SOC。

**11/12 历史快照** 已由上方现行覆盖及11/19审计更新，原记录见[11/12审计](audits/2026-11-12-unified-project-memory-audit.md)。

移动离子审查的若干缺修已由独立分支回补，有限温四项修复有匹配对照，[版本和局限](../../../../data/rt-md-audit/20261119/temperature-fixes/REPORT.md)。变胞sHG和非规则k下RI失败继续列明。后继移动基实验已跑MoS₂短窗及15.04fs，但仍有电流与极化导数差异，[原结果](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/mos2-finite-t-ey-ramp/moving-gauge-full/733798.mu01/README.md)；实验分支的局部验证不足以覆盖全部动力学条件。

MoS₂构型光谱（11/23）同初猜.10/.05fs实部谱差约33.95%；新.025fs原始构型对照支持当前步长的差异，定量构型归因仍需时间步收敛。[不同对照及数值限制](../../../../analysis/excitation-spectra/history/mos2-strong-bias-20261120/REPORT.md)。扭转双层模型的独立层反例、键能分摊及电荷转移加密敏感性见[停止判据](../../../../analysis/autonomous-rt-research/tbg-thz-layer-energy/REPORT.md)。

R02 J−dP/dt幅值差（12/2用户判断）轨道截断/基组规模为用户当前主要解释，保留原控制条件与未决证据，未以本次同步宣布科学根因验收。SOC对称性推导和代码落地分别等待后续工作。

12/3新增实现边界。Hubbard电流数学核/完整构建及U=0逐字回归通过，FeO U=5单串积分残差基线97.2802%、候选97.9797%，双自旋多串另有首步相位跳变，原owner已保留失败并明确先定位基线J/P链。[原诊断](../../../../analysis/rt-code-maintenance/history/rt-hubbard-current/REPORT.md)。非共线力仅标量赝势Si静态差分最大6.91153e−5eV/Å和零场RT差2e−10eV/Å通过；SOC初态残差8.4759e−8未达1e−11，有限场同态总力差分/磁性SOC/移动离子仍缺。[失败现场与下一步](../../../../data/rt-spinor-hybrid-force/delivery.json)。固定离子HSE SOC力不在主线本轮验收范围，[已验证路径](../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/README.md)。

CoF₂ 三档 U 的全 k 静态自洽已收敛，105 点约化路径在 180 步后仍有占据异常。保留该负对照，偏置绝缘态制备与实时移交仍待验证。[静态收敛表](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/official-67d6746/static-scf.tsv)

12/9 CoF₂ 后继。保留旧 105 点占据异常与 Day 2 原第 261 步 SCF 失败。强暗终段两轴超过每轴输运门槛，载流子同规范投影仍待验。弱暗 .143 截至 33.89 fs 无匹配末窗，已按用户决定停止。现有全 k 泵减约化 k 暗的自旋差还需同网格对照、轨道磁矩及更长时间窗。Day 1 场面积口径的约 20% 幅值敏感性保留。[暗场诊断](../../../../submissions/cof2-bias-photomagnetism/day2-bias/submission-receipt.json) · [泵浦范围和后继](../../../../submissions/cof2-bias-photomagnetism/day2-bias/core-533-dec09/launch-receipt.json)。

12/7 审计后继。Si SOC 初态的两次失败保留，新正则化初态短例见 [续查回执](../../../../data/rt-spinor-hybrid-force/resume-gga2/receipt.json)；有限场同态总力差分、CoF₂ 力及移动离子仍开放。FeO 多串 Berry 跳变已有独立修复，常规电流残差仍大，扩大基组的定量范围见 CLAIMS。

sHG 虚时与实时（12/10）。Si₂ 直接冷启动和慢升场的同场平台失配，NaCl 5³ 的 J 积分与 Berry 变化未严格闭合；原生 q0 短接缝不代替动力学平台验证。NaCl 约化首轮被场梯度门拒绝（exit 134），Si₂ 误用空 k-star 导致 +U 崩溃（exit 139）；两组全 BZ 均完成。真实约化后继已完成 NaCl 同支和 Si₂ 固定原子对照，见 [TEST_FAMILIES](TEST_FAMILIES.md)。[早期平台对照](../../../../worktrees/shg-imag-time-solver/docs/developers_guide/specifications/sHG_Imaginary_Time_Gate_1.md) · [约化实测](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/REPORT.md) · [CoF₂ 重试](../../../../submissions/cof2-bias-photomagnetism/shg-relax-48967b460/submission-receipt.json)。

SnSe 首筛（12/14）。原 MPI 停滞和错误绑核已接续，58206–58217 外层 91 是旧日志文案误判，原电荷续算 Berry 已完成。层谱首轮 737009 的 AO 接口误差经厄米完成和逐 k 光学权重复核。弛豫后 q48→96 总谱相对 L1 仍约 4.90%，光致力和结构写入未验证。[弛豫对照](../../../../analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/README.md)

CoF₂ 弛豫（12/14）。58139、58243、58260 线搜索失败。58286 迁至 737045，第三步母 SCF 用尽 240 步，种子只属第二步。737161 小网格三步有终态，旧母 SCF 同几何力差仍约 0.0059 eV/Å。737175/176 在 0.005 eV/Å 下均收敛，最大构型差 3.40×10⁻⁵ Å，但同 R₀ 场项相差约 69.15 meV/cell。737304/305 原几何及 737313/314 从宽阈终态重启均遇 BFGS 半径下限，未得严格种子。后继 .159 已交付，密网格分支问题见 [CLAIMS](CLAIMS.md)。[几何对照](../../../../data/cof2-bias-photomagnetism/shg-relax-49fdacac-opt1-opt2/opt2/terminal/pair-geometry-0p005.json) · [拒步回放](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/INTERRUPTIONS.md)

CoF₂ 直启。737350 用户取消，GV101、SIGTERM、0 份 WFC，两个退出脚本报 0 仍未收敛。737364 零场 GV99 残差 9.7451×10⁻⁹，与直接含场同轮的 0.13833 不能构成两份已收敛波函数。冻结 H/S 的非厄米诊断不能单独解释该差异。移动轨迹须核实际释放时刻、跨胞能量与暗对照。[初始化证据](../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533/initialization-check/submission-receipt.json)

### 12/17 后继

- 737430 在 cu20 遇不可纠正内存错误，rank 5 退出 255，未出力。[737579](../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/peer-dense/retry1/submission-receipt.json)已用完一次授权。两种构型的密网格力均超阈值，仍需分离初猜和极化分支。移动轨迹的释放和终点已核，运动基组连接项未启用，跨胞能量与同构型暗对照仍缺。早期泵后 5 fs 的不同构型磁差暂不归因。
- TD10 保留 58729 收集失败→58730，58735.17/.18 用户停止的短窗，旧 U 拒绝、.83/.86 故障注入和 .96 缺 STRU。[P17 两步对照](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p17/README.md)同 32 核、全 k，Si₂₀、BaTiO₃ 20 原子、MoS₂ 21 原子分别 11.49、4.54、5.34 倍，力差 2.49×10⁻⁸、3.42×10⁻⁷、4.06×10⁻⁷ eV/Å。后两者超过原 10⁻⁷ 标记，.360 修正又多两轮。原窗口继续核少 k 点路径。AlN 初态力另核。

### 12/21 开放条件及已处理故障

- **CoF₂**　已核 100 fs 自旋时序。零场 R₀ 静态和初态 Löwdin 单 Co 轨道矩约 ±0.06960 μB，未达指定 0.4–0.6 μB，暂未读取泵后轨道矩。由原窗口对齐[投影定义](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/rt-mobile-533/ORBITAL.md)。运动基组、暗对照及跨胞限制沿用。
- **AlN 两类力差分开处理。** v0.2 固定 MKL 16、2 MPI × 16 线程的初帧两 Al 误差抵消，总力不能发现约 0.0163 eV/Å 的单原子偏差。[v0.4.1 线程隔离与两入口复核](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v4/audit-force.md)。另在 25 fs 与同门 v3 比较下层 N 的 y 力，原时序差 +0.016653、仅改积分区间 −0.018003、再改历史相位 −2.89×10⁻⁶ eV/Å。[时序诊断](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v53/field/README.md)只说明能重现差异，保留现行时钟。原始力与扣除平均力需分开比较。
- **失败与停测**　58735.477/.569/.1037/.1445 由修正或重试接续，.1566/.1567 绑核失败后为 .1573/.1574。[首轮选优](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/fair32/README.md)剔除四个失败和两个异常力样本。隔离版 .2354 堆损坏未定因，未进入发布版。.2986 编译失败→.2988 构建成功，.3044 弃用进程内采样，.3086 为故意制造的写档冲突。[长测](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v53/field/speed/period500/README.md)按用户决定停止 .3403，另三项未启动，不续跑。58735 的外层 STOPPED 不表示每个数字步停止。
- **性能边界**　P61 的 BTO、MoS₂ 留存旧力差标记。AlN 10⁻⁶ 示例短窗约 1.28 倍来自中间构建，与 10⁻⁸ 的强场 100 步分开。预览 AlAs 的自动与关预测相对严格参照最大力差分别约 7.41 和 2.14×10⁻⁶ eV/Å。长时漂移和跨机可迁移性未证。

### 12/24 适用范围与后继

- **AlN**　上次 10⁻⁶ 初猜路径间约 10⁻⁴ eV/Å 的力差仅按该例接受，用户已要求停止复测。[第三批对照](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/trials/README.md)局部场拒绝后与 .4754 最大差 1.20×10⁻¹¹ eV/Å。旧动量读出只作构建故障史。235 全相位对照不包含 2 fs 全段的步长减半或扩基收敛。
- **TD10**　AlN 相同 50 步，d5dda298 对 aa335241 的最大力差 8.60×10⁻¹¹ eV/Å，相对独立 10⁻¹⁰ 严参照仍有 7.78×10⁻⁴ eV/Å。Si 极小正占据带的逐轨道等价性、整步重入和非混合规范 EXX 非零重启未证。[候选验收](../../../../submissions/rt-code-maintenance/td10-integrity/v1-final/README.md)。MP 负权重不兼容。b04 的 .5040 为测试初值错误，cc532164 仅更改测试，.5044 通过。返工分支后续提交尚未作为发布验收。
- **失败和停止记录**　v0.6 的 .4200→w168、.4604→.4605 等见[失败与后继](../../../../submissions/rt-code-maintenance/td10-window/attempts.md)。w286–288 仍独立于原总回执。重构 .4731→.4732/.4733、.4735→.4736、.4791→.4792 均有后继。[隔离原型](../../../../submissions/rt-code-maintenance/td10-integrity/joint-layout/experiments.md) .4902 的线程指针故障已修正并复核。GaP .4934 的原生日志退出 0，GaAs 等原停测项不自启。
