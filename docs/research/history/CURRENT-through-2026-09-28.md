# 当前研究状态

历史链接修复：原文来自账本 `58b82b2185a9abd99af99d64c4950c5e393fad2e` 的同名入口；迁移后相对链接已调整。当前入口见 [CURRENT](../CURRENT.md) 与 [KNOWLEDGE](../KNOWLEDGE.md)，本页仅作历史检索。

更新时间：2026-09-17（统一审计；125只读SSH成功）

## 已确定

- HSE/sHG 输入密度相位根因和 MoS₂ current1 正交漂移根因继续成立。
- full-band Löwdin 是强诊断/稳定性方案，分布式实现与旧实现数值等价；但它不再被视为未经限制的最终物理方案。
- 当前主算法方向是 **occupied-only + 精确 sHG 中点相位 + endpoint-H/S 一致性**。
- 吸收谱旧“full-band Löwdin 与 native 重合”结论已撤回，因为运行实际未使用 Löwdin binary。
- 正确的 occupied-only beta7 吸收谱 Jobs 48278–48281 已完成；在四个 dt、25 fs MoS₂ 输入下与 legacy/native 仅有约 `1e-10` 相对差异。
- AlP 长时失败是约30小时后最后 BLACS process column 的匿名堆快速增长并耗尽节点；真实 metric 的 isolated PZHEEVD replay 到11M调用仍稳定，因此 eigensolver-only call-count leak 不是充分解释。
- `J` 与 `dP/dt` 的一致性依赖基组、k网格和指标。旧基组 AlP约有6.7%、MoS₂约有5%幅值差；新导入TZDP k12把幅值比改善到约`0.999--1.000`，但k24仍为`1.007773`且残差/积分闭合不为零。目前不采用统一缩放因子，也不修改current单位。
- WS₂ 1.00–1.50 V/Å 正场结果只作强场诊断，不能作为微扰电导率；低场 `±E`、零场与频率扫描尚在闭合。
- 项目记忆入口已固定为 `work/research-ledger/`，不再随正式源码工作树切换分支而失效。
- beta7 绝缘体稳定版的正式运行基线为 `d862dd86693234f7e3bbf51e2961cbaa44702fb3`；125 二进制与原 INPUT 哈希已登记。远端集成分支后来推进到其直接子提交 `8c887b6f6e1185201b7d5c0e4eaab66683a6910b`，不得把可变分支 tip 与已运行 commit 混写。
- beta7 HSE/LibRI 有两层 density/history frame 缺陷，另有 cached-left EXX 缺项（C-036）。固定离子修复 `d742e1ca8a96c79951a69d8af4ede1631d2b250e` 和 phase-map fallback `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063` 已核对GitHub。49283现已只读核实完成615步HSE/EXX轨迹且输入哈希匹配，但projection文件没有直接`N_exc(t)`标量；49497/49498的k12/k16结果仍未过J/P/Nexc逐观测量`1e-3`，固定离子结果不认证TD+MD（C-059）。
- AlP dual-restart 长时 A/B 已完成：提高 checkpoint 文本精度没有消除主方向接缝或后期 Jx 毛刺，但把 Jy/Jz 对称性噪声压低约 2000 倍。该结论只适用于旧生成场 A 时间层版本；下一步需在 corrected-A 谱系上从初态保存/恢复完整传播状态。
- WS₂ 48330–48334支持2.80–2.84 eV宽峰区；48332/48422的`.05 fs`偶响应为`209.41 µA·Å/V²`，零场/幅值/步长仍未闭合。48423只有5 fs；49028已取消，最终电流文件2302行，不是25 fs完整控制。内存分配/起始电荷警告不等于OOM或科学失败（C-037）。
- HfO₂ erf 力轨迹 48419 已完成。正确端点为 `q=2*MDSTEP`；全程原点约束拟合与零点到最后5步割线仅差约 0.1–0.2%，不支持 Born 电荷在该轨迹中大幅变化。近零场或平台上的局部 `ΔF/ΔE` 因分母过小而不适合作为严格零场值。
- MoS₂ 投影验证 Jobs 48784–48790 均已完成。固定 `k=1.64637176 fs^-1`、`dt=.01 fs` 的 `1e3/2e3/4e3 V/m` 电流、Berry 极化和平台力呈干净线性，Born 力约为 `Z*_yy(Mo,S,S)=(-0.84689,0.42345,0.42344)`；但 `1e3 V/m` 的投影激发数低于零场数值泄漏，尚不可分辨。
- Job 48790 不能作为历史 absorption-equivalent slow reference：本批 fast/slow 均使用 `c=1e-3`，有限左截断造成高频泄漏；恢复历史 `t0=7.5236 fs`、`k=.4575 fs^-1`、`c=5.64267e-7` 后，权重比才回到原推导附近。
- 从 `F:\Codex-transfer\abacus-zstar-project` 导入的 681 个文件已逐路径/大小核对；它们是无顶层 `.git` 的迁移工作资产，不是正式源码版本或 Git 谱系。根 `AGENTS.md` 的唯一同名冲突未被覆盖。
- MoS₂ 49118–49120、49188和49191均已核验COMPLETED。既有结果支持继续调查平台振荡，但小场投影仍未分辨；本轮不把保存的汇总自动升级成独立原始数据重算。相关delta的剩余校准/版本链仍pending。
- 电场定义入口为 `studies/field-design/README.md`；优化只用端点平均stage谱 $G_h^S$，FOH仅诊断。`k≈.250303E_g,c≈1e-4`只是工程起点。新开发分支将amp解释为真实平台，旧输入换算不得跨版本套用。
- 无投影active-mask提交 `5e619d3a76041ad3fd6bcfc5b32150ca41f07843` 已推送核对、ZIP核验且现存专项测试11+4通过；治理全局依赖/文档警告仍保留，不是科学运行放行。
- 对称性分支远端为 `c7606336cbac84f9ab50c2f25efea797dfa4a2dd`；当前工作树有用户未提交改动。Si静态-sewing子群8→5 k点的现存14线程数据复算DMK/电流到舍入误差（C-038），但完整保场群、EDMK/力、Berry、HSE、多MPI和移动离子均未闭合，不作为正式科学版本。
- 对称性开发已到本地`747e9d26...`上的dirty候选树：HfO₂固定离子单MPI电流/rho/力短A/B仍成立；最新一阶matched test还闭合了恢复EDMK后的固定离子force（打印力最大差约`4e-12 eV/Angstrom`），full/reduced wall约`1.35x`。Route-A多MPI仍只限显式门控、KPAR=1与参考路径；Berry、HSE、移动离子、一般多MPI和正式版本仍open。
- MoS₂本地匹配场尾测试支持：同`k=.4575`时`c=.01`相对`.001`显著放大平台振荡，但平台均值只变约0.005–0.014%。按DeltaPy、Mo/S Fy、Jy分别估计，当前工作区间为`1e-4 <= c <= 1e-3`；S力/J将下一个直接检验推向`c=1e-4`，现在不是收敛证书（C-040/C-041）。
- WS₂ SG15/user-W-2f本地cell-relax明确收敛，primitive PyATB精扫在2.76 eV给出25.73164 uA/V²（C-044）。Job49451本地产物已闭合500点/25 fs，正场phase-balanced估计174.35 uA Angstrom/V²（C-047）；仍缺匹配负场、零场、幅值和dt，不能称最终shift conductivity。
- physical-time shifted-erf与observable cadence已随`e7deb90d789d58c72a920ff0628deba1e56be7b0`推送核对，125 binary为`2355e96c...86aee`（C-052）。HfAlO 49721/49722正场`.05/.10 fs`均有完整本地产物但未过dt门；49741/49743零场相减显示J/P/F场相关响应，同时平台仍有残差。MoS₂ 49899-49903修正路径后均已完整结束，正场筛选给出HSE约`-6.25 pm/V`、PBE前三平台约`4.8 pm/V`，但缺`-E`/零场/三步长且两泛函current定义不同（C-061）。
- Berry Phase 2A的32x2探索样本显示overlap/prepare约27 s主导单方向计算，GEMM与LU次之、Allreduce很小；但诊断树未提交且严格P/J比较未过，必须先闭合重复性控制，不能宣称无扰动或性能收益。
- 现有短窗模型不能用最初1 fs预测平台误差；较晚6.6--7.6 fs局部MoS₂ Py校准虽在既有数据上达到`.849 per mille`，仍是后验、状态依赖结果，不是初始短窗或通用预测器。
- DMR workspace同binary HfO₂短A/B只证明workspace/restore局部降本，总墙时差仅0.0038%（C-051）；普通full-BZ/HSE不走该symmetry cache，不能宣传通用speedup。
- 系统测试矩阵现将一个场扫组织为多平台单任务；只有固定物理的`h,h/2,h/4`且`R->4`才给二阶外推。这是方案与验收规则，不授权新计算（C-045）。
- 单轨迹准静态缺陷补偿的解析/模型链已推进到full-curvature与history方案的约四阶全局密度收敛；它仍不是ABACUS或材料验证，实际metric/frame、startup、稳定性、observable与墙时门均open（C-060）。
- Berry local cache/OpenMP候选在同binary Si短跑中闭合单MPI legacy/cached输出并降低prepare局部时间；4MPI smoke异常慢后停止，源码仍dirty/unpushed，不支持分布式、HSE或大体系性能结论（C-062）。
- 七材料TZDP结构与44-case输入包已冻结。P1仅提交19个`1e5 V/m` case；2026-09-17约12:52只读状态为51933--51941完成并有完整计数、51942--51943运行、51944--51951排队，P2 25例未提交。尚无科学响应验收（C-064）。
- canonical storage迁移已有41份receipt与本地commit `146f38c...`；历史`docs/figures/results`仅为兼容视图。commit尚未推送，三个UNDETERMINED tmp项和dirty/unique worktree保持原位（C-065）。

## 2026-09-21统一审计更新

- Job 51895 的 HSE+sHG/TZDP 20x20固定离子轨迹已完成身份和输出闭合：615个J/P点、400个k点投影、`N_exc`平台约`1.39729e-4`、主方向J--dP/dt相关`0.99999993`；它不是历史8x8的纯k点收敛对照，HSE力路径未接通（C-066）。
- Mo/S赝势、`1e6/10`场幅、`.04 fs`和PR#7709适配重跑均已形成有本地产物的诊断边界；主方向线性/一致性可复现，但资源、source、布局或初始单原子力异常仍阻止因果归因（C-067--C-070）。
- 准静态缺陷补偿已经是可运行的dirty组件原型，并有history/stage/adapter/startup/workflow测试与`.01`短控制；`.05/.10`安全门失败，生产接线、正式版本和材料级长窗均保持open（C-071--C-072）。
- P1本地图集目前是17个case/153图；调度器中51933--51951与51995--51997已完成，但51943--51947缺本地原始目录，生命周期不提升为科学响应验收。53531/53532完成但未分析，53533启动失败且无current/MD_dump（C-073--C-074）。
- 当前审计冻结了20个pending文件（17 Markdown、3 identity JSON）和35个pending-review marker；三组Berry精度材料与identity JSON因证据不可独立复现继续保留，缺失或锁定transcript不清除。

## 当前最重要的下一步

1. 用同一脚本闭合47955/47995/48050。MoS₂ k12–k24已有分析且本轮复现：斜率0.95264→0.94388，幅值差未消失；下一步是物理时间轴、积分/微分与dt联合验收，不重复“下载k20/k24”。
2. WS₂ 49451完整正场已到位；下一步若获授权是匹配负场（再加零场/幅值/dt），用`[J(+E)+J(-E)]/2`闭合，而不是继续从单正场174.35推最终值。
3. 49283真实终态已闭合；下一步定义并执行projection离线`N_exc(t)`后处理，同时闭合constant-A/矩阵回归。49497/49498可用于k敏感性，但不能替代冻结8×8身份或认证移动离子。
4. corrected-A 谱系从 fresh 初态保存/恢复完整传播状态，并保留短 uninterrupted overlap；不再重复只增加 checkpoint 小数位的长跑。
5. 对 HfO₂ 做可分辨的低幅 `±E` 中心差分以获得严格零场 Born 电荷；现有单条 erf 极端尾部只用于方法与时间层诊断。
6. 对 AlP OOM 做成本受控的 full-`norm_psi/evolve_psi` 长 replay或阶段分配归因；不再重复 eigensolver-only replay。
7. MoS₂不再等待49118–49120；coherence范数已确认近似与`N_exc`重复，下一步是同frame速度算符的`Jdiag+Jcoh`闭合，不再只增加一个标量范数。
8. 先写多台阶J/P、多材料弱场Z/chi及高阶响应的完整方案供老师审阅，再分阶段测试；少量台阶的误差校准只是待验证方案，不是统一乘法修正。
9. 49899-49903终态与完整输出已核；若继续科学闭合，应补匹配`-E`、零场与三步长，而不是重跑同一正场。49742/49919仍按既有缺口单独核验。
10. TZDP包已完成第一轮本地J/P/E核验；若要升级运行身份，仍需补独立KPT、binary SHA和资源bundle。HSE k点若继续，24×24只是下一采样点，横向物理归因仍要`±E`/零场。
11. Berry诊断先做baseline-baseline与diagnostic-diagnostic重复性，再决定严格门与64x1/16x4矩阵；不在未提交探索树上宣称优化完成。
12. 短窗预测若继续，改用midpoint-stage与因果history特征并严格冻结训练前缀；不重复用后验平台窗证明最初1 fs可用。
13. 等待P1 51933--51951自然进入终态后再统一下载与逐观测量分析；不提交P2，不把已完成9例的生命周期提升为科学结论。
14. Berry local优化下一步只做匹配多MPI布局与重复性门；在源码commit/push和大体系/HSE验证前不宣传speedup。

## 2026-09-21 本轮只读补充

- 用户指出 HfO₂ 电流结果有问题后，本轮将 HfO₂、GaP、铌酸锂全部排除，不再用 HfO₂ 作为半程镜像证据；没有提交、重提或重跑作业。
- 仅核对不需零场相减的完整单场原始轨迹：MoS₂ `24x24x1` 的 x/y、AlP `10x10x10` 的 x/y/z、NaCl `10x10x10` 的 x。场本身中心对称残差不超过 `0.031% RMS`；J左右对称 RMS `0.709--2.335%`、峰值 `1.220--4.187%`；P中心对称 RMS `0.591--2.119%`、峰值 `0.915--3.192%`；同向逐原子力最大 RMS `0.062%`，积分 J→P 相关不低于 `0.999970`。
- MoS₂ z 的场向 P 为数值零且 J/P 不闭合，明确剔除。上述结果只说明这些完整轨迹可作为候选验证门；实际半窗截断、留出重建、`t0` 网格偏移、raw-J噪声、步长/场尾控制仍未完成。53546/53547/53548终态因125 SSH 22端口超时仍未核实。

## 新任务最小上下文

本轮逐条分类185项delta；安全合并与保留队列分开，见[9月3日审计](../audits/2026-09-03-unified-project-memory-audit.md)。缺记录、未闭合科学解释和未提交测试树不能用推测清队列。中央账本更新不修改源码工作树或科学作业。

补审结论：HfO₂截断通过不代表时间步通过，`.05/.10 fs`曲线外推仍有11.42%归一残差（C-034）。HfO₂投影小残差未校准，不是严格激发上界（C-035）。用户放弃三个缺失记录marker并确认归属修复；其余三份历史已分类，具体未决科学问题由AUDIT_GAPS跟踪。详见 [历史补审](../audits/2026-08-31-history-followup-audit.md)。

1. 先读本文件；只按当前问题检索 `CLAIMS.md` 或 `AUDIT_GAPS.md`。
2. 查运行身份用 `RUNS.tsv`；查源码用 `VERSION_LINEAGE.md`。
3. 不从历史对话直接复制结论；对话只用于发现候选证据。
4. 新测试先归入 `TEST_FAMILIES.md`，尽量复用现有分析脚本与参数矩阵。
5. 未核实的信息写“未核实”，不要补猜。
6. 单个任务的新持久变化先写 `.project-memory.yaml` 配置的 E 盘外部 pending 队列；只有统一同步任务更新主总账，已处理 delta 才可归档进仓库。
7. 稳定账本位于 `work/research-ledger/`；不要从当前源码 checkout 的分支猜测账本是否存在。
8. 根目录迁移的 `abacus zstar` 资产没有顶层 Git 身份；复用其中源码、INPUT 或结果前必须重新核对 provenance，不能据目录名推断正式版本。

## 2026-09-24 统一审计增量

- shifted-erf builder 中 `eta` 同时影响 warm-start $k$ 和可行域约束；最终 $(k,c)$ 是重新扫描后按总步数目标选择的结果，不能把不同 `eta` 的参数差解释成仅有图形水平平移。源码与稳定学习见 [字段选参与采样中心学习](../../learning/2026-09-24-field-selection-and-mirror-interpolation.md)。
- 半程镜像的非网格中心必须在精确 $t_0$ 及反射时刻插值；9/22 修正力镜像图仍只作可视化诊断。C-076/I-049 的单场候选数值不升级为半窗留出或生产节时结论。
- Berry order-3 的四条 x-link 相位误差优于 order-2，但前两条 log-determinant 幅值误差变大；y-link 中仅第一条相位误差改善。order-1 仍是默认，order-2/3 保持 opt-in，完整方向/k 网格和物理 P/J 门未闭合（C-078、I-050）。
- 准静态补偿 9/24 源映射复核与旧 `+E^2 L_AA/12` 结论冲突；旧 focused test 复用了同一预期。没有改源码、编译或材料重跑，系数与其材料含义保持 open（AG-49）。
- 本轮到 125 的只读 SSH 22 查询超时；收据中的初始状态不等于当前终态。审计涉及的 Slurm 作业不新增 RUNS 完成记录、不推断科学有效性（AG-51）。
- 分析图集整理与零场/多方向材料增量见本轮审计报告；已核实的输入包/派生材料仍按 scoped/provisional 口径，不替代 scheduler 和逐观测量门。

## 2026-09-28 跨任务记忆统一审计

- 冻结输入为22份Markdown delta（470条结构化记录）和3份Berry source-identity JSON（总计473条）；SessionEnd审计队列44个marker，全部`pending-review`。输入SHA、marker/transcript状态及逐条分类见[输入清单](../audits/2026-09-28-input-manifest.json)、[分类表](../audits/2026-09-28-item-classification.md)和[审计报告](../audits/2026-09-28-unified-project-memory-audit.md)。
- HfO₂ Dojo field-zero对照新增C-079：两点dt比值强烈指示横向$\Delta P_z$主要随$h^2$缩放；这不是收敛阶证明或非零$\chi_{zx}$。AlP交叉场新增C-080只登记正号E/2E/3E代理。AlAs K16失败作业的31点上升沿筛选新增C-081，不外推到平台或最终张量。
- 125在2026-09-28 13:00只读核验：AlP K16 jobs53702–53704有完整轨迹；AlAs53705–53707失败且仅有partial output；错目录LiNbO₃ jobs53727–53730不算RT；修正jobs53740–53743和Berry order-2 jobs53756–53758仍排队。不得从终态推断科学接受。
- Berry q-cache候选已推送并远端核对full SHA `7692afe4c286608b0fac9bf01ea40f9a9dbb859e`；600项矩阵等价只关闭局部正确性门，不关闭端到端净速度或P/J门。
- 准静态系数冲突仍由AG-49跟踪；原型停在用户暂停时最后source edit未编译/测试的边界（AG-54）。所有22份delta、3份source-identity JSON和44个marker继续留在外部队列；不归档/清除，待冲突判断、运行证据闭合和transcript覆盖确认。

### 下一步

1. 等待53740–53743与53756–53758自然进入终态后，先核运行目录和完整身份；本审计不采取调度动作。
2. 对AlAs K16失败原因保持未决；31点$P_x/(E_yE_z)$只属上升沿筛选，不自动重提或报告最终$\chi_{xyz}$。
3. 保持准静态系数冲突open；后续恢复前遵守用户暂停边界，先复核源码与独立离散映射。
4. 完成每条delta的全信息覆盖和SessionEnd transcript映射后再考虑清理队列。
