# 结论账本

| ID | 状态 | 结论 | 证据 | 边界/下一步 |
|---|---|---|---|---|
| C-001 | supported | HSE/sHG 输入密度 HFX 相位符号错误是原始 Pa/Pb 大漂移的根因。 | B-20260727；6×6、8×8 old/patched | 不自动推出 current2 已正确。 |
| C-002 | supported | MoS₂ ramp 平台漂移主要由传播子空间正交性丢失驱动，Endpoint-A 时间层不是主导项。 | 基线；`metrics.json` 中无 Löwdin shift/peak .8126/.6977，Löwdin .002239/.007217 | 适用于已测 ramp 条件。 |
| C-003 | supported | 分布式 full-band Löwdin 与旧 rank-0 实现数值等价。 | AlP dt=.02 fs 相对 RMS `7.32e-5`、最大差 `3.84e-12`、峰值比 `.9999958` | 等价性不等于 full-band 算法物理上最终正确。 |
| C-004 | supported | full-band Löwdin 后残余电流仍有显著有限时间步误差。 | AlP dt=.01/.02/.04/.08；45–50 fs 均值 `3.08e-10/3.71e-10/6.46e-10/1.84e-9` | 需 occupied-only 和更小 dt 对照。 |
| C-005 | supported | HHG 比低频极化更敏感于正交处理/空带处理。 | P RMS 约 .2%，J RMS约2–4.3%，H3 强度差最高约45.7% | 方法标签与运行身份已由指标包和 registry 交叉核对。 |
| C-006 | provisional | 减少 nbands 会减弱部分时间步敏感性，但不是 J≠dP/dt 的唯一根因。 | n32/n42：J RMS .564%/.02 fs、2.18%/.04 fs；NRMSE仍约9% | n32 是代理实验，不是 occupied-only。 |
| C-007 | excluded | “吸收谱 full-band Löwdin 与 native 在机器精度重合，因此 Löwdin 对吸收谱无影响”。 | 所谓 Löwdin r6 实际 runtime 为 `slurm_125_abacus_std_para_f09748a`；并未使用 Löwdin binary | 原表和图只可视为近同算法复现；需重跑正确 A/B。 |
| C-008 | supported | Endpoint-S 与 native 在 MoS₂ 吸收谱 dt=.0048 fs 下近机器精度重合。 | J 最大相对差 `2.28e-11`；频谱 `6.01e-12` | 仅一个 dt，不能外推至强场 HHG。 |
| C-009 | provisional | occupied-only 是比 full-band Löwdin 更物理一致的方向，因为全带变换可混合占据/空带并改变 `CFC†`。 | 数学推导、代码与 smoke；Runs 47955/47995/48050 完成 | 缺与 legacy/Endpoint-S/full-band 的正式定量科学 A/B。 |
| C-010 | supported | 中点 H/S 只服务传播；端点状态的 Löwdin、电流、能带应使用端点 H/S/A。 | endpoint-H/S 设计、测试和版本 `da491848...` | 科学收益仍需 Runs 47955/47995 分析。 |
| C-011 | provisional | 当前证据不支持分布式 Löwdin 新代码存在逐步线性内存泄漏。 | 256 次 helper、ASan/LSan、短 RT RSS | 不是对所有规模的内存上界证明。 |
| C-012 | supported | MPI×OpenMP 最优布局依赖体系；并行布局不改变已测科学结果。 | AlP 最快32×2、MoS₂最快4×16；第30步电流差约1e-17 | 性能数字来自特定机器和规模。 |
| C-013 | hypothesis | HSE current2 的 cell_nearest 重映射后再乘 A 相位可能破坏规范一致性。 | 源码路径差异；patched full-run Jx–dPx/dt corr约.835、NRMSE约.506 | 尚无决定性源码 A/B；不可写成根因。 |
| C-014 | excluded | “初始零占据带必须作为独立轨道传播才能表示激发”。 | 固定占据封闭体系中激发表现在占据 TD 轨道的 Hilbert/AO 演化 | 金属/分数占据需活动空间阈值与缓冲带设计。 |
| C-015 | supported | `full_post_verified=0` 且 post 指标为 `nan` 表示该步未做完整复核，不表示发散。 | `td_lowdin_verify_freq` 实现及输出语义 | 仍须检查实际执行的 Löwdin与有限性保护。 |
| C-016 | supported | 在已测 MoS₂ 25 fs、四个 dt 输入下，occupied-only beta7 与 legacy/native 的电流和吸收谱在约 `1e-10` 相对量级内重合。 | Jobs 48278-48281 对 47722-47725；`legacy_vs_occ_only_metrics.tsv` | 只排除“occupied-only 单独改变该线性吸收谱”；不外推至强场或长时。 |
| C-017 | supported | WS₂ `1.00–1.50 V/Å` 三个正场轨迹不是可靠的微扰 shift-current 电导率基准。 | Jobs 48249-48251；自由截距与过原点拟合相差约70%，且截距显著 | 仅作强场诊断；最终值需低场 `±E`、零场和频率扫描。 |
| C-018 | supported | AlP 长时失败的直接机制是约30小时后、4×8 BLACS 最后一列 ranks 的匿名堆内存快速增长并耗尽节点；失败前 J 保持有界。 | Jobs 48234/48235/48274；cgroup、`/proc` 快照和长时电流 | 触发分配点仍未定位，不能直接归咎于某一算法调用。 |
| C-019 | supported | 简单“孤立 PZHEEVD 在约一千万次调用时泄漏”不是 AlP OOM 的充分解释。 | 真实演化 Lowdin metric、4×8、N=32/35 的 11M-call Job 48337 稳定 | rank-local workspace 仍是独立正确性缺陷；继续查 full `norm_psi/evolve_psi` 外层。 |
| C-020 | provisional | full-band/occupied-subspace 正交后，`J` 与 `dP/dt` 波形高度一致，但严格单位下仍有约5–7%幅值差，不能用统一拟合常数修正。 | AlP strict ratio `0.93269`；MoS₂ dt=.05/.08 约 `0.95`；corr≈.9999 | 需联合 k、dt、微分/积分和输出规范收敛，当前不改 current 单位。 |
| C-021 | provisional | 旧 MoS₂ native 四步长轨迹不处于可直接按名义二阶 Richardson 外推的清晰渐近区。 | 最细三点经验阶约1.14–1.19，粗三点非单调 | 旧族含 metric 时间层问题，只作负控；正式时间阶需 fresh same-version 平滑窗口。 |
| C-022 | supported-code | legacy LCAO restart 的8位文本 WFC/默认精度 TD metadata 与完整传播状态并不轨迹等价；双精度并行 checkpoint/read 路径已实现并通过短 smoke。 | branch `feature/tddft-dual-precision-restart`；Jobs 48360/48366/48367 | 长时 A/B 已完成并由 C-028 限定收益；完整传播状态仍未恢复。 |
| C-023 | provisional | WS₂ 2.80 eV 低场结果与 PyATB 仍有显著幅值差，零场背景不足以解释。 | Jobs 48283-48288；约108 vs PyATB约499 `µA·Å/V²` | 正场频率扫描已由 C-027闭合 locator；最终值仍缺匹配 `±E`、零场和基组边界。 |
| C-024 | supported | beta7 HSE/LibRI 的 endpoint density 输入和 HFX history 存在可复现的 sHG frame 缺陷：左右端点密度被用 `A_mid` 去相位，且 mixer 在统一 frame 前混合两端历史。 | 源码 ownership 审计；本地 HSE 2×2×1 三步长 A/B 差 `0.9908%/0.4878%/0.2448%`；toy mixing error 3.126% | 探索性 endpoint patch 仍未修 mixer history，不能作为生产修复；HFX 输出仍应折叠到 `A_mid`。 |
| C-025 | provisional | corrected generated-A 谱系的 MoS₂ 同场 `.05/.10/.20 fs` 本地 screen 在已测 25 fs 条件下呈近二阶差分缩放。 | Py RMS 差比 `4.00174`（p=`2.00063`）；Jy 比 `4.78051`（p=`2.25716`） | `.20 fs` 使用未推送探索性 binary，故不是正式时间阶验收；需 fresh、正式同版本和严格平滑窗口复验。 |
| C-026 | supported | HfO₂ Job 48419 的 erf 轨迹中，`F_y(E_y)` 全程近线性；原点约束全程拟合与零点到最后5步割线只差约 `0.11–0.22%`。 | `zstar_yy_initial_to_last5_secant.tsv`；48419 `COMPLETED 0:0` | 早期场仅 `1e-9–1e-6 V/Å`、平台 `ΔE→0`，局部导数病态；严格零场 Born 电荷仍需可分辨 `±E`。 |
| C-027 | provisional | WS₂ 正场频率扫描支持 2.80–2.84 eV 宽峰区，采样最大点为 2.80 eV。 | Jobs 48330–48334 `COMPLETED 0:0`；phase-balanced means；2.80 eV positive proxy `205.64 µA·Å/V²` | 保留为历史正场 locator；匹配负场后的晚期偶分量见 C-031，最终零场/幅值/步长边界未闭合。 |
| C-028 | supported | 在旧 generated-A 时间层版本内，提高 checkpoint 文本精度不是 AlP 主方向 restart 接缝或后期 Jx 毛刺的主因，但能把 Jy/Jz 对称性噪声降低约 2000 倍。 | Jobs 48368/48371/48372；Jx branch RMS `2.063e-14 au`；step 9202 公共接缝约 `-1.484e-8 au` | 版本 `439aaccc...` 早于 A 时间层修复；不排除共同 A 错层或未恢复完整传播状态。 |
| C-029 | supported | MoS₂ 在固定 `k=1.64637176 fs^-1`、`dt=.01 fs` 下，`1e3/2e3/4e3 V/m` 的 `Jy`、最终 `ΔPy` 和平台力在线性精度内随场强缩放。 | Jobs 48784–48788 `COMPLETED 0:0`；`response_summary.csv`；`Jy` 比 `1/2.000004/4.000004`，`ΔPy` 比 `1/2.000000/3.999874` | 投影 `N_exc` 的小场 excess 仅 `O(1e-13–1e-12)`，低于约 `7.7–7.9e-11` 的零场基线，不能由这些响应的线性性推出 excitation projection 已分辨。 |
| C-030 | supported | 使用相同 `c=1e-3` 的 Job 48790 不是历史 absorption-equivalent slow reference；shifted-erf 左截断必须与 `k`、幅值一起匹配。 | 离散 `dE/dt` 谱：本批 fast-small/48790 为 `0.002036/0.002432`；历史 `t0=7.5236 fs`、`c=5.64267e-7` reference 为 `0.984660/0.788612` | 48790 仍是可测的强响应投影样本，但不得验证或否定历史 PyATB 加权场推导。 |
| C-031 | provisional | WS₂ 2.80 eV、`.05 fs` 匹配正负场在两种过零相位各最后五个完整周期的偶电流为 `3.31118644e-7 au`，对应 `209.41 µA·Å/V²`。 | Jobs 48332/48422；`results/ws2_2p80_dt_and_pm_20260828/tables/summary.json`；相位起点半差 `2.48328e-9 au`；本轮函数级复现 | 是有限场有限窗估计，未扣匹配零场，也未证明 E²/步长收敛。前5 fs仅4个完整窗口给出42.29，不能当晚期平台。 |
| C-032 | supported | Job 48423 只覆盖5 fs，不是25 fs时间步控制。 | 远端 INPUT SHA `693dfd50...e039408`；`td_dt=.01`、`estep_per_md=500`、`md_nstep=1`、`td_tend=2500`；501 current行及本地末端5.00 fs | `.01/.05 fs` 短窗最大差 `1.7717323e-6 au`（参考峰值4.48%）、RMS `1.1058290e-6 au`；不能推断晚期DC步长收益。49028另行补25 fs。 |
| C-033 | supported | MoS₂ k12→k24加密没有消除J与dP/dt幅值差。 | 48338–48341原始J/log远端哈希匹配；4比例、12收敛项函数级复现；alpha=0.952638/0.948480/0.945407/0.943884 | 旧脚本500样本标签0.05–25 fs；统一物理初态时间轴及严格积分仍open，不据此断言k完全收敛或更改单位。 |
| C-034 | supported | HfO₂ c1e-4的截断稳定性不能认证J/P时间步收敛；.05/.10 fs曲线外推仍明显不一致。 | 48690/48691/48692；复现曲线外推alpha=0.79391276、积分比0.81033720、峰值归一残差RMS=11.4233% | 比值型标量外推不能替代曲线外推；历史c1e-4默认只限该扫描，不是全材料最优。 |
| C-035 | provisional | HfO₂ 48743–48746的同frame投影汇总仅支持未校准的小残差诊断，尚不支持真实激发数或严格上界。 | de6源码/binary/INPUT及原始J/P/力身份记录；汇总.01 fs约3.70–3.73e-12、.02 fs约1.03–1.22e-11；后处理5项合成测试通过 | 本轮未重算1521-k投影；仍缺匹配零场与E²缩放，不能用小残差或原始正交误差直接推出物理精度。 |
| C-036 | supported-source-only | 439aaccc的sHG cached-left路径只重折HR/SR，遗漏另在k层加入的TD EXX。 | 不可变源码cache/prepare/OperatorEXX调用链；b925a3b引入cache且为d862祖先 | 不说明旧科学结果误差量级；d742修复与db1 fallback需要独立科学验收。 |
| C-037 | supported | WS₂ 49028已取消，不是完整25 fs控制；49171调度COMPLETED但HSE初始化失败。 | 2026-09-03 11:28 sacct；49028电流2302行；49171 stdout明确Unrecognized exchange-correlation functional HSE | 49028的2299行是取消前快照，不是最终文件；警告不自动解释性能；scheduler退出0不代表科学有效。 |
| C-038 | provisional-exploratory | Si保守静态-sewing子群的8→5 k点现存14线程A/B，DMK与电流差在舍入量级。 | 本轮原始数组复算：DMK相对2.84848e-14；三分量最大差6.45567e-18/3.69679e-18/1.60208e-17；审计资产manifest | 测试树未提交；不是完整保场群，EDMK/力/Berry/HSE/MPI未验收。早期8→4群的失败仍有效，不能被后来的缩群结果抹除。 |
| C-039 | provisional | MoS₂现存coherence汇总中小场excess非单调且低于约7.7e-11零场基线，不能据此解释平台振荡。 | 现存coherence_summary/energy_ranges及三角门控汇总已哈希；9项后处理单元测试通过 | 本轮未从全部WFC重算；标量范数不提供独立相位证据；J分解需相同算符、frame和时间层的闭合。 |
| C-040 | supported-exploratory | MoS₂在固定 `k=.4575 fs^-1, dt=.1 fs`的本地匹配对中，`c=.01`相对`c=.001`显著放大平台振荡幅度，但平台均值变化仅约0.005–0.014%。 | `results/mos2_t1_t2_local_20260905/final_analysis/summary.json`；三例field spectra | 单一dt、短2 fs平台；不是收敛证明，也不是唯一跃迁归因。 |
| C-041 | provisional-engineering | 按不同观测量的平台振荡千分之一标度，当前支持的工程区间为 `1e-4 <= c <= 1e-3`；敏感S力与电流将下一个直接检验推向 `c=1e-4`。 | 同k两点对数外推：DeltaPy 1.44e-3、Mo Fy 1.14e-3、S1 1.20e-4、S2 2.94e-5、Jy 9.73e-5 | S/J阈值低于已测`c=.001`，只是外推；必须直接测`c=1e-4`。 |
| C-042 | supported-exploratory | 固定离子、单MPI的HfO₂ PBEsol保守静态子群已在同binary五步A/B中将电流、rho和分项/总力闭合到舍入误差。 | `results/hfo2_static_subgroup_force_20260906/comparison.json`；current max 6.84e-17 au，rho rel 3.68e-15，MD force max 2e-12 eV/A | 候选源树dirty且未推送；不覆盖HSE、多MPI、移动离子、Berry或完整时间依赖sewing。 |
| C-043 | supported-exploratory | 有界canonical monomial恢复在同binary HfO₂短程中将`restore_sgh_rotate` 41.76 s降至13.42 s，同时保持电流/rho舍入量级一致。 | binary `5365108e...e47f1f7c`；匹配full/reduced wall 636.89/398.93 s | 仅一次Debug、固定离子、单MPI短跑；不是稳定/通用加速比或发行验收。 |
| C-044 | supported-local | WS₂ SG15/user-W-2f轨道的本地cell-relax明确收敛，后续primitive PyATB 600×600×1精扫在2.76 eV给出 `sigma_yyy=25.73164 uA/V^2`。 | `STRU_FINAL.cif`；coarse/fine `shift_current.dat` SHA匹配 | PyATB数值是新基组候选定位，不是TD shift-current收敛结论；49451终态未能在本轮刷新。 |
| C-045 | supported-design | 系统RT测试矩阵现以“每个场扫为一个多平台任务”组织，二阶外推只在固定物理的 `h,h/2,h/4` 闭合且 `R->4`后给出。 | `results/test-matrix/测试矩阵_完善版.xlsx`；组会HTML及provenance | 是供审阅的方案，不授权新计算；非线性Born电荷若不可分辨应报上界/不可识别。 |
| C-046 | supported | 同frame全40空带分析显示小场 `N_exc-N_exc(0)` 只有`O(1e-13)`且非E²单调；`Tr(rho_vc rho_cv)`在整数占据幺正传播中近似与`N_exc`重复。 | `coherence_c40/analysis`；7项单元测试 | 不能把范数当独立相干证据；需计算规范不变的 `2 Re Tr(rho_vc O_cv)`。 |
| C-047 | provisional | WS₂ SG15/user-W-2f Job49451完成25 fs正场轨迹；末五周期phase-balanced正场估计为`174.35 uA Angstrom/V2`。 | 500场/电流样本；`current_snapshot_20260909/tables/summary.json` SHA `f15e5e9f...fb50` | 仅`+E`；缺匹配`-E`、零场、幅值和dt闭合，不能称最终shift conductivity。 |
| C-048 | supported-scoped | HSE common-frame k12/k16两条24.56 fs轨迹均有完整输出，但`Jx`、`Delta Px`及峰值`N_exc`差分别约`3.84e-3`、`4.73e-3`、`1.092e-3`，未满足逐观测量`1e-3` k收敛门槛。 | Jobs49497/49498；本地J/P/E/Nexc产物；Gram guard通过 | 不证明24x24收敛；小横向Jy波形对k敏感，物理归因仍需`±E`/零场。 |
| C-049 | supported-exploratory | MoS₂ exact-coordinate同host full/reduced 10 fs测试中，驱动`Jy`强闭合；弱`Jz`相对差由rounded坐标的`3.47e-3`改善到exact坐标的`9.10e-4`。 | Job49580及本地four-way summary；final rho rel `6.14e-11` | 跨host rounded/exact仍受编译器/runtime混杂；`Jx`为数值零，不定义相对指标；力仅MDSTEP0。 |
| C-050 | supported-exploratory | 显式环境门控的Route-A在KPAR=1、2/4 MPI下完成5-step current与离线DMK/DMR/rho层比较；默认多MPI仍fail-closed。 | LAYERS sidecars、full/full rank baseline、focused tests | DMR max-abs严格门仍open；不覆盖kpar>1、EDMK/力、Berry、HSE、移动离子或生产性能。 |
| C-051 | supported-exploratory | 可复用DMR workspace在同binary HfO₂ reduced A/B中把workspace阶段降约87.4%、restore_dmr降约19.4%，但总墙时只差`0.0038%`。 | same-source lifecycle A/B；binary `99cecf...d868`；最终candidate `192605...c739` | 只支持局部归因与数值不变；不构成材料级speedup，MoS₂ full/reduced DMR严格门仍未过。 |
| C-052 | supported-code | physical-time shifted-erf与observable cadence已在正式提交`e7deb90d...`中实现并推送核对；默认行为保持逐电子步输出。 | remote ref一致；WSL sampler/input tests；125 binary `2355e96c...86aee` | EXX科学结果尚需实际Run；`6459467`接口不接受旧`td_error_c`卡，旧step-t0必须迁移。 |
| C-053 | provisional-operational | 47原子HfAlO current-binary microbenchmark中32MPIx2OMP总时`735.79 s`，仅比64x1快约1.5%，据此选择32x2进入六例矩阵。 | 同输入三布局microbenchmark；错误direct-srun 64世界已排除 | 单次短基准，不是生产speedup证书；49721-26终态本轮无法刷新。 |
