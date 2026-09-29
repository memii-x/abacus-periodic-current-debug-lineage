# 可复用知识

历史链接修复：原文来自账本 `58b82b2185a9abd99af99d64c4950c5e393fad2e` 的同名入口；迁移后相对链接已调整。当前入口见 [CURRENT](../CURRENT.md) 与 [KNOWLEDGE](../KNOWLEDGE.md)，本页仅作历史检索。

## 2026-09-17审计增量

- sHG中点理论必须先声明矩阵空间：ordinary-frame密度`P`、协变`Gamma=SPS`与系数空间`PS`不可互换；固定离子、固定交换核时Fock对密度线性，但完整HSE Hamiltonian的半局域XC使两种中点构造一般仅同阶、不严格相等。
- `td_projection_snapshots.dat`的存在不等于已经输出`N_exc(t)`；49283和49899--49903只给projection参考矩阵、场/时间元数据与`eig_occ`，科学激发曲线必须由定义明确的离线后处理生成。
- y场MoS2的两个晶格方向Berry量相消得到的小`Px`会放大k点和打印精度误差；在Cartesian Berry未闭合前，不能用该重建量否定raw横向current。
- scheduler `COMPLETED 0:0`之后还要核ABACUS结束标记和预期产物计数；本轮P1的9个完成case通过生命周期/计数门，但尚未通过任何响应科学门。
- 兼容junction/hardlink是历史引用视图，不是第二份canonical原始数据；清理必须从migration receipt和引用审计出发，不能递归删除compatibility roots。

## 2026-09-14审计增量

- `J=dP/dt`必须同时看波形相关、最小二乘幅值、最大残差/峰值和积分闭合；TZDP在k12修正了旧基组约5%的幅值问题，但k24仍保留约0.78%的全曲线幅值差，不能只凭一项指标宣称精确一致。
- Berry性能归因要把overlap/prepare、两次GEMM、LU、det/pivot和Allreduce分开；当前样本中prepare占主导，外层k-string并行仍受共享BLACS/communicator和数值reduction顺序约束。
- 诊断代码“差异很小”不等于无扰动；先测baseline-baseline和diagnostic-diagnostic的运行重复性，再定义跨binary门槛。
- HfAlO弱场正场轨迹的大振荡主要包含共享零场背景；零场相减是必要控制，但平台残差、`+/-E`和三步长仍决定能否提取BEC。
- 用后续平台数据选出的1 fs局部窗不能倒推“最初1 fs即可预测”；严格冻结前缀、未见窗评分和输出分辨率是短窗校准的最小验收。

## 2026-09-07审计增量

- 场尾参数不得只用极化标定：DeltaP、Mo/S力与电流必须分别归一。平台均值近零的Jy用“平台peak-to-peak/全窗max|J|”，不除以平台均值。
- `1e-4 <= c <= 1e-3`是MoS₂当前支持的工程工作区间，不是收敛证书；S力/J的`c~1e-4`只是低于已测点的外推。
- 保守static-sewing子群的力兼容路径是代表DMK -> 恢复/按star权重分裂的full-BZ DMK -> 既有`cal_foverlap_rt`；不为sHG另造EDMK/EDMR，也不用完整晶体群`forceSymmetry`投影有限场力。
- 对称性性能数字必须绑定binary与具体短程A/B；dirty源树上的Debug一次时序不升级为发行或通用speedup。
- 系统响应矩阵把场扫作为多平台单任务；只有固定连续场/初态/窗口的`h,h/2,h/4`闭合支持二阶外推，否则报不可识别或上界。
- `td_field_symmetry`的`DMK_full`/DMR workspace优化只作用于从代表k恢复full-BZ的opt-in路径；普通`td_field_symmetry=false`全BZ传播不走该缓存，不能用此优化解释通用HSE耗时。
- `out_current=2`选择Hamiltonian/commutator current路径，并不等于使用HSE泛函；PBE/PBEsol也会支付其full-HR/rR/velocity构建成本。`out_current=1`是另一种velocity-operator路径。
- physical-time observable sampler把正间隔按最近正电子步stride取整，dense window覆盖regular stride；restart cadence仍由`out_freq_td`管理。非有限输入必须拒绝。
- 对很小或严格为零的横向分量，逐观测量相对误差必须配合绝对差与非零scale；不能用`Jx=0`的相对指标制造通过或失败。

## 2026-09-03增量入口

- [统一审计](../audits/2026-09-03-unified-project-memory-audit.md)逐条分类185个delta条目；不重复8月31日已处理历史。缺transcript或未验证的测试树继续保留队列。
- [场、frame与验收学习笔记](../../learning/rt-field-frame-and-validation-boundaries.md)覆盖动态Berry、stage谱、条件Richardson、HSE三对象和静态sewing边界；非启动必读全文。
- 共享四对话入口在项目根`studies/rt-tddft-dialogue-knowledge/README.md`；48轮、41主题和10个来源哈希检查通过。D19相对百分比推得的阶数与另报数字不同，保持AUDIT_GAPS-22开放。
- HSE `47393/47394`是容纳手工8×8案例的allocation ID，不是冻结8×8案例独立Job身份；其正式Job后来取消。取模板应使用`results/hse_k0808_full/patched`的冻结INPUT/STRU/KPT。
- 49171的`sacct COMPLETED 0:0`只表示包装脚本结束；程序报不识别HSE。加载libxc模块不等于编译打开USE_LIBXC。49283的runtime文件名仍含旧短SHA，源码身份以注册db1及binary哈希为准。
- 49028取消前2299行快照与最终2302行文件不同；二者都不满25 fs，不得对外宣称完整步长验收。
- 对称性源码工作树有用户未提交改动；缩群14线程数据通过不表示远端c760本身通过，也不表示完整保场群/力/Berry通过。
- 小场WSL扫k曾误绘z分量，必须使用y分量更正；历史dt=.01点使用de6、其余stable链且force cadence不同，不能合并成严格同源Richardson组。
- 旧场amp换算与新开发分支amp=平台F分开；优化只用G_h^S、FOH仅诊断；冻结场追加步长只做advisory谱核查。

## 基础操作知识

- Review packet 只表示拟议配置；只有获得真实 scheduler Job ID 才创建 Run；最终完成状态以 Run registry 中 scheduler history 为准。
- `nan` 必须结合语义字段解释。对抽样 Löwdin 验证，`full_post_verified=0` 时 `nan` 是“未计算”。
- 近基态 ramp、线性吸收谱和强场 HHG 对传播缺陷的敏感性不同，不能跨 observable 直接外推。
- 降低 SCF 阈值只减小同一电子步内的非线性残差，不能消除时间积分截断、时间层错误或正交流形漂移。
- 中点传播与端点 observable 是两个问题：前者需要中点 H/S/A，后者需要与 `C_(n+1)` 同层的端点 H/S/A。
- 固定整数占据时，电子激发不要求把初始零占据带当作独立传播轨道；金属或分数占据体系需显式活动空间政策。
- k 点并行与每个 k 点内部带矩阵并行是两层结构；分布式 Löwdin优化后者，不取消 k-pool。
- `nbands=32` 是减少求解带数的代理，不等价于“完整表示、只传播占据活动列”。
- 运行名、分析脚本标签和真实 executable/runtime 可能不一致；科学结论必须核对 Run registry 或 provenance。
- `SessionEnd` 只登记待审计会话，不自动合并科学账本；项目配置必须指向固定研究账本 worktree，不能依赖会被切换科学分支的共享源码目录。
- 延迟 OOM 要区分“节点最终 MaxRSS”与“全程慢泄漏”。本次 AlP 是约29小时后少数 BLACS ranks 的匿名堆突增；短时稳定和最终节点级 MaxRSS 可以同时成立。
- isolated eigensolver replay 只能排除它实际覆盖的矩阵序列、调用数和外层状态。调用计数必须包含每电子步的 SCF/传播迭代数与 k 点数。
- 检查 `J=dP/dt` 时必须使用固定物理单位换算；least-squares scale 只能比较波形，不能冒充绝对单位验证。
- restart 精度误差与关场事件是不同问题：即时小 jump 优先查序列化，随后强高频优先查 finite-field hard switch，必须用 same-field 与 hard/smooth switch 分离。
- symmetric Löwdin 与 Cholesky repair 在等占据子空间只差右酉规范；不等占据时直接替换会改变密度，必须 occupation-aware 分块。
- TDDFT INPUT preflight 必须显式核对物理场时长与 `td_tend*td_dt`；分析突然关场的数据时，平滑时间阶窗口必须严格停在 event 之前。
- sHG/HSE 的输入 density frame 与输出 operator frame 是两次不同变换：每份左/右端点密度必须先按自己的 `A_left/A_end` 回到 ordinary `P0`，mixer history 也只能在共同 frame 中保留；用于中点传播的 Fock 再按 `A_mid` 折叠。
- hard event 需要区分同一事件点的左右极限。单一 `H_q` cache 会把有限跳变等效涂抹成宽度一个 `dt` 的线性过渡，并引入约 `DeltaE*dt/2` 的一次性面积误差；事件前分析必须严格用 `t<t_cut`。
- 从 `ΔF/ΔE` 提取 Born 电荷时，极端近零场和平台区都会因 `ΔE` 过小而放大力噪声；高 `R²` 不能弥补不可分辨的信号，优先用可分辨 `±E` 中心差分和零点到平台割线交叉核对。
- beta7 `td_ttype=3` Heaviside 在 `q<t0` 为 amp、到 `t0` 关断；短 DC 标定若要运行窗内保持恒场，关断点必须放到窗外，且硬启动后的首点不宜直接进入平台导数估计。
- RT Studio 的 `anchor_time_fs` 是自动场排程约束：它与 `first_alpha_low` 一起反解首个 `td_error_t0`，自身不写入 ABACUS INPUT，也不改变 `k` 决定的上升宽度。
- corrected-erf 的理想全线 `|FT(dE/dt)|/amp` 为 Gaussian；有限因果窗在高能端可出现由起点非零导数造成的谱底，不能把该 floor 解释为材料带宽。
- 远端分支 tip 可以继续前进；正式运行身份必须锁定完整 commit。2026-08-25 核验时 `integration/beta7-insulator-stable-20260813` 已从运行基线 `d862dd866...` 前进到其直接子提交 `8c887b6f6...`。
- shifted-erf 的有限因果窗由左截断 `c`（等价地由物理 `t0`）共同定义；只匹配平台幅值和 `k` 仍可能产生完全不同的 `dE/dt` 高频泄漏。吸收/激发权重对照必须同时匹配幅值、`k`、`t0/c`、采样步长和时间窗。
- 小场电流、Berry 极化与力呈线性，不等价于离线 excitation projection 已达到可分辨信噪比；必须把场致 excess 与 duration-matched 零场 leakage 比较。
- 文件迁移的逐路径/大小一致只能证明复制完整，不能生成 Git 身份。无顶层 `.git` 的快照必须作为 working artifacts，不能由目录名或内部短 SHA 推断正式源码谱系。

## 可复用资产

- 统一电场定义与适用边界：[学习笔记](../../learning/field-metrics-and-run-horizon.md)；草案当前位置为项目根下 `studies/field-design/README.md`，旧根文件名已失效。
- `c` 是未截断sigmoid左尾；`q1=E(h)/F` 是首步增量比；`F*q1/h` 是首区间平均绝对斜率，不是瞬时初始导数。区间误差需独立报告max/MSE/RMS。
- FOH导数谱的增量求和已经完成区间积分；不能再乘h。区分理想全线、实际有限因果窗、FOH和打印舍入，也区分复谱差与幅值差。
- `I2`是谱平方积分，取平方根才是L2范数；`W2/W3`已包含实际场幅平方。参考子空间投影泄漏不自动等于不可逆激发；两步长不能自证Richardson阶数。
- `td_tend` 的场时序与实际传播总步数必须分别验证；da491的 `md_nstep=1,estep_per_md=500` 有500电子步，不服从未经版本限定的 `estep_per_md*(md_nstep-1)` 公式。
- 文件规则以当前根AGENTS为准：新Markdown优先美元分隔符，不强制改写历史公式；当前主题留studies，历史说明留archive/docs，计算资产保留内部相对结构。阅读器/全局文件关联配置不是科学provenance。
- 2026-08-31用户确认导入任务归属已修复，对应delta以user-confirmed关闭；本轮未独立验证UI。三个无transcript marker按用户明确要求放弃，不能写成已找回或审计通过。

## 2026-08-31 历史补审入口

- `audits/2026-08-31-history-followup-audit.md`及其manifest覆盖三个导入任务136条去重final；保持已分类会话与开放科学缺口分离。
- MoS₂ k20/k24已有分析，不能再次当“尚未下载”。预测器后期`all_dt_scalar_metrics.csv`采用`(step-1)*dt`，不混用早期积分口径。
- HfO₂历史c1e-4截断独立性不代表J/P时间步收敛；曲线先外推后取比，不能以标量比值的好拟合替代。
- 125旧stable目录的source当前是探索性c94d250...，保留的stable binary仍为96373b...；读取目录名或当前HEAD不能重建旧作业编译身份。
- 目录清理前保护未核实远端覆盖的Git对象、bundle、原始输出和活动路径依赖；目录名称带tmp/cache不构成删除依据。MoS₂ k20/k24原始数据现位于 `results/mos2_k_convergence/k20201` 和 `k24241`。

- `analysis/analyze_mos2_bigdt_25fs_sixway.py`
- `analysis/fit_mos2_plateau_dielectric_sixway.py`
- `analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py`
- `results/hhg_alp_20260801/`
- `results/alp_single_n32_fixedocc_analysis_20260802/`
- `worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/`
- `analysis/mos2_occ_only_absorption_20260811/`
- `analysis/alp_k101010_current_polarization_20260812/`
- `analysis/rt_tddft_error_research_20260813/`
- `analysis/rt_tddft_time_discretization_20260813/`
- `analysis/alp_full_norm_replay_20260812/`
- `analysis/rt_tddft_time_discretization_20260813/shg_same_time_frame_audit.md`
- `analysis/mos2_beta7_dt010_dt020_25fs_20260813/`
- `analysis/force_born_20260815/live/`
- `analysis/alp_dual_restart_precision_20260815/`
- `results/ws2_frequency_scan_r2_20260815/`
- `analysis/mos2-projection-validation-20260824/`
- `submissions/mos2_projection_validation_20260824/`

## 2026-09-21统一审计增量

- Job 51895 的可信结果链必须把远端 `RUN_IDENTITY.txt` 与本地 `REPORT.md/metrics.json/Nexc provenance` 一起保存；source、binary、INPUT、KPT、STRU和投影定义缺一不可。615个current点和400个k点投影通过后，也只能支持固定离子、同身份、同帧诊断。
- 场幅线性检查要同时比较原始J、P和F以及除以场幅后的曲线；J峰值接近十倍不代表P在有限窗内严格十倍，采样、场尾和积分残差要独立保留。
- 赝势或轨道对照中，近零横向分量不使用病态相对误差；初始单原子力异常要与 `Total drift` 分开记录，因为相反原子力可以在净漂移中抵消。
- 准静态补偿的组件测试、短材料控制和生产ABACUS验收是三层证据。`converged && algorithm_accepted`的保存门、dirty source和短窗四帧不能被叙述成生产精度或收敛阶。
- system RT 的调度终态、原始输出完整性、派生图集和逐观测量科学门必须分别登记；缺本地原始目录的完成任务不能被图集或`sacct`补成可分析结果。
- 统一审计中的外部pending/SessionEnd marker只有在对应原文已进入inbox、canonical状态已更新、远端账本完整SHA核对后才可清理；锁定transcript、缺失transcript和Berry临时证据按fail-closed保留。

## 2026-09-21 半程传播镜像候选门

- 对 normalized shifted-erf，物理中心附近的场满足 `E(t0+tau)+E(t0-tau)≈F`，其导数是左右偶对称。若响应仍处于可逆线性包络，候选恢复规则是 `P(t0+tau)+P(t0-tau)≈2P(t0)`、`F(t0+tau)+F(t0-tau)≈2F(t0)`、`J(t0+tau)≈J(t0-tau)`。
- 用户指出 HfO₂ 电流结果有问题，因此该材料、GaP、铌酸锂不进入本轮正例。对不需零场相减的完整单场轨迹，MoS₂ x/y、AlP x/y/z、NaCl x 的场残差不超过`0.031% RMS`，J左右对称 RMS `0.709--2.335%`，P中心对称 RMS `0.591--2.119%`，同向逐原子力最大 RMS `0.062%`；MoS₂ z 因场向 P 数值为零而剔除。
- `corr(Delta P, integral J dt)` 为`0.999970--1.000000`只能说明时间形状一致，镜像方案仍应同时保留 raw-J 点wise误差、积分/平滑包络和绝对幅值门，不能只用相关系数。
- 该验证复用 `TF-SYSTEMATIC-RT-P1` 和 `TF-RT-LIFECYCLE-PROVENANCE`；在同输入留出验证、`t0`采样对齐、步长/场尾控制和实际半窗截断完成前，不把镜像作为生产默认或时间减半证书。

## 2026-09-24 字段选参与离网格中心

- shifted-erf builder 用 $k_{warm}=E_g/[2\hbar\sqrt{\ln(1/\eta)}]$ 生成搜索 warm start；随后重新扫描 $k,c$，只保留所有指定步长均满足 $\Lambda_h\le\eta$ 的候选，并按总传播步数等目标选择。因此改变 `eta` 会同时改变搜索范围和可行域，最终 $k$ 不是对固定曲线作简单水平平移。以当前实现和同一带隙/步长定义为准，不把 `eta` 当作无激发或传播收敛保证。详见[稳定学习笔记](../../learning/2026-09-24-field-selection-and-mirror-interpolation.md)。
- 若镜像中心 $t_0$ 不在离散时间网格，需先在精确 $t_0$ 插值，再在全部反射时刻 $2t_0-t$ 插值；用最近网格样本替代中心会引入一格偏移并污染镜像残差。该处理仍只解决离散重构对齐，不证明实际截断半窗与完整传播等价。
- Berry order-3 必须把相位与 $\log|\det|$ 分别验收，并按方向、link、k 网格和直接参考收敛性报告；单方向相位改善不能升级成完整 link 或物理 P/J 精度结论。

## 2026-09-28 统一审计学习

- 非正交广义本征问题中，H+αS整体平移本征能并保持本征向量；H+αI一般不等价。局部kernel测试不验证材料补偿，见[标量平移学习](../../learning/2026-09-28-nonorthogonal-scalar-shift.md)。
- `td_error_amp=0.016`以`V/Å`解释；先用匹配field-zero分离共同波动，再讨论dt差值。HfO₂两步长的横向ΔPz近似按h²缩放，但两次SCF独立且仅两个dt，见[单位与步长学习](../../learning/2026-09-28-field-units-and-timestep-diagnostics.md)。
- RT整步SCF收敛不能自动证明传播ψ、DMK/DMR/ρ、实际使用的H/S和history属于同一接受帧；诊断必须记录时间层、接受索引与密度/Hamiltonian来源，见[接受态边界](../../learning/2026-09-28-rt-accepted-state-boundary.md)。
- `sbatch --chdir`选择case目录后，作业脚本的`cd "$SLURM_SUBMIT_DIR"`会覆盖该选择；运行验收需检查实际INPUT哈希与case目录，不能仅信scheduler名称或提交卡片。LiNbO₃批次53727–53730的纠正见AG-52。
