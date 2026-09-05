# PBE+sHG k 点对称性：当前代码适配实施方案

日期：2026-09-03。状态：设计与实施顺序文档，不是完整公式已验证声明，也不授权自动启动后续计算或重构。

核对基线：本地分支 `feature/rt-field-symmetry-response-pbe`，HEAD `c7606336cbac84f9ab50c2f25efea797dfa4a2dd` 加当前未提交修改。源码仓库 `git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`。未在本轮推送或核对远端；不能仅凭 HEAD 重建当前测试二进制。

本方案改编自用户 v2 母稿《sHG 时间依赖 sewing 完整推导与 k 点对称性高性能实施方案》，SHA-256 `3C9B3367604E61DA455F1E82A0720C41F72924296B7931106597B3C2FE72995D`。原件与另外三份交接保存在外围研究项目 `archive/docs/shg-kpoint-symmetry/20260903-user-originals/`，本文件不改写原件。

## 1. 当前边界与版本事实

继续复用现有 TD runner、SCF 迭代、传播函数和电流算符；不是另建一套 TD 程序。当前只取满足以下条件的保守子群：

$$
R_g\mathbf E=\mathbf E,\qquad
\mathbf E\cdot(\boldsymbol\tau_{g(i)}-\boldsymbol\tau_i)=0\quad\forall i.
$$

坐标均应在同一笛卡尔表示下。第二条是当前 AO 中心表示中 sewing 对场轨迹不随时间变化的充分条件，不是完整物理对称群的定义，也不是说被排除的操作必定不是真对称。固定场方向、初始 A 与该方向相容是本阶段假设。

当前约束：PBE、`td_stype=2`、`nspin=1` 验证基线、无 SOC、单笛卡尔场方向、规则 MP 网格、`calculation=md` 且 `md_nstep=1`、`kpar=1`、单 MPI 进程、LibRI 构建。`nspin=2` 虽通过输入检查，但未纳入本阶段已验证集合。OpenMP 多线程不被单 MPI 条件禁止。

以下暂不实施：完整时间依赖 sewing、时间反演、翻转单条场轨迹的操作、运动离子、Berry、`out_current=2`、HSE、六轨迹 SCF 复用工作流。EDMK/力是独立后续分支，不能去掉检查当作接通。

最近 Si 回归使用二进制 SHA-256 `D648E0D55D178BDEB304EAEC8BAA621B435B626BC98432F1E3F403057B00417F`：保场操作 8→保守操作 4，k 点 8→5，首个非零场 DMK 最大差 `1.028578089836947e-14`，11 点电流最大差 `7.008043697641414e-18`。后续诊断构建在同一输入上补齐了密度/当前 DMR、rho 和 G=0 电子数逐层比较，均在舍入量级通过；三轮共同阶段 profile 只观察到约 3.6% 的 `runner` 中位数下降。这不是多材料、多 MPI 或完整流程验收；reduced 仍在末尾力计算前因 EDMK 缺失退出。

## 2. 实际代码链与责任边界

所有下列路径相对于本源码仓库根目录；函数名是导航锚点。

| 层 | 当前源码位置与责任 | 本阶段处理 |
| --- | --- | --- |
| 输入 | `source/source_io/module_parameter/read_input_item_tddft.cpp` 的 `td_field_symmetry` | 保留现有开关和限制，不添 P1/P2 用户开关 |
| 晶体操作与筛选 | `source/source_esolver/esolver_fp.cpp`；`source/source_cell/module_symmetry/field_symmetry.*` | 复用 `ucell.symm.analy_sys` 的空间群，筛选保场及静态 AO 中心操作，不另写空间群识别器 |
| k 星映射 | `source/source_lcao/module_rt/td_kpoint_symmetry.cpp` 的 `initialize` | 在最终代表点确定后重建并检查 `ibz_index/kstar_operation/kstars` |
| AO 旋转 | `source/source_lcao/module_ri/module_exx_symmetry/symmetry_rotation.cpp` | 复用 `contruct_2d_rot_mat_ao`、原子映射、return lattice、轨道旋转块 |
| 传播 | `source/source_esolver/esolver_ks_lcao_tddft.cpp` 的 `hamilt2rho_single` → `Evolve_elec::solve_psi`；`source/source_lcao/module_rt/evolve_psi.cpp` | 只是 k 集合变小；继续共用传播器、占据选择和正交化 |
| 密度恢复 | 同一 esolver 的 `weight_dm_rho` → `TD_KPointSymmetry::restore_dmr`（`td_kpoint_symmetry.h`） | `cal_dm_psi` 生成代表 DMK；恢复完整 DMK、构造临时 full_dm、调用原 `cal_DMR_td`、复制 DMR |
| 密度反馈 | `LCAO_domain::dm2rho` | 使用恢复后的 DMR，进入原势构建/自洽循环 |
| 电流 | `source/source_io/module_current/td_current_io.cpp` 的 `write_current` | 读取 `DMK_full`，自行分配 complex DMR 并按 current 邻居布局 `init_DMR(ra,&ucell)`，再次 `cal_DMR_td`，最后复用原电流收缩 |

```text
完整 k / 代表 k
       ↓ 同一 solve_psi / CN 等原传播器
       ψ → cal_dm_psi → 当前 k 集合的 DMK
                            ↓ 开关打开时 restore_dmr
                          DMK_full
                          ├→ full_dm → DMR → rho → 原 SCF 反馈
                          └→ write_current 内 tmp_dm → complex DMR → J
```

注意：电流现在不是直接消费 density 分支的那份 DMR。两者可能有不同实/复数类型、邻居块集合及生命周期；不能未经核对就共享指针。`after_scf` 中还会刷新恢复快照，避免消费混合前或过期数据。

## 3. v2 母稿到代码的公式翻译

### 3.1 区分三个矩阵与数组布局

母稿的 $\mathcal M$ 是 full→rep basis-action，$B=\mathcal M^{-1}$ 是 rep→full coefficient restoration。当前代码 `M` 不能直接当作母稿同名矩阵。

在当前实球谐轨道、映射方向和数组解释下，用代码约定表示为：

$$
M_{\rm code}=\mathcal M^*,\qquad B=M_{\rm code}^{T}.
$$

这里依赖空间操作在完整同种原子轨道壳层上形成幺正 AO 旋转表示；不是说 NAO overlap 为单位阵。后续改变轨道布局或分布式存储时，必须重新校验该对应。

令物理 coefficient density 为 $P=CfC^\dagger$，本恢复调用所用转置密度视图为 $D=P^T$。不要把这句话扩展成全仓库所有 `DMK` 指针都使用同一内存布局：必须连同 row/column-major 与 ScaLAPACK descriptor 一起说明。

当前恢复公式是：

$$
D_f=M_{\rm code}^\dagger D_r M_{\rm code},\qquad
S_f=M_{\rm code}^{T}S_rM_{\rm code}^{*}.
$$

密度转置视图与物理 overlap 的左右变换不相同。此前把 overlap 填入 $M^\dagger S M$ 导致的失败，不能再拿来支持把 `k+A` 改成 `k-A`。

母稿第 9.1 节复用字母 D 有歧义：在一般复基组中应写

$$
n(\mathbf r)=\sum_{\mu\nu}P_{\mu\nu}\phi_\mu(\mathbf r)\phi_\nu^*(\mathbf r)
=\sum_{\mu\nu}D_{\mu\nu}\phi_\mu^*(\mathbf r)\phi_\nu(\mathbf r).
$$

两式都不是只取 AO 对角元。不能一边定义 $D=P^T$，一边不交换基函数共轭位置。

### 3.2 权重是公式的一部分

当前代表 DMK 已包含代表 k 的占据权重。等权规则 MP 网格中代表权重汇总了整个星；代码 `rotate_density_with_sewing` 和 identity 分支都会除以 `star_size`：

$$
D_f^{\rm weighted}=\frac{1}{m_r}M_f^\dagger D_r^{\rm weighted}M_f.
$$

因此 v2 P1 中“代表成员直接返回原 DMK”不能原样采用：即使选中的是代表点自身，也要还原单个 full-k 的权重。DFT 自旋权重与星归一化也不能重复乘。当前拒绝任意权重 KPT；未来需显式 $w_f/w_r$ 合同，而不是一概除星大小。

### 3.3 sHG 相位、坐标与时间层

定义 $D_A=\operatorname{diag}(e^{i\mathbf A\cdot\boldsymbol\tau_\mu})$。母稿 basis-action 相位在代码共轭表示中对应：

$$
\widetilde M(A)=D_A^\dagger M_0(k_r)D_A
=e^{-i\mathbf A\cdot\mathbf t_g}M_0(k_r+A).
$$

统一标量相位在两侧 DMK 恢复和 overlap 合同中抵消；不能把它误认成 DMK 失败的充分根因。原子相关 return-lattice/Bloch 相位仍不可删除。

保守子群中 $D_A^\dagger M_0D_A=M_0$（相容轨迹下）；这一点为未来缓存静态旋转提供机会，不表示应删除原 `cal_DMR_td` 的 Fourier 场相位。

| 对象 | 当前时间层 / 坐标合同 |
| --- | --- |
| 传播 folding | `TD_info::cart_At` 与 `get_phase_hybrid()`，当前传播中点表示 |
| 已传播端点 DMK 恢复 | `cart_At_end` |
| 密度和电流 DMR folding | `get_phase_hybrid_end()` 与 `cart_At_end` 配对 |
| 筛选输入 | 分数坐标 `atoms[it].taud[ia]` 经 `latvec` 转笛卡尔；`get_tau()` 已为笛卡尔缩放坐标，不能再当分数坐标乘晶格 |
| 与 `kvec_d` 相加的 A | 由物理 Cartesian A 按晶格、`lat0`、$2\pi$ 转换；不直接相加，不重复做 Ry 换算 |

equal-time DMK 恢复不需要显式 $\dot B$。但连续对称关系并不保证当前离散 CN、端点归一化和 SCF 反馈严格对称；完整群必须另做离散动力学验收。母稿中的物理 H 与代码传播矩阵也不能混称：当前 shared HR 含 `TD_pot_hybrid` 的连接相关项；普通 $M^TSM^*$ 检查不能直接替代生成元含时间导数项的检查。本阶段不继续这条完整 sewing 调查。

## 4. 对 v2 工程建议的采用与修订

| 母稿建议 | 当前适配决定 |
| --- | --- |
| Route D 作 correctness reference | 采用，但当前已有 materialized full-DMK 路径，不能重复从零实现 |
| Debug 也先 blockwise | 不作为前置条件；现有两次 dense GEMM 保留作基准，再独立验收 block 版本，避免同时换算法和参考 |
| full-DMK 仅短暂 debug 对象 | 当前实际上保存在 `dm.DMK_full`，还被复制至临时 full_dm 和 current tmp_dm；这是待优化事实，不是已经实现 |
| P1 lazy provider 下游改动小 | 当前 `cal_DMR_td` 从 DensityMatrix 内部取 DMK，并无现成 provider API；须提炼访问边界，不能只改 `restore_dmr` |
| P2 直接生成 DMR | 作为 correctness/profile 之后的候选主线；需分别支持 density 和 current 所需块与实/复类型 |
| P1→P2→P3 必须全部经过 | 改为选择性演进；P1 是可选迁移方案，P3 仅在 P2 profiling 后决定 |
| HSE 可原样接同一 DMR | 改为未来需单独核对 source/target frame、LibRI 布局、EXX 历史与缓存；不能直接复用 PBE current DMR 当 Fock 输入 |
| Debug 保持现有 MPI 布局 | 当前明确单 MPI，不存在已支持的多 MPI 布局可保留；先设计 AO 块 owner/通信合同，再放开限制 |
| theory 基本闭合 | 仅视作带前提的候选推导；当前数值结论限定保守子群，不自动扩展完整群 |

## 5. 当前阶段的可执行顺序

以下是后续实施清单；S0 的单样例逐层门和 S1 的共同阶段 profile 已在 2026-09-03 完成，剩余扩展仍需用户授权，重大实现选择仍先确认。

### S0：固定参考并补齐保守子群 correctness

1. 保留 `td_field_symmetry` 开/关 A/B，同 binary、结构、场、时间步、占据与 SCF 精度，仅 k 表示不同；显式关闭完整 sewing 诊断环境。
2. 在零场、首个有限 A、后续至少两个端点导出 DMK。记录实际物理时间和 A，不仅写容易混淆的 step1/step2。
3. DMK 通过后，按 `(spin,iat_i,iat_j,R,mu,nu)` 对齐比较 density DMR；再独立比较 current complex DMR，不能把不同邻居集合的线性数组直接相减。
4. 对齐同一迭代/输出阶段的 rho 与积分电子数；有限 A 下可另检查匹配 overlap 的 $\operatorname{Tr}(PS)$、Hermiticity 和权重和。
5. 电流按相同物理时间逐分量比较，不拟合缩放，不平移对齐。增加非正交晶胞、不同场方向、较大 k 网格和短多步回归；先小规模，不启动大扫描。
6. 几何筛选补充 identity、复合/逆闭合及容差测试；若数值筛选不闭合，应明确报错或有记录地回退到更小合法子群，不能悄悄扩大操作集。

门槛：现有 Si 阈值保持 DMK max abs < 1e-11、relative Frobenius < 1e-10、current 每分量 max abs < 1e-12。DMR/rho 采用建议起始双门槛 abs 1e-11 与 relative 1e-10；电子数差建议 < 1e-10 e。2026-09-03 的单样例结果为：密度 DMR `1.709743457922741e-14 / 3.352172420785574e-14`，当前 DMR `1.5987245978513566e-14 / 3.321818031997041e-14`，rho `4.5649933024460743e-17 / 4.024880223135576e-15`，G=0 电子数差 `9.204512152471978e-16 e`，均通过。阈值须记录单位/归一化，并随矩阵规模和 full/full 数值基线审查；近零分量以绝对误差为主，不为通过而放宽。

若失败，只定位首个失配层；不同时修改恢复、Fourier、current、传播器。保守子群的静态 sewing 与 complete-group 的 time-dependent sewing 测试分开。

### S1：建立可比较 profile

先不从 k 点比例宣称加速。三轮交替、关闭诊断、单 MPI/单线程的中位数为：`runner` 6.64→6.40 s（−3.6%，full 范围 6.59–6.68、reduced 6.39–6.49），`solve_psi` 1.77→1.73 s（−2.3%），`updateHk` 2.19→2.18 s（−0.5%），`dm2rho` 1.39→1.41 s（+1.4%）。整墙钟 10.87→9.61 s 仍包含不相等的末尾力工作，不能作端到端加速比；共同阶段区间有重叠，只能作为当前小体系 profile 证据。

复用已有 `ModuleBase::timer`，补分层计时：代表 DMK 构造、旋转恢复、full_dm 分配/复制、density DMR、current DMR、rho grid、current contraction、共享 HR 构建；另计分配次数、缓存命中和内存峰值。现有嵌套 timer 不可相加成总 wall time，打印表未显示的项也不能按零耗时处理。

比较相同电子阶段边界，在 EDMK 未闭合时只报到最后电子/电流端点的区间，不伪造 reduced 正常退出。关闭矩阵 dump、固定线程与环境、交替重复至少三次并报告中位数及范围；记录 SCF/TD 迭代次数。先测正常内存输出路径，再评估更大 AO/k 的瓶颈。

### S2：保守子群的低风险优化候选

在 S0/S1 通过且用户批准后，优先在现有 `TD_KPointSymmetry` 内：

- 缓存静态 M/星大小/映射，避免每次 `restore_sgh_ordered` 重新构造局部 cache；缓存只依赖固定结构、k 网格、轨道布局与场方向，失效条件显式列出。
- 复用 scratch/full_dm 的结构和容量，减少 `restored → DMK_full → full_dm → current tmp_dm` 拷贝。结果仍完整 materialize，暂不更改 DMR 定义。
- 有明确 DMK revision、time-layer、布局合同后才能减少重复恢复；不能直接删掉 `after_scf` 刷新。
- 原子置换＋同 l/zeta 小旋转块替代 dense GEMM，须与保留的 dense reference 逐块比较；不得构造一般 dense inverse。m 顺序遵循现有 `rotmat_Slm_` 与 AO 顺序，不能用普通球谐排序猜测。

候选接口采用显式输入的静态 plan、端点上下文和调用者拥有的 scratch；不增加隐藏全局工作流状态。这是接口设计原则，不是假定当前已经存在这些类。

## 6. correctness 后的路线选择，不立即实施

| 路线 | 优点 | 当前真实代价 | 采用条件 |
| --- | --- | --- | --- |
| 保留 Route D 并缓存/复用 | 改动局部，完整矩阵可检查 | full-DMK 内存及 full Fourier 仍在 | 推荐当前工程起点 |
| P1 按需 DMK/block provider | 降低常驻内存，便于保留参考 | 要改 `cal_DMR_td` 访问边界与 current 数据入口；反复访问可能重复旋转 | profile 表明常驻内存/复制是瓶颈时选；不是必经阶段 |
| P2 symmetry-aware DMR | 可避免完整 full-DMK，面向所需 DMR | 需新收缩边界、两类 DMR 消费者适配和通信设计 | S0 逐层验收完成后推荐长期候选；先与 Route D 等价 |

P2 应复用既有相位定义，把 `weighted DMK`、full-k 顺序、邻居块集合、输出实/复类型与清零/累加规则写成接口合同。小系统保留可选择的 Route D 测试参考，不先强制删除 `DMK_full`；只有所有消费者都迁移后才能让其只在诊断中存在。

P3 fused sparse kernel 仅当 P2 中 block 旋转/访存确是瓶颈再做。P4 observable-direct 属于独立算符优化，不纳入当前计划。完整 sewing 的放开与 P1/P2 性能路径是两条独立轴：不能为了获得更多 k 简化顺带放开完整群。

## 7. MPI 与其他扩展的独立门槛

单 MPI 限制位于 `TD_KPointSymmetry::initialize`，不是仅测试脚本限制。`kpar=1` 仍可能对应多个 AO 分布式 ranks；两者不能混为一谈。

多 MPI 先选定 `kpar=1` 下的 AO block ownership、跨 rank 置换数据获取、ScaLAPACK 本地/全局索引、DMR 分布及归约责任。不能把删除 `NPROC!=1` 检查作为支持多进程，也不能假设只需把当前 full-DMK allgather 一次就足够。小规模 gather 只能作为有内存上限的测试参考；生产通信策略单独评审。验收单进程与 2/4 ranks 的矩阵、电流、无重复权重，再讨论 k pools 与负载均衡。

EDMK/力需要确认所用矩阵是物理能量密度还是含连接项的传播对象，并核对端点 frame；不因存在 `restore_edmk` 模板便宣称混合规范力已闭合。HSE 同样另做 source/target frame 和缓存验证，不列为此阶段默认交付。

## 8. 交付、回滚和已知缺口

每一阶段提交候选前报告：变更范围、对应源码与输入哈希、验收矩阵、首个失败层、资源配置、相同结束条件的计时。正式流程仍为修改/测试 → 经授权 commit/push 并核对远端 SHA → clean 源码构建及 binary hash → 经授权计算及 INPUT hash；探索性结果不替代该流程。

回滚优先使用 `td_field_symmetry=false` 的既有全 k 路径；保留不改写的源码基线与输入，不用 destructive git 操作清除用户修改。优化层不能改变开关关闭时的物理行为。

当前下一步：S0/S1 的 Si 单样例门已通过；下一步是审查是否保留环境门控的 DMR 诊断输出，并在获授权后扩展非正交晶胞、场方向和更大网格。完整 sewing predictor 诊断代码及离线分析脚本仍处于暂停状态；本文件没有解除该暂停，也没有批准新的生产路径。
