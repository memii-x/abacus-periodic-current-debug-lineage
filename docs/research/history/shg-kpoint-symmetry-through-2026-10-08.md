# 历史保守子群阶段入口

下文原入口现已被独立完整子群阶段取代；保留9月的来源、负结果和版本，不按当前状态读取。

# sHG k 点对称性：当前阶段入口

更新时间：2026-09-03。当前范围是 **PBE+sHG、固定离子、保守空间幺正子群**。完整时间依赖 sewing 保留为理论与后续路线，按用户决定暂不继续实现/测试。

- [当前阶段实施方案（随源码维护）](../../../../abacus-periodic-current-debug-lineage/docs/advanced/input_files/rt-field-symmetry-implementation-plan.md)：v2 母稿的代码适配版，明确当前事实、修订项、验收门槛和待批准路线。
- [四份用户原件及来源校验](../../../../../archive/docs/shg-kpoint-symmetry/20260903-user-originals/README.md)：原样保存，不覆盖历史内容。
- [最新保守子群回归](../../../../../data/static-subgroup-performance/shg_static_subgroup_20260903/README.md)：Si 8→5 k 点，密度/当前 DMR、rho、G=0 电子数和 11 点电流均通过舍入量级门槛；EDMK/力仍被检查拦住，三轮共同阶段计时只显示小规模收益。
- [历史矩阵诊断](../../../../../analysis/shg-symmetry-current-validation-20260902/finite_a_matrix_forensic.md)：只用于追溯，不将早期根因猜测当作最终结论。
- [sHG/HG 与 HSE frame 背景](../../../../../studies/hse-current/README.md)：来自另一源码基线，引用其物理约定时仍需核对当前分支接口。

代码状态：本地 `feature/rt-field-symmetry-response-pbe` 当前 HEAD 为本地 commit
`747e9d26e4a3768180dc8b9a0ddb24c883d4f25e`，最终恢复优化仍是其上的三文件未提交
修改；未推送，不是正式科学版本。较早的 `c7606336...` 基线和各冻结二进制仍按各自
结果目录的 SHA-256 区分，不能互换归因。

用户已接受当前 MoS2 电流结果作为阶段性工程验收，优先级转为性能：[三步优化方案](../../../../abacus-periodic-current-debug-lineage/docs/advanced/input_files/rt-field-symmetry-performance-plan.md)：缓冲本征值输出 → 缓存静态 sewing 数据与减少分配 → 短 MoS2 优化前后 full/reduced 回归及计时。现有 DMR/rho 严格误差数据保留。EDMK/力、多 MPI、HSE、运动离子和完整保场群仍作为后续独立工作。

2026-09-09 的当前候选已在同一二进制上完成 1 步和 5 步 WFC forensic 旁路：恢复波函数经生产 `cal_dm_psi()`、`cal_DMR_td()`、rho/current 及 sHG overlap-force kernel 的同端点比较均达到浮点量级；旁路仍只限单 MPI，不改变默认消费者。[5 步 WFC 基准](../../../../../data/mos2_nonorthogonal_static_symmetry/mos2_nonorthogonal_static_symmetry_wfc_baseline_747_5/README.md) 和 [多 MPI 实施方案](../../../../abacus-periodic-current-debug-lineage/docs/advanced/input_files/rt-field-symmetry-mpi-plan.md) 已归档。下一步先按方案做 2-rank 守门/参考路径设计，未通过前不解除单 MPI 保护。

## 三步优化的四组短对照

[当前可审查基线](../../../../abacus-periodic-current-debug-lineage/docs/advanced/input_files/rt-field-symmetry-review-baseline.md)：按功能、性能、测试、历史诊断和文档分层；保留已测 C++，未暂存/提交/推送。候选文件哈希清单可独立检查漂移。

[性能与电流报告](../../../../../data/static-subgroup-performance/shg_static_subgroup_perf_20260903/README.md)：同一 MoS2 12x12x1、120 步/12 fs、OMP14，四组均已输出 121 个电流点。公共 runner：full `511.06→360.86 s`（减少29.39%），reduced `427.77→345.26 s`（减少19.29%）。缓冲优化后 full/reduced 的差仅 `15.60 s`（4.32%）；逐 k 传播为 `34.60/19.81 s`，不能将文件输出节省归为传播算法收益。静态缓存未单独消融，暂不能量化其独立收益。

优化后 full/reduced 原始电流最大差 xyz 为 `(1.336e-16, 1.705e-14, 3.881e-11)` a.u.，场文件完全相同；误差仍处于此前接受的工程范围，不是位级相等。两次 reduced 都在传播完成后触发既有 EDMK/力保护。该记录仅是一次本地探索性性能对照，源码未提交/推送，不能泛化到 HSE、多MPI、所有物理量或其他机器。

[最终构建与测试记录](../../../../../data/static-subgroup-performance/shg_static_subgroup_perf_20260903/verification.md)：主程序构建成功，三个聚焦 CTest 目标共19个用例通过。冻结计时程序与最终重编译程序分别记录 SHA，不把已有运行结果归给新程序。三步性能工作已完成，未新增正式科学版本。

## HfO2 PBEsol 短段并发探测（2026-09-04完成）

[10步计时报告](../../../../../data/static-subgroup-performance/hfo2_static_subgroup_perf_20260903/pbesol_pair/README.md)：按用户新授权，各单MPI/OMP7并发；13×13×9，1521→819点，2个保守操作；dt=.08fs，原物理场不变，只到0.8fs。初始SCF迭代累计 full/reduced 为470.20/330.07s；10步传播迭代累计214.60/198.25s，平均21.46/19.825s，均值减少7.62%，但中位数16.55/18.425s的方向相反。共享资源及不同终止时刻造成不可忽略的竞争变化，不能作为稳定加速比。

程序timer：runner785.94/664.68s、逐k传播67.00/41.97s、DMR61.30/98.74s；reduced矩阵恢复61.48s。嵌套timer不相加，当前恢复成本仍显著。两条均11电流点，场字节一致；reduced最后触发既有力保护。未做完整响应/力验收。原卡PBE误启动已按用户纠正终止且排除；这里只比较PBEsol，不与历史正式作业的不同输出/并行配置直接比速度。

## HfO2 恢复热点优化（2026-09-06完成）

[最终五步报告](../../../../../data/static-subgroup-performance/hfo2_static_subgroup_perf_20260905/reduced_canonical_monomial_omp14_5step/README.md)：
同一 PBEsol 13x13x9、固定离子、单 MPI、OMP14/BLAS1 Debug 条件下，先删除电流输出前
重复的 DMR 构建，再用带严格结构/范数门的 canonical monomial 恢复。
`restore_sgh_rotate` 从 `41.76 s/23` 降至 `13.42 s/23`（减少67.86%）；
`cal_DMR_td` 从29次降至23次。HfO2 电流和rho差异不超过 `1.063e-17`、`9.523e-17`，
同冻结程序的 Si DMK/DMR/rho/电子数/电流门也全部通过。

[矩阵结构诊断](../../../../../data/static-subgroup-performance/hfo2_static_subgroup_perf_20260905/canonical_structure_diagnostic/summary.json)
覆盖全部702个非恒等 sewing 矩阵：每个矩阵把542个最大仅 `4.899e-16` 的数值尾巴
在四重门通过后规整，700个数值非零变为158个一行一列置换项。真实 `1e-10` 混合项
专项测试会回退 exact grouped sparse。因此这不是对所有小数统一清零，也不保证任意
非-monomial 对称操作加速。

最终候选 SHA-256 为
`5365108E2915B567576BFF15C6EBE65DC551A3C11E2DCB2208D46285E47F1F7C`；三个聚焦
CTest目标共24个用例通过，主程序构建和源码指纹已记录。runner减少14.01%和墙钟减少
13.30%仅作单轮局部观测；不扩展为 HSE、多 MPI、EDMK/力、运动离子或完整 sewing 结论。

## HfO2 同一候选程序 full-BZ 对照（2026-09-06完成）

[full/reduced 对照报告](../../../../../data/static-subgroup-performance/hfo2_static_subgroup_perf_20260905/full_vs_reduced_canonical/README.md)：同一冻结候选程序、PBEsol、13×13×9、固定离子、单 MPI/OMP14、BLAS1、5 步顺序运行；full 为 1521 个 k 点并关闭对称性，reduced 为 819 个代表点并打开保守子群。runner 为 `577.28/374.65 s`，reduced 相对 full 减少 `35.10%`；墙钟为 `636.89/398.93 s`，减少 `37.36%`。full 侧额外完成既有 force 路径约 `37.02 s`，reduced 侧在既有 EDMK/force guard 处退出，故墙钟值需按此不对称解释；扣除该 full-only 时间的诊断值仍约减少 `33.50%`。

两侧场文件、KPT、STRU 和二进制完全一致；均完成 5 步并写出 6 个 current 点。full/reduced current 最大绝对差 xyz 为 `(6.60e−17, 9.55e−18, 1.70e−17)` a.u.，rho 相对 Frobenius 差 `4.07e−15`。这是单轮顺序 Debug 证据，不升级为稳定或通用 speedup，也不覆盖 reduced EDMK/力、HSE、MPI、运动离子和完整 time-dependent sewing。
