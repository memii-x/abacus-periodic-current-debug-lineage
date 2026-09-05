# PBE 保守子群三步性能优化方案

日期：2026-09-03。用户批准按以下三步实施，指定实现模型 Luna / max；子代理接口提供 priority 服务档位，无独立 fast 参数。

## 目标与基线

当前 MoS2 电流 full/reduced 结果按用户决定作为阶段性工程验收基准。保存现有 DMR/rho 差异和严格比较器结果，但不要求先收紧 SCF 才开展性能优化。

源码基线：`feature/rt-field-symmetry-response-pbe`，`c7606336cbac84f9ab50c2f25efea797dfa4a2dd` 加现存未提交修改。已运行基线程序 SHA-256：`90C1022FEFBD441C101BAF7D757AF9133893BCB636C05F53E6BA1A59523DCDDE`。本轮为本地探索性修改、编译和回归，不自动 commit/push，不打开 HSE、完整时间依赖 sewing、多 MPI 或 EDMK/力开发。

MoS2 12x12x1 现存 profile：runner full/reduced 631.88/523.57 s；write_eig_file 186.52/100.64 s；evolve_k 43.43/22.95 s。嵌套 timer 不相加；完整 wall 因 reduced 在传播后触发既有 EDMK/力保护，不能用来宣称完整 MD 加速比。

## 第一步：缓冲本征值输出

- 修改 `source/source_io/module_energy/write_eig_occ.cpp` 中本征值文件的逐行 flush；保留逐步输出、append/truncate、文本格式、数值精度、能带异常检查和 MPI 写入顺序。
- 使用普通换行和既有 close/必要边界 flush；不改警告日志的即时性，不新增 INPUT 开关，不删除输出内容。
- 聚焦验证：固定输入矩阵的完整文本、append/truncate 行为及已有 IO 单测。重点证明结果字节语义不变，避免只检查关键字符串。

## 第二步：缓存静态 sewing 数据并减少分配

- 在 symmetry service 初始化后缓存普通 AO sewing 矩阵 M0、星尺寸及适用的静态映射；缓存归本 service 实例所有，重新 initialize（包括禁用路径）必须清空。
- 初版缓存 M0 后继续使用现有 `D_A^dagger M0 D_A` 相位公式，不因为保守子群近似筛选而省略现有有限场计算。随时间变化的 A 不作为永久静态数据缓存。
- 非默认 shifted-k forensic 路径继续按原公式计算，不能误命中普通 M0 缓存。
- 同一次恢复中复用旋转临时工作区，避免每个星成员重新分配；在不改变所有权和生命周期的前提下减少显式冗余拷贝。暂不重构 DensityMatrix/DMR 容器生命周期。
- 验证重复恢复、不同 A、重新初始化和关闭路径；保持星权重（含代表点除星尺寸）、spin 布局、矩阵方向、当前阶段限制和传播求解函数。
- 增加少量分阶段 timer，区分初始化、恢复准备及矩阵旋转；timer 不改变科学状态。

## 第三步：短 MoS2 回归与性能归因

- 冻结基线二进制，在新目录创建 baseline/optimized × full/reduced 四个运行；旧结果不覆盖。
- 复用同一 MoS2 STRU/赝势/轨道资源，12x12x1 Gamma 网格，PBE，sHG，固定离子，单 MPI，14 OpenMP 线程，BLAS 1 线程。
- 同一物理场：F=0.016 V/Angstrom、k=0.5 fs^-1、c=1e-4；dt=0.1 fs；120 传播步（12 fs）到达平台段。仅 suffix、运行程序和对称性开关构成比较差异；SCF 阈值仍为 1e-7。
- 四组计时均关闭 forensic，保持相同输出开关；串行运行防止竞争。一次对照先完成，只有具体噪声/矛盾影响结论时再重复短轮次。编译和运行合计资源不超过14核。
- 比较 optimized full 与 baseline full、optimized reduced 与 baseline reduced、optimized full 与 optimized reduced 的同索引 current、场与能量。优化回归依据已有工程误差包络，不改已有严格比较器或伪造 pass。比较失败时先定位，不自动放宽容差。
- 分别报告 write_eig_file、runner、evolve_k、updateHk、dm2rho、恢复计时；给出原始值和变化百分比，不把输出节约写成传播算法加速。
- 保留 baseline/final 二进制 SHA-256、INPUT/KPT/STRU 哈希、环境、退出码、结果目录和脚本。reduced 传播完成后的既有 EDMK/力保护单独列明。

## 完成条件

两项局部实现经聚焦检查通过；四组短对照完成；电流回归与输出格式未发生非预期变化；性能报告能区分输出收益、传播收益和恢复开销。若缓存节省很小，如实报告，不借此扩展完整 sewing 或 HSE。

## 实施与实测记录（2026-09-03，本地探索性）

- 本征值输出的逐行 `std::endl` 改为普通换行，仍由既有文件关闭和 MPI 顺序边界完成刷新。保留文本精度、追加/覆盖模式、逐步输出和能带异常检查，无新 INPUT 参数。
- 复用 `Symmetry_rotation::cal_Ms()` 已有普通 M0，缓存最终星映射和星尺寸。每次恢复重新形成当前 A 的 AO 相位，保留 forensic shifted-k 分支；同次恢复复用 GEMM 临时矩阵。
- 增加实例级静态数据 reset，清空 M0、角动量旋转及底层原子返回晶格、逆操作、BvK 映射。关闭路径也执行清理。不改变 DensityMatrix/DMR 的生命周期和现有完整 DMK 副本所有权。
- 四组 MoS2 短对照均已完成 121 个电流点；optimized 两组使用同一程序 SHA-256 `478B5B1239BE557C04F1EF4C7F2614B2899A1165810CFFBF1EFE428E4C552FE4`。reduced 之后触发原有 EDMK/力保护，未解除。

|公共阶段（秒）|基线 full|基线 reduced|优化 full|优化 reduced|
|---|---:|---:|---:|---:|
|runner|511.06|427.77|360.86|345.26|
|逐 k 传播|35.17|19.41|34.60|19.81|
|势更新|109.95|107.82|107.85|104.10|
|dm2rho|36.11|36.17|36.08|36.77|
|静态子群矩阵恢复|未单独记录|未单独记录|不适用|8.79|

输出缓冲后，本征值输出 timer 低于总时间 1% 的显示门槛，不是零耗时。full 减少29.39%、reduced 减少19.29%，主要是输出收益；优化后 reduced 比 full 仅减少4.32%。矩阵恢复8.79秒包含当前 A 的 sewing 准备及旋转，不能当作纯 GEMM 时间。没有 IO-only/cache-only 消融，不能给出缓存独立加速值。

优化后 full/reduced 原始电流最大差 xyz 为 `(1.335857e-16, 1.705338e-14, 3.880816e-11)` a.u.；与优化前差异处于同一工程误差范围。场文件字节一致，势能轨迹差均小于 `9.4e-11 Ry`。这是本轮已接受工程范围的回归结果，不是严格 DMK/DMR/rho 门槛通过或一般材料/HSE 正确性的证明。

完整运行身份、INPUT/KPT/STRU/资源哈希、原始数据、四组图和逐阶段计时保存在项目外层 `results/shg_static_subgroup_perf_20260903/`；可重现脚本在 `submissions/shg_static_subgroup_perf_20260903/`，大型文件不进入源码仓库。当前工作树未提交、未推送；本轮未执行任何远端科学提交。

### 最终构建与聚焦测试

2026-09-03 23:28，沿用 Debug 配置以14核完成主程序最终构建；field、write_eig_occ、RI symmetry rotation 三个 CTest 目标全部通过，共19个用例。新增三个恢复缓存用例验证双 AO 中心下不同 A、重复恢复、双 spin 与星尺寸归一化、forensic 绕过及关闭路径清理；没有将其扩展解释为运动离子或更换结构后 active 重初始化的集成验收。

最终重编译程序 SHA-256 为 `8CCF1B3689ACF3060570C6AA11DA47D5B5998F3850BCA389E65A5ACA2C9225A1`，与冻结计时程序分开记录；没有用这个新程序重跑四组计算。完整命令、测试范围和身份说明见项目外层 `results/shg_static_subgroup_perf_20260903/verification.md`。本轮三步工作已收尾，仍未 commit/push。
