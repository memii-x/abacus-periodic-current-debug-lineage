# 固定 sewing frame、离散网格与 SCF 闭合

这是工程证据的读法。当前完整子群正文随隔离源码的 `rt_complete_field_subgroup.md` 维护；中央记录只保留条件和入口，原报告不另复制。

## 完整子群与有限时间传播

空间操作须保持整段电场方向，并保留允许的分数平移。非对称操作的 k 路由、Bloch cocycle、AO 顺序和系数 sewing 必须一起验证。连续算符协变不保证独立 CN 离散传播严格协变；早期模型有局部 $O(h^3)$ 差异。完整与约化参考须采用同一个 fixed sewing frame、共同 $A_{prop}$ 及 arrival $A_{state}$、历史/当前不同的电场连接，再将物理 WFC 提供给 DMR/current/Berry/force。完整群 planner 单独扩大不能代替这条调用链。

当前分支有两占据带、非交换操作、1/2/4 MPI、空块、逆序 BLACS 和消费者工程证据；不能把单 Gamma smoke、单项核或 exact-occupation Berry 短测推广到一般材料、smearing、HSE、长时或生产精度。源码与运行入口见 [版本谱系](../research/VERSION_LINEAGE.md)、[本次审计](../research/audits/2026-10-12-unified-project-memory-audit.md)。

## 实际网格和观测量

行向量分数网格满足 $N^{-1}RN$ 为整数矩阵、$(x_0R+t-x_0)N$ 为整数向量；这里 $N=\operatorname{diag}(n_x,n_y,n_z)$。按实际初始化后的 LCAO 网格和实际保场子群核查，不能只看 cutoff 或基本 PW_Basis 中间估计。node-scale 诊断还报 $|\Delta b_j|+\sum_i(n_i-1)|\Delta A_{ij}|$，而几何 compatible 仍不证明 Gint 积分或物理收敛。

Si 100 Ry 自动 $45^3$ 与显式 $48^3$ 的零场配对支持离散协变机制；短有限场的同网格 symmetry error 与 full45/full48 的 grid error 分开。J、P、力的量级不能彼此推断；初始 P 偏置、初始扣除后的 Delta-P 和长期漂移也不同。固定 sewing 路径的 force caller 传空 symmetry，不做最后晶体力平均，但 logged net force 在统一移除前，MD_dump 在移除后；不要用后者认证原始净力。正文及复现脚本：项目根 `analysis/full-field-subgroup/si-observable-grid45-48-20261011.md` 和 `analyze_observable_grid_20261011.py`。本审计已只读复算两组原始数组，共六项配对；缺匹配长零场及 dt 收敛，不给长期结论。

## 因果曲率和未混合 H 残差

新的三份 accepted H/S owner、独立 current trial、folding/root/physical-generator/L2/X adapter 与 nullable midpoint 接口是探索性工程链。旧 runtime 的单份 RealSpaceHSHistory 不自动变成这条导数队列。启动、真实时间单位、spin/k/布局、噪声预算与收敛证据须分别满足；强行跳过低阶启动不能证明整段四阶。

连续迭代的已组装 H 差分不能当成未混合输出密度残差。若目标 map 是 $\Phi(H)$，真正待测量的是 $r=\|H-\Phi(H)\|$；只有独立证明收缩常数 $q<1$ 才能使用 $\|H-H_*\|\le r/(1-q)$。混合 $H_{n+1}=H_n+\beta(\Phi(H_n)-H_n)$ 使差分变成 $\beta r$；原始密度的 drho 也不是 H 范数。`hamilt2rho` 后的 mixing、potential update 和 operator cache 意味着 `iter_finish` 后 `updateHk` 不等价于独立构造 $H[\rho_{out}^{unmixed}]$。下一门是独立所有权的 potential/H/spin cache shadow evaluation，再证明误差界；目前没有生产补偿 caller 或 Hartree/XC/EXX 响应认证。

源文档入口：项目根 `worktrees/develop-compensation-coupled-20261009/docs/advanced/input_files/rt-accepted-curvature-history-development.md`。历史 29+1-skip native 与每 rank 29 non-death MPI 日志可读；MPI death-test hang、较早 missing-finalize 和最新 dirty Hartree probe 均不算成功运行。AG-49/54 保持原旧树科学边界。

## 原子对称性和正号路径系数

LiNbO3 的 $F_{even}=[F(+E)+F(-E)]/2-F(0)$、$b_{eff}=F_{even}/E^2$ 保留每原子；Li 配对平均不是被认证系数，半差是对称性残差而非统计误差。氧的横向偶次力可由位点对称性允许，odd 横向含线性 off-diagonal Born，不能直接叫三阶。入口为项目根 `analysis/linbo3-li-even-force-20261009/`。

AlP/AlAs 正号 yz 路径用 $F_x=\kappa E_yE_z$；对称 ordered tensor 约定下 $b_{xyz}=\kappa/2$。各自初始力扣除不替代匹配零场/四符号投影。FCC 平移等价阴离子出现稳定偏差时，不能删除 outlier 或以物种平均认证原子收敛；AlAs 部分轨迹仍非平台。复用项目根 `analysis/alp-alas-cross-force-coefficients-20261009/analyze.py`、`plot_raw_fx.py` 和 `translation_spread.json`，不重复建分析 pipeline。
