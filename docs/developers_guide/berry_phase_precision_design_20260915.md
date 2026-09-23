# Berry LCAO 精度阶段：link 矩阵设计与实施门槛

日期：2026-09-15  
源码工作树：worktrees/berry-phase-diagnostics-phase2  
当前状态：**真实 AO 的代表性 s/p/d 两中心参考门和固定波函数 determinant 机械门已通过；二阶位置矩仍是 opt-in 探索路径，物理精度门和生产默认切换仍待验收**

## 1. 当前公式和误差来源

当前 LCAO 路径对每一条 $k$ link 使用已有的 overlap 和位置一阶矩。按照源码中
dk 为约化倒空间坐标、ucell.tpiba 提供单位因子的写法，可以把单个 $R$ 项写成

$$
M^R_{\mu\nu}
=
e^{i 2\pi k_R\cdot R}
e^{-i 2\pi\Delta k\cdot\tau_\mu}
e^{i A_{\rm end}\cdot R a_0}
\left[
S^R_{\mu\nu}
-i\,q_i T^{R,{\rm rel}}_{\mu\nu,i}
\right]
+O(|\Delta k|^2),
$$

其中

$$
S^R_{\mu\nu}=\langle\phi_{\mu 0}|\phi_{\nu R}\rangle,
\qquad
T^{R,{\rm rel}}_{\mu\nu,i}
=\langle\phi_{\mu 0}|(r_i-\tau_{\mu,i})|\phi_{\nu R}\rangle,
$$

这里 $q$ 表示源码中 `dk * ucell.tpiba` 的笛卡尔波矢因子。对 Berry 的
`unkOverlap_lcao::cal_orb_overlap`，`psi_r_psi` 直接保存
$T^{R,{\rm rel}}$；`prepare_midmatrix_pblas` 再用
$e^{-i2\pi\Delta k\cdot\tau_\mu}$ 处理行原子中心。`cal_r_overlap_R::get_psi_r_psi`
属于另一条电流/矩阵输出路径，它才把 $\tau_\mu S^R$ 加回绝对坐标。二阶缓存
应沿用 Berry 路径的相对坐标定义，不能把该绝对中心项再加进来。

对指数的 Taylor 展开给出下一项

$$
-\frac12\sum_{ij}\Delta k_{{\rm cart},i}
\Delta k_{{\rm cart},j} Q^{R,{\rm rel}}_{\mu\nu,ij},
\qquad
Q^{R,{\rm rel}}_{\mu\nu,ij}
=\langle\phi_{\mu 0}|(r_i-\tau_{\mu,i})(r_j-\tau_{\mu,j})|\phi_{\nu R}\rangle.
$$

因此二阶 bracket 应写成

$$
S^R-iq_iT^{R,{\rm rel}}_i
-\frac12q_iq_jQ^{R,{\rm rel}}_{ij},
$$

外部的行原子中心相位保持原式不变。

所以二阶 link 的目标误差是 $O(|\Delta k|^3)$，但它只有在 $Q$ 的单位、原点和
辅助轨道归一化都经过独立验证后才有意义。

精度需要分开看四件事：

1. berry_output_precision 只影响输出格式，不改变 link 或 LU 的内部数值；
2. overlap/位置矩的两中心数值积分和截断；
3. 有限 $\Delta k$ 的一阶展开；
4. occupied 子空间、$k$ 网格和时间步的物理收敛。

## 2. 源码能力核查

现有 Center2_Orb::Orb21 是三因子两中心积分类，当前通过 $L=1$ 辅助对象
orb_r 生成 psi_r_psi。Orb22 实际计算的是两边各两个轨道的四因子积
分，不是 $\langle\phi|r_i r_j|\phi\rangle$，不能直接当作二阶位置矩缓存。
当前树中没有现成的 rr overlap 或直接
$\langle\phi|e^{-i\Delta k\cdot r}|\phi\rangle$ 路径。

这意味着“只把 psi_r_psi 的类型改成更高精度”不能完成目标。二阶方案需要
新增辅助角动量通道和笛卡尔组合，直接指数方案则需要独立的径向/角向积分或
等价的 Fourier-Bessel 实现。

## 3. 本机 $k$ 网格筛查

使用同一探索性诊断二进制
a3e4a356ded7ac4751d885ea778e5d7c36f905f5a4003c73cea782532f68e297、两原子 Si
输入、固定离子、1 MPI × 8 OMP，仅改变 $k$ 网格。下表是第 11 个时间采样的
代表量；$P_1$ 是输出的 Berry 标量（C/m$^2$），$J_z$ 来自 current_tot.txt：

| 网格 | 有效 strings/link（每方向） | $P_1$ | $J_z$ |
|---|---:|---:|---:|
| $2\times2\times2$ | 4/8 | 1.555147631123428 | $1.011141369159934\times10^{-5}$ |
| $3\times3\times3$ | 9/27 | 1.555148325819739 | $1.038877747198275\times10^{-5}$ |
| $4\times4\times4$ | 16/64 | 1.555188840297450 | $1.092658679647951\times10^{-5}$ |

Berry diagnostics 在三个网格上均报告有效 strings/links、lu_info_max=0 和
有限 determinant。这个实验**不是**一阶 link 截断的独立误差；网格改变了
采样点、波函数和布里渊区求积，因而只能作为精度筛查和后续参考输入选择。

源码外的独立高斯两中心 fixture 位于
`tools/berry_phase_diagnostics/link_taylor_reference.py`。它直接计算
$\langle\phi_a|e^{-i q\cdot r}|\phi_b\rangle$，并与一阶、二阶展开及整体原点
平移相位进行比较；现已由 `test_tools.py` 的 7 个本机工具测试自动调用。代表性
非轴向输入 $q=(0.07,-0.05,0.03)$ 给出一阶/二阶误差

$$
3.5511941659\times 10^{-3},\qquad
1.5635056832\times 10^{-4},
$$

将 $q$ 减半后的误差比为 $3.9981$ 和 $7.9971$，原点平移残差为
$1.4\times10^{-17}$；把行中心平移到同一非零位置后，绝对指数积分与
“行中心相位 × 相对积分”的分解残差也是 $1.4\times10^{-17}$。这只验证
Taylor 阶数、符号、原点变换和相对坐标分解，不替代真实 ABACUS 两中心积分。

## 4. 候选路线

### 路线 A：二阶位置矩（推荐先做）

为每个已有 $(\mu,\nu,R)$ 保存对称的六个 $Q_{ij}$，在 prepare 中使用

$$
S-i\,q_iT_i-\frac12q_iq_jQ_{ij},
\qquad q=\Delta k_{\rm cart}.
$$

实现上可沿用 Orb21 的两中心框架，但必须显式构造 $r^2Y_{00}$、$r^2Y_{2m}$
通道，再按当前 Ylm 归一化组合成 $x^2,y^2,z^2,xy,xz,yz$。标量 $r^2$ 和无
迹二阶通道的径向因子不同，不能只复制当前 orb_r。这条路线的优点是局部矩可
在结构重建时一次计算、prepare 仍可按 local element 做 OpenMP；风险是辅助
轨道单位、原点平移、$R=0$ 特例和 Hermiticity 都必须逐项关门。

### 路线 B：直接指数矩阵元

直接计算

$$
\langle\phi_{\mu0}|e^{-i q\cdot r}|\phi_{\nu R}\rangle
$$

可消除有限阶截断，适合作为小体系参考甚至最终路线。它需要新的角向展开和
径向积分，或把现有 Fourier-Bessel 表扩展到任意 $q$；实现、缓存和单位风险都
高于路线 A，初期不宜与速度优化同时合并。

### 路线 C：半步/中点 link

把一条 link 拆成两条半步 link，可以降低局部 Taylor 误差而不新增 $Q$，但会
增加波函数 link、determinant 和通信次数，且中间 $k$ 态必须实际可用。它更像
求积策略，不能替代独立的指数参考，也不符合长时演化的速度目标。

### 路线 D：只加密 $k$ 网格或做外推

它改进的是布里渊区求积，不能证明当前有限 $\Delta k$ 的 AO link 已经精确；长时
传播成本随 link 数上升，暂不作为代码层主线。

## 5. 建议的精度阶段顺序

### P0：冻结速度版并建立参考身份

保留当前局部元素/相位缓存和 ABACUS_BERRY_PREPARE_LEGACY 回退开关。记录
源码工作树、编译选项、二进制 SHA-256 及输入哈希；速度版没有被解释成精度版。

### P1：先做独立 link 参考（Gaussian 门和 s-s 真实 AO 门已通过）

在源码外建立小型 s/p 基组 fixture，固定同一组 $S,T$ 和原子中心，计算：

1. 现有一阶式；
2. 二阶式的候选 $Q$；
3. 独立数值积分的指数矩阵元。

先检查单个 AO 对和单个 $R$，再检查复矩阵的 determinant 相位。必须覆盖
$R=0$、非零 $R$、三个方向、非零 $A_{\rm end}$ 和最后闭合 link。当前源码外
Gaussian/复矩阵 fixture 已覆盖这些方向、非零端点相位和闭合链，确认 Taylor
阶数、符号、原点变换和 determinant 相位的缩放关系。它仍不替代真实 ABACUS
两中心积分。当前 diagnostics-only 探针在 PbTiO$_3$ 输入上覆盖了 Pb
$(L,N,m)=(0,0,0)$ 对的 $R=0$、三个非零方向和一个非轴向位移；用独立球坐标
积分（线性插值，不复用 ABACUS spline）得到 s-s 的
$|\Delta S|\le 1.7\times10^{-6}$、$|\Delta Q|_{\max}\le 2.7\times10^{-5}$；
同一 Pb 表的选定 p-s、d-s 通道分别得到
$|\Delta S|\le1.5\times10^{-7},|\Delta Q|_{\max}\le5.7\times10^{-6}$ 和
$|\Delta S|\le1.3\times10^{-7},|\Delta Q|_{\max}\le1.7\times10^{-6}$。
这关闭了低角动量的代表性子门；完整 p/p、p/d、d/d 组合、不同元素对和全路径
复矩阵仍需后续覆盖，因此不能单独把它称为生产精度提升。

随后补测了 Pb 的 p/p、p/d、d/d 通道（每组 5 个 $R$，相同的 2 MPI x 1 OMP
探针）。独立球坐标积分给出的最大残差分别为

| 通道 | $\max|\Delta S|$ | $\max|\Delta T|$ | $\max|\Delta Q|$ |
| --- | ---: | ---: | ---: |
| p/p | $1.018\times10^{-5}$ | $6.34\times10^{-7}$ | $6.949\times10^{-4}$ |
| p/d | $2.532\times10^{-7}$ | $7.27\times10^{-6}$ | $9.619\times10^{-6}$ |
| d/d | $1.379\times10^{-5}$ | $5.12\times10^{-7}$ | $1.204\times10^{-5}$ |

p/p 的最大值来自 $R=0$；将独立参考的角向积分阶数从
$(160,256)$ 提高到 $(320,512)$ 后仍为 $|\Delta S|=1.018\times10^{-5}$、
$|\Delta Q|=6.949\times10^{-4}$。这排除了简单角向采样不足，但还不能把残差
归因于某一处代码；当前判断是应先拆分现有 Orb21 的有限 $k$-mesh/径向积分误差
与 $r^2$ 辅助通道误差。因而全角动量 P1 门保持开放，不能据此切换生产默认。

随后补上了一个只在 `ENABLE_BERRY_DIAGNOSTICS=ON` 且显式设置
`ABACUS_BERRY_EXACT_LINK_REFERENCE=1` 时启用的实际占据子空间诊断。它调用现有
`FR_overlap` 的 Lebedev/Gauss 实空间积分器，直接构造
$\langle\phi_{\mu0}|e^{-iq\cdot r}|\phi_{\nu R}\rangle$，再复用当前分布式
占据系数 GEMM/LU 和行列式相位归约；`ABACUS_BERRY_EXACT_LINK_REFERENCE_LIMIT`
限制最多检查 16 条 link，默认 1。该路径固定使用 400 个径向点和 302 阶
Lebedev 网格，只用于小体系诊断，正常生产路径完全不调用；可用
`ABACUS_BERRY_EXACT_LINK_REFERENCE_DIRECTION=1|2|3` 只计数指定方向的 link。
`status=AVAILABLE`
只表示独立行列式和生产行列式均为有限值，不是精度通过。

在单层 MoS$_2$、$10\times10\times1$、2 MPI×2 OMP 的短测试中，factor 1 的
一阶 link 给出行列式相位差 $4.314\times10^{-4}$ rad、矩阵最大差
$1.745\times10^{-1}$；同一输入的二阶 link 为
$-6.505\times10^{-4}$ rad、$3.212\times10^{-2}$。factor 8 的二阶结果为
$-6.506\times10^{-4}$ rad、$3.213\times10^{-2}$。这确认了完整占据子空间
参考链路和实空间指数矩阵元已经接通，也显示矩阵误差下降并不自动等价于
Berry 行列式相位误差下降；因此多方向、多 link、field-endpoint 和明确相位
容差仍是开放的 P1/P2 验收项，生产默认继续保持 legacy 一阶。

随后在相同 MoS$_2$ 输入上对三个 Berry 方向各抽取 3 条 link（factor 1、二阶
link、2 MPI×2 OMP）得到：方向 1 的最大 $|\Delta\theta|$ 为
$6.505\times10^{-4}$ rad、最大矩阵差 $3.212\times10^{-2}$；方向 2 为
$3.036\times10^{-4}$ rad、$3.683\times10^{-2}$；方向 3（$\Delta k=0$ 的
单层 z 闭合 link）为 $1.386\times10^{-4}$ rad、$1.603\times10^{-2}$。
三组的最大 $|\Delta\log|$ 分别约为 $1.42\times10^{-3}$、
$1.22\times10^{-3}$、$1.08\times10^{-3}$。这说明误差在方向和 link 间有
系统变化，不能用单条 link 的相位差作为全局精度门。

再把方向 1 的首条 link 改用 $8\times8\times1$ 和 $12\times12\times1$ 网格
复测（factor 1、二阶、2 MPI×2 OMP）：$8\times8$ 的
$|\Delta\theta|=1.308\times10^{-3}$ rad、矩阵差 $5.697\times10^{-2}$；
$10\times10$ 为 $6.505\times10^{-4}$ rad、$3.212\times10^{-2}$；
$12\times12$ 为 $3.841\times10^{-4}$ rad、$1.957\times10^{-2}$。
相位误差随 link 间隔近似按三次幂下降，符合二阶 Taylor 截断的
$O(q^3)$；这把当前 full-link 误差的主导来源指向有限阶截断，而不是
factor 1/8 的局部 $Q$ 积分误差。要继续提高精度，应增加三阶矩或采用更高阶/直接
指数 link，并重新评估生产成本。

用同一 p/p、$R=0$ 探针改变 `lcao_ecut`（它决定 Orb21 的 radial $k$-mesh）得到
了单调的数值趋势：

| `lcao_ecut` | $S$ | $Q_{xx}$ | $Q_{zz}$ |
| ---: | ---: | ---: | ---: |
| 20 | 0.9999738684 | 2.4188498934 | 7.2565496801 |
| 50 | 0.9999881084 | 2.4191161025 | 7.2573483075 |
| 100 | 0.9999947826 | 2.4192442034 | 7.2577326103 |
| 独立参考 | 0.9999982843 | 2.4193477362 | 7.2580432086 |

这把主要残差指向有限 $k$-mesh/径向变换，而不是简单的 p/p 角向公式错误；
但直接把全局 `lcao_ecut` 提高会改变其它两中心积分的成本和数值，不能作为已
验收的局部修复。当前保留原有 auxiliary 构造，下一步应设计独立的高精度矩积分
或直接指数参考，并重新测量 P/J 的实际影响。

在相同 PbTiO$_3$ 静态探针上，order-2 的 $P_z$ 也随全局 `lcao_ecut` 改变：
`20`、`50`、`100` 分别为 $0.8960938197$、$0.8879061613$、
$0.8879973099$ C/m$^2$。这组数把矩积分误差对物理量的可能影响量级暴露出来，
但同时混入了整个 LCAO 两中心表和 NSCF 波函数的变化；它是敏感性证据，不是
可以直接采用的精度修复或收敛证明。

在同一 s-s 探针上取受控 $q=(0.01,0.02,-0.015)$ bohr$^{-1}$，独立积分的直接
指数与表值重建的最大误差分别为一阶 $7.30\times10^{-4}$、二阶
$1.96\times10^{-6}$；这是固定 AO 对的局部 link 证据，不能替代占据子空间
determinant 或时间传播比较。

### P2：二阶实现（当前为 opt-in 探索路径）

把 $Q$ 放入与 psi_r_psi 同生命周期的静态数据，增加
ABACUS_BERRY_LINK_ORDER=2 诊断开关，默认仍为一阶。prepare 的 OpenMP 只
读取缓存并写唯一 local element；不在并行区插入容器、调用 MPI 或 BLAS。当前
实现使用 `ABACUS_BERRY_LINK_ORDER=2`，默认值仍为一阶；$r^2Y_{lm}$ 到六个
Cartesian 分量的转换已提取为独立 helper，并有反向张量闭环单测。

针对 p/p 通道暴露的有限 $k$-mesh 误差，增加了一个仍为 opt-in 的
`ABACUS_BERRY_MOMENT_KMESH_FACTOR=N`。当 $N>1$ 时，行 orbital、列 orbital
和 $r^2$ 辅助 orbital 一起重建到同一个更细的 radial $k$-mesh；只加密辅助
orbital 会违反 `Orb21` 对两侧 `Psi_k2` 网格一致的假设。默认 factor 仍为 1。
当前实现支持的 factor 范围是 $1\ldots8$；超出范围的请求会给出运行时警告并
回退到安全默认值 1，不应把未支持的 factor 16 运行当作一个收敛点。
在 Pb ecut=20 的 p/p $R=0$ 探针上，factor 1/2/4/8 的
$Q_{xx}$ 分别为 2.4188498934、2.4192060810、2.4193345981、2.4193420062，
独立参考为 2.4193477362；factor 8 的全组最大 $|\Delta Q|$ 为
$1.719\times10^{-5}$。这说明成套高-$k$ 重建能消除主要的 p/p 矩积分残差，
但它增加初始化和内存成本，仍需进入性能和更大体系边界测试。

为检查角动量通道是否只在 Pb 的 p/p 例子上成立，又用同一份 Si DZP
`.orb` 做了 s/s、p/p、d/d 和 p/d 四类探针。每类取 4 个非零平移和
$R=0$，使用独立球坐标积分（径向/余弦/方位阶数 $240/240/320$）作为
参考；运行是本机 $2$ MPI $\times 2$ OMP，未进入 TD 长窗。factor 1 到
factor 8 的全组最大 $|\Delta Q|$ 分别为：

| 通道 | factor 1 | factor 8 |
| --- | ---: | ---: |
| s/s | $1.403\times10^{-4}$ | $9.795\times10^{-6}$ |
| p/p | $8.233\times10^{-6}$ | $3.110\times10^{-6}$ |
| d/d | $4.287\times10^{-4}$ | $1.405\times10^{-5}$ |
| p/d | $6.697\times10^{-5}$ | $2.267\times10^{-6}$ |

这个结果支持把 factor 8 作为当前局部 $Q_{ij}$ 诊断上限：四类通道均落在
$2\times10^{-5}$ 的矩积分误差门内，而 factor 1 的 d/d 和 s/s 仍明显超出。
同时，二阶 opt-in 路径现在让 $S$、$T$ 和 $Q$ 共用匹配的高-$k$ orbital；在
同一批 Si 数据上，factor 8 的全组最大 $|\Delta S|$ 为
$3.3\times10^{-6}$、最大 $|\Delta T|$ 为 $2.3\times10^{-6}$。对
$q=(0.05,0.03,-0.04)$ 的独立指数积分，四类通道的观测二阶 link 误差均不超过
独立参考自身 Taylor 二阶截断误差（最大观测值约 $1.05\times10^{-4}$，出现在
p/d 通道）。因此这关闭了“$Q_{ij}$ 独立参考、匹配 $S/T$ 实现和固定小-$q$
link”的局部门，尚未关闭 TD 传播中的物理极化误差门。factor 16 的早期扫描值
回到 factor 1 是因为它超出当前支持的 $1\ldots8$ 范围；现在程序会显式告警并
回退到 factor 1。

把同一 Si 10 子步 TD smoke 用来测 opt-in 开销（本机 $2$ MPI $\times2$ OMP，
同一输入、同一当前构建）时，factor 1/8 的墙钟为 4.39/5.46 s，峰值 RSS 为
445292/810548 kB；对应约 24% 的墙钟和 82% 的峰值内存增加。两份
`current_tot.txt` 的逐元素最大差为 $6.2\times10^{-18}$（11 行），而
C/m$^2$ 极化 33 个分量的最大差为 $1.2\times10^{-7}$。这说明共享高-$k$
路径的精度收益已经可见，但 factor 8 仍只能作为明确 opt-in 的精度模式，不能
直接改成默认。

为直接检验这个有限阶误差来源，新增了仍为 opt-in 的
`ABACUS_BERRY_LINK_ORDER=3`。它在匹配的高-$k$ orbital 上构造
$r^3Y_{1m}$ 和 $r^3Y_{3m}$ 通道，把十个实球谐通道转换为
$(xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz)$，并在 link 中加入
$+i(q\cdot r)^3/6$。order-1 默认和 order-2 公式不变；三阶只增加缓存的
三阶矩、初始化积分和每 link 的标量组合，不能当作速度优化。

在同一 MoS$_2$ PBE、$2$ MPI$\times2$ OMP、`td_tend=1`、factor 1、方向 1 的
独立实空间指数参考上，第一条 link 的结果为：

| k 网格 | order 2 $|\Delta\phi|$ (rad) | order 3 $|\Delta\phi|$ (rad) | order 2 矩阵最大差 | order 3 矩阵最大差 |
| --- | ---: | ---: | ---: | ---: |
| $8\times8\times1$ | $1.308\times10^{-3}$ | $1.998\times10^{-4}$ | $5.697\times10^{-2}$ | $1.434\times10^{-2}$ |
| $10\times10\times1$ | $6.505\times10^{-4}$ | $1.288\times10^{-4}$ | $3.212\times10^{-2}$ | $1.450\times10^{-2}$ |
| $12\times12\times1$ | $3.841\times10^{-4}$ | $1.006\times10^{-4}$ | $1.957\times10^{-2}$ | $1.459\times10^{-2}$ |

三阶在三组网格都降低了独立指数参考的相位和矩阵差，说明它确实修正了二阶
Taylor 截断的主项；但残差尚未达到预先声明的生产阈值，且随 k 网格的下降
已经受到矩积分、有限径向表和独立参考离散误差的影响，不能仅凭这三组数据
声称完整的 $O(q^4)$ 收敛。三阶 cached prepare 与 legacy prepare 在同一
10×10×1 输入的 80 条 link 上 `global_mismatches=0`、`global_nonfinite=0`，
说明新缓存字段没有改变两条实现路径的一致性。该模式仍只用于精度实验，生产
默认继续保持 order-1；HSE、移动离子、长时间窗口和生产阈值验收留在后续阶段。

随后用同一 MoS$_2$ PBE、$10\times10\times1$、$10^4$ V/m、10 个 TD 子步的短窗
检查它是否进入实际时间传播。order-2 和 order-3 都正常退出；在 diagnostics-on
构建、$2$ MPI$\times2$ OMP 下，墙钟分别为 $32$ s 和 $36$ s，峰值 RSS 分别为
约 $1.72$ GiB 和 $2.03$ GiB。逐样本抽取三方向极化后，order-3 相对 order-2
的最大差为 $5.83\times10^{-11}$、$3.82\times10^{-11}$ 和 $0$ C/m$^2$，
三方向 `current_tot.txt` 的最大逐元素差为 $3.53\times10^{-18}$、
$7.78\times10^{-18}$ 和 $6.54\times10^{-16}$。这说明三阶代码已经走过
实际 TD/Berry 输出路径，同时给出了额外初始化和内存成本；由于该窗口的极化
信号接近数值噪声，$J$ 与 $dP/dt$ 的拟合不作为本轮物理门。结果目录为
`/tmp/berry-order3-td-short-20260919`，仍不触发生产默认切换。

### P3：生产路径数值门

在同一输入、同一二进制和同一 $k$ 网格下逐 link 比较一阶/二阶/指数参考，随后
逐时间步分别比较 $P$ 和 $J$。$P$ 采用周期相位差

$$
\delta\theta=\operatorname{atan2}(\sin(\theta_2-\theta_1),
\cos(\theta_2-\theta_1)),
$$

并单独记录跳支；$J$ 在近零段使用绝对门。阈值应在运行前依据内部矩阵精度和
输出位数写明，不能从结果反调。

本机筛查已按 $2\,\mathrm{MPI}\times1\,\mathrm{OMP}$（最多 2 个逻辑核心）完成两组
对照：PbTiO$_3$ 静态 Berry 输入的三方向首个非平凡极化分量由一阶的
$0.8846394613$ C/m$^2$ 变为二阶的 $0.8879062181$ C/m$^2$；最近 HSE 分支的
5 个 TD 子步/sHG smoke 中，逐条 C/m$^2$ 极化记录的一阶/二阶最大差为
$1.45\times10^{-3}$，`current_tot.txt` 的 6 行逐值相同。这说明二阶路径确实
进入了传播极化计算，但这些是候选实现的差异证据，还不是独立精确值或长时收敛
证书；P3 的固定波函数机械门已补齐，物理容差和长时门仍需补齐。

新增的 diagnostics-only `ABACUS_BERRY_LINK_ORDER_COMPARE=1` 在同一 PbTiO$_3$
静态输入上实际覆盖了 $3\times128=384$ 条 link、每条 3528 个 AO 局部元素；
order-1 legacy 与 order-2 cached 矩阵均为有限值（`global_nonfinite=0`）。该
接口证明了同一 AO/波函数输入下两阶 midmatrix 可以并排生成，但当前只比较
AO-link 矩阵，不包含占据子空间 GEMM/LU 和 determinant 相位，所以仍不是完整
固定波函数 Berry 门。

随后打开 `ABACUS_BERRY_DETERMINANT_ORDER_COMPARE=1`，在相同 PbTiO$_3$ 静态
波函数上对 384 条 link 额外做一阶 GEMM/LU；全部 `first_order_info=0`、
`status=PASS`，包裹 determinant 相位差的最大绝对值为
$9.594\times10^{-3}$ rad。这关闭了固定波函数比较的机械完整性门，说明两阶
路径没有引入 LU/非有限失败；相位差的物理容差尚未预先确定，不能据此宣布
生产精度门通过。

为补上“同一 ScaLAPACK 路径之外的占据子空间参考”，增加了
diagnostics-only 的 `ABACUS_BERRY_DETERMINANT_REFERENCE=1`。它在每条 link 的
ScaLAPACK `getrf` 之前复制分布式占据矩阵，用 MPI 求和重建完整矩阵，再用独立
的显式部分主元消元计算 phase 和 log|det|；固定工程容差为 $10^{-10}$。在当前
MoS$_2$ PBE、$10\times10\times1$、order-2 factor-1、$2$ MPI $\times2$ OMP 的
10 步输入上覆盖 3300 条记录，全部 `PASS`，最大相位差为
$3.55\times10^{-15}$ rad，最大 log|det| 差为 $4.16\times10^{-16}$；同一源码
的 diagnostics=OFF 构建也完成了对应 10 步运行。该参考验证的是占据子空间
determinant 的分布式重建和相位归约，不能替代独立指数 link 积分，也不构成
生产收敛证书；正常构建完全不调用它。该轮 diagnostics=ON/OFF 二进制 SHA-256
分别为 `326d124edca19fb92f0830edd428c5a899ca0eb14bc8a2f452db2642c73db875` 和
`2812c36dd083517fe7c41b5c176a1e913a2929d7377a7c6a46e9f0d6dcb4ed4b`，结果目录
为 `/tmp/berry-mos2-detref-20260919`。

同一独立参考随后在 factor-8 上复跑，3300 条记录仍全部 `PASS`，最大相位差
为 $5.33\times10^{-15}$ rad，最大 log|det| 差为 $2.22\times10^{-16}$；
墙钟 51.59 s、峰值 RSS 2.96 GiB。它证明高-$k$ moment 路径进入占据子空间后，
determinant 的分布式归约仍与独立消元一致，但额外的参考 all-reduce 成本和
factor-8 的内存成本都只属于诊断/精度实验，不能作为生产性能或默认设置依据。

为补上真实 ABACUS 两中心表与独立指数积分之间的固定 AO 链路证据，又用当前
代码 checkpoint `9e80df94ef45880fc590b0457532bc7c28cf72e3` 的
`abacus_basic_para` 对同一 Pb/Ti/O 静态输入重新采集了 $L_1=L_2=1$、
$m_1=m_2=0$ 的 5 个 `BERRY_MOMENT_PROBE` 记录。运行使用 2 MPI
$\times1$ OMP（2 个逻辑核心），factor 1/8 的 wall/RSS 分别为
9.23 s/1.21 GiB 和 36.82 s/1.81 GiB。独立球坐标积分读取同一 `.orb` 的径向
表，但使用独立的线性插值和 quadrature；factor 1 到 factor 8 的最大误差为：

| moment/link 量 | factor 1 | factor 8 |
| --- | ---: | ---: |
| $|\Delta S|$ | $2.44\times10^{-5}$ | $1.73\times10^{-6}$ |
| $|\Delta T|_{\max}$ | $1.15\times10^{-6}$ | $8.54\times10^{-7}$ |
| $|\Delta Q|_{\max}$ | $1.50\times10^{-3}$ | $1.87\times10^{-5}$ |
| 观测二阶 link 误差，$q=(0.05,0.03,-0.04)$ | $1.3489\times10^{-4}$ | $1.3489\times10^{-4}$ |

在 factor 8 上把 $q$ 依次减半到
$(0.025,0.015,-0.02)$ 和 $(0.0125,0.0075,-0.01)$，观测一阶余项在放大
$q$ 时的比值为 3.98、3.99，二阶余项比值为 7.97、7.99。这与一阶
$O(q^2)$、二阶 $O(q^3)$ 的固定 AO 截断阶数相符；同时说明在这个探针上
factor 8 主要降低矩积分误差，有限-$q$ 的二阶 Taylor 截断仍是主导项。这组
证据闭合了当前代码的真实 AO 固定链路局部门，但不等同于占据子空间全路径的
指数参考，也不构成生产 $P/J$、k 点、HSE 或长时收敛证书。可复现清单及原始
日志哈希保存在外部 manifest：
`C:\\Users\\15425\\AppData\\Local\\Temp\\berry-phase2-current-probe-20260919-manifest.json`
（SHA-256 `ed6c08a4b5f4d11a337dc0ee66db50d5306110e8c1b72579a2406b9b0f49697d`）。

本轮把这份 manifest 的独立指数部分单独设为
`independent_exact_link_reference` 验收门。`evaluate_exact_link_reference.py`
要求 factor 8 的直接指数误差有限且低于预声明阈值，二阶重建相对一阶有明确
改善，并且至少三个 $q$ 层级满足一阶 $O(q^2)$、二阶 $O(q^3)$ 的缩放区间。
当前 manifest 返回 `exact_link_reference_gate=PASS`：三个 $q$ 层级、factor 8
的一阶/二阶误差分别为 $9.8709\times10^{-3}$ 和
$1.3489\times10^{-4}$，改善约 $73.18$ 倍。这个门只闭合固定 AO 的独立
指数链路；它仍不把 exact AO link 与实际占据系数 GEMM/LU 组合，因此完整
占据子空间指数参考和生产 $P/J$ 门仍保持开放。

在同一静态输入上打开 `ABACUS_BERRY_MOMENT_KMESH_FACTOR=8` 后，384 条
determinant 比较仍全部 `first_order_info=0/status=PASS`，无非有限值，最终能量
与 factor 1 完全一致；三方向首个非平凡 $P_z$ 只改变
$3.79\times10^{-7}$ C/m$^2$。这关闭了成套高-$k$ 重建的静态完整性门，但不替代
独立指数参考，也不代表 factor 8 已应成为默认。

在本轮共享 $S/T/Q$ 高-$k$ 改动后，又用 Si DZP 的 10 子步 smoke 做了完整
占据子空间比较（本机 $2$ MPI $\times2$ OMP、factor 8）。264 条 link 全部为
`first_order_info=0/status=PASS`，无非有限 determinant；一阶/二阶包裹相位差的
最大值为 $4.8\times10^{-4}$ rad，RMS 为 $1.21\times10^{-4}$ rad。这个数值
只说明当前固定波函数链路机械闭合；它采用 Heaviside smoke 场，尚未使用稳定
$k=0.4\ldots0.5\,\mathrm{fs}^{-1}$ 的目标电场，因此不作为生产物理容差。

在稳定场参数的第一组短窗 TD 检查中，固定单层 MoS$_2$ DZP、$10\times10\times1$
$k$ 网格、$2$ MPI $\times2$ OMP、$td\_dt=0.01$ fs、216 个电子步，取
$k=0.45\,\mathrm{fs}^{-1}$、$t_0=4.8558316$ fs（保持 $c=10^{-3}$）。一阶
legacy 与二阶 factor 8 都得到 217 个有限样本和 651 组三方向极化，所有
diagnostics 的 `lu_info_max` 与 `det_nonfinite_rank_calls` 均为 0。墙钟分别为
389.57 s 和 417.11 s，峰值 RSS 为 1.53 GB 和 3.10 GB；factor 8 的额外墙钟约
7.1%，内存约 102%。两条 $P_y(t)$ 曲线的最大差为
$3.78\times10^{-10}$ C/m$^2$，而积分电流与 $\Delta P_y$ 的相关系数为
0.924（legacy）和 0.995（factor 8）。由于 2.16 fs 窗口仍处在缓慢场的上升段，
直接中心差分的 $J=dP/dt$ 尚未形成物理验收门；这组结果只关闭了稳定场短窗的
有限性和性能记录，长窗与 HSE/sHG 仍待后续单独验证。该轮源码 checkpoint 为
`a3bedadca95f6c5963018163d057bffd68c0d022`，二进制 SHA-256 为
`1e3ed5739daa806b61d2bcc9275195a6f0f42624658b5edcff126c8513cd97b8`，两份
匹配输入的 SHA-256 均为
`6a50998d8bcb6d63a82092da36d2c204365d68a46fc694e930e89142c8903de0`。

在同一稳定场和同一波函数链路上开启
`ABACUS_BERRY_LINK_ORDER_COMPARE=1` 与
`ABACUS_BERRY_DETERMINANT_ORDER_COMPARE=1`，先做 10 个电子步的固定波函数
校准。$2\,\mathrm{MPI}\times2\,\mathrm{OMP}$ 下，factor 1 和 factor 8 各有
3300 条 link/determinant 比较，全部 `status=PASS`、`first_order_info=0`，
最大非有限计数为 0；包裹 determinant 相位差的最大绝对值分别为
$3.79167041\times10^{-3}$ 和 $3.79164862\times10^{-3}$ rad，RMS 分别为
$1.32227362\times10^{-3}$ 和 $1.32229254\times10^{-3}$ rad。两种 factor
逐条相减的相位差统计最大仅 $3.51\times10^{-7}$ rad，说明在这个 MoS$_2$
输入上 factor 1 到 factor 8 不是相位差的主导来源。相同 10 步比较改用
$1\,\mathrm{MPI}\times4\,\mathrm{OMP}$ 时，两种 factor 仍各有 3300 条
`PASS` 记录并得到相同的相位差量级；该 0.11 fs 窗口太短，不能用于 $P/J$
积分门。

为闭合诊断通道的身份与重复性控制，又在同一源码 checkpoint 上生成了
`ENABLE_BERRY_DIAGNOSTICS=OFF/ON` 的 Release、LCAO、MPI、LibRI=OFF 构建对；
`verify_build_pair.py` 返回 `PASS`，两边唯一的有效 CMake 差异是该诊断开关，
归一化依赖哈希相同。两份二进制 SHA-256 分别为
`2c4aad80038ee6d12fe35329c411e5927aa9f6951ed6796543544ebdac3764f1`（OFF）和
`3b0dc2029ba6306e771f92883066a62b82507233b4f3b7a45af12939d888a81d`（ON）。
在完全相同的 MoS$_2$ 输入包、$2\,\mathrm{MPI}\times2\,\mathrm{OMP}$ 和 10 个
电子步下，OFF→OFF 与 ON→ON 重复性均为 `PASS`；OFF→ON 的
`compare_observables.py` 也返回 `COMPARE_OBSERVABLES result=PASS`，其中
时间/样本对齐的物理量和 `current_tot.txt` 数值比较均通过，严格文本差异单独
保留为诊断信息。该回执只关闭“同源码诊断通道的可重复性”工程门，不代表
二阶链路、HSE 或长时物理收敛；回执目录为
`/tmp/berry-mos2-k045-1e4-repeat-20260918`，source identity SHA-256 为
`cad7b869d1c53630e4aafc31045749f46aad89078e5d54a362ef190fccf52a0a`，
input bundle SHA-256 为
`c179ef89e7ecd2d99a12485ed8fb5878984b42d72529ac76be9568c71ceefadd`。

随后提交 `tools/berry_phase_diagnostics/precision_gates.json`，预先声明短窗
工程门：固定波函数比较要求所有记录 `PASS`、无非有限/LU 失败，且最大包裹
determinant 相位差不超过 $5\times10^{-3}$ rad；$P/J$ 门要求场强至少
$10^4$ V/m、积分电流与 $\Delta P$ 的相关系数不低于 0.995，归一化积分残差
不高于 0.05。这个阈值只用于后续匹配短窗诊断，不是生产物理收敛阈值。
在提交阈值后的匹配 factor 8、$2\,\mathrm{MPI}\times2\,\mathrm{OMP}$、
1.09 fs 运行中，32700 条比较全部 `PASS`，最大相位差为
$3.79164999\times10^{-3}$ rad；积分 $J\leftrightarrow\Delta P$ 相关系数为
0.998857857，归一化残差为 0.0455065，gate 返回 `PASS`。运行墙钟为 178.25 s、
峰值 RSS 为 3.10 GB；比较开关只用于诊断，不能把这次墙钟当生产性能。结果目录为
`/tmp/berry-mos2-k045-1e4-gate-2mpi2omp-20260918`，二进制 SHA-256 为
`1e3ed5739daa806b61d2bcc9275195a6f0f42624658b5edcff126c8513cd97b8`，
`INPUT` SHA-256 为
`62ddd303e4a3b543a7e7a87d564f7af8c713bbf869e70d9a088bf511aa69d609`。
这关闭了“目标稳定场短窗的固定波函数/积分 $P/J$ 工程门”，仍不替代独立指数
参考、k 点/时间步收敛和生产 HSE 精度验收。

为让短窗内的 $P/J$ 一致性具有可分辨信号，又在同一 MoS$_2$、同一
$10\times10\times1$ k 网格和 $2\,\mathrm{MPI}\times2\,\mathrm{OMP}$ 资源上做了
放大场诊断：$k=0.45\,\mathrm{fs}^{-1}$、$t_0=4.8558316$ fs、
$td\_dt=0.01$ fs、108 个电子步（1.09 fs），仅将
$td\_error\_amp$ 设为 $10^{-5}$ V/\AA（$10^5$ V/m）。这不是线性响应或生产
场强的结果，只用于区分数值曲线。legacy order-1、order-2 factor 1 和
order-2 factor 8 三个案例均正常退出，各有 109 个观测样本（327 个三方向
极化值），并且诊断扫描中 `lu_info_max`、
`lu_info_nonzero_rank_calls`、`det_nonfinite_rank_calls` 的最大值均为 0。
order-1 / factor 1 / factor 8 的墙钟分别为 112.39 / 144.20 / 164.73 s，
峰值 RSS 分别为 1.53 / 1.80 / 3.10 GB。相对于 factor 1，factor 8 的墙钟
增加约 14.2%；相对于 legacy，增加约 46.6%。

在这个信号放大的短窗中，legacy 的中心差分 $J$ 与 $dP_y/dt$ 相关系数为
0.691，而 factor 1 和 factor 8 分别为 0.993696 和 0.993698；积分电流与
$\Delta P_y$ 的相关系数由 0.999558 提高到 0.999987。factor 1 与 factor 8
之间的最大 $P_y$ 差为 $4.04\times10^{-14}$ C/m$^2$，最大 $J_y$ 差为
$1.93\times10^{-17}$ au，说明本例中二阶链路的主要变化来自 order-1 到
order-2，而不是 factor 1 到 factor 8。结果目录为
`/tmp/berry-mos2-k045-1e5-20260918`（Windows 可由
`\\\\wsl$\\Ubuntu-22.04\\tmp\\berry-mos2-k045-1e5-20260918` 访问）。该证据只
关闭了一个有限时长的数值 $P/J$ 诊断门，不能替代稳定物理场、独立参考、生产
容差或长时窗口；因此二阶实现和 factor 8 仍保持 opt-in。

为检查上述改善是否只在更大场强下可见，又把同一短窗的
$td\_error\_amp$ 降为 $10^{-6}$ V/\AA（$10^4$ V/m），其余参数完全不变。三
个案例仍各有 109 个有限样本，三类诊断计数最大值均为 0；墙钟为
137.61 / 142.70 / 161.81 s，峰值 RSS 为 1.53 / 1.81 / 3.10 GB（legacy /
factor 1 / factor 8）。order-1 与 factor 1 的最大 $P_y$ 差为
$3.78\times10^{-10}$ C/m$^2$；factor 1 与 factor 8 的最大差降为
$1.37\times10^{-14}$ C/m$^2$。积分电流与 $\Delta P_y$ 的相关系数分别为
0.9609、0.998857 和 0.998857，而直接中心差分在这个较弱信号下只有
0.0585、0.6411 和 0.6411，说明直接差分会被输出噪声和短窗端点放大，不能把
它单独当作低场精度门。该组结果支持使用积分 $J\leftrightarrow\Delta P$ 作短窗
数值检查，但仍不替代稳定物理场、独立参考或生产容差。该组使用二进制
SHA-256 `1e3ed5739daa806b61d2bcc9275195a6f0f42624658b5edcff126c8513cd97b8`；
公共 `KPT`/`STRU` SHA-256 分别为
`e43937396e01950d6dc576b8c98cb0b02cb8b2ed78fdf21280326f2e7150f3d9` 和
`63c9a5c0ff2eda5fd1654614f6899995245861471ac781f9b1a569e2c5fe07fb`，三个
`INPUT` SHA-256（legacy / factor 1 / factor 8）分别为
`1ef0cd5ad981cce71faf48697d131eaac03d9d861ccae9de8a3d5325f6649f7b`、
`1cee2e9c4d99948c68ec51c171ecdd3506e690268d74ab667647509ca1422c63` 和
`92c6bb979bbc114d26813f4d3bce461ad8affc7ea628568a34f84e6fdff81025`。

为核对当前源码的 HSE 构建边界，又在 checkpoint
`5abc67a519cf0cb18d86093f11c13f3add6192c9` 上用
`ENABLE_LIBRI=ON`、`ENABLE_LIBXC=ON` 重新构建了 HSE/sHG 二进制；二进制
SHA-256 为 `545173ca8b9d11c7e71201454f49dce97238f2375842a5d0f8818d1729bb6316`。
使用此前已成功完成 HSE 自洽的 MoS$_2$ DZP 资源、$2\times2\times1$ k 网格、
`td_dt=0.04` fs、`td_tend=1`、$k=0.5\,\mathrm{fs}^{-1}$、
`t0=7.5512` fs 和本机 $2$ MPI $\times2$ OMP；order-1 与 order-2
factor 8 均退出码为 0，并完成 step 0/1 的三方向 Berry 极化，日志没有
非有限、LU 失败或 Berry 错误。墙钟为 191.40/208.54 s，峰值 RSS 为
6.66/7.86 GB；二阶日志确认 `base=779 auxiliary=6225`，两次
`current_tot_comm.txt` 均为有限值。

这只关闭了“当前带 LibRI/LibXC 的构建可运行 HSE+sHG+Berry”这一功能冒烟门。
由于 $2\times2$ 网格的 link 间隔很大，order-1 与 factor-8 的首个极化标量
相差约 $3.57\times10^{-1}$ (e/Omega).bohr；这是粗 k 网格下有限阶 Taylor
链路的阶数差异，不能当作精度结论。此前用 TZDP、$4\times4$ 甚至 $1\times1$
的尝试都在 LibRI 初始辅助基组分配阶段被本机资源终止，故 TZDP/HSE 资源边界
仍未闭合。上述结果不改变二阶 opt-in、稳定场 $P/J$ 物理门和长时窗口的
未验收状态。

随后用当前 HSE/sHG 二进制重新做了同一输入的 order-1/order-2 TD 对照，运行
固定为 $2\,\mathrm{MPI}\times1\,\mathrm{OMP}$。5 个电子子步（6 个观测样本）
的最终能量都为 $-206.5677309548498$ eV；以输出中的 C/m$^2$ 极化分量比较，
最大差为 $1.449\times10^{-3}$ C/m$^2$，两份 `current_tot.txt` 逐字节相同。
这说明候选二阶 link 已进入 HSE/sHG 传播，而且当前短样本没有改变电流文件；
它仍然是阶数差异和稳定性证据，不是对独立精确值的误差证书。

在同一 HSE/sHG 输入上进一步比较 order-2 factor 1 与 factor 8：5 子步和 20
子步的最终能量均保持不变，`current_tot.txt` 逐字节相同；极化最大差分别为
$1.057\times10^{-6}$ 和 $1.057\times10^{-6}$ C/m$^2$，20 子步最后 6 个
样本的最大差为 $4.998\times10^{-7}$ C/m$^2$。20 子步本机时间统计约为
7.01 s（factor 1）和 7.84 s（factor 8），所以 factor 8 的精度收益需要与
约 12% 的小体系开销一起评估。

随后把同一套 opt-in 路径放到已有的 47 原子多元素
Hf$_{14}$Al$_2$O$_{31}$ PBEsol fixture 上做资源边界筛查。为使本机测试可完成，
固定为 $kspacing=1.0$（1 个 k 点）、1171 个 LCAO 基函数、
`scf_thr=0.2`、1 个 MD 调用和 0.2 fs TD 窗口，仍为 $2\,\mathrm{MPI}\times1\,\mathrm{OMP}$。
factor 1/8 都正常退出、两份最终能量相同，三方向输出的 C/m$^2$ 极化和
`current_tot.txt` 完全一致；factor 1/8 的墙钟分别为 351.93/400.18 s（约
13.7%），`/usr/bin/time` 记录的峰值进程 RSS 分别为 6040880/7785840 kB
（约 28.9%）。`td_step0_propagation` 为 83.41/81.95 s，新增成本主要落在
高-$k$ moment 初始化和首步聚合，而非后续传播。原始 $kspacing=0.075$ 展开为
243 个 k 点，在本机 2 MPI×1 OMP 下 5 分钟仍未完成首个 TD 步，已中止并只作为
低资源边界记录；降 k 点结果不能替代生产 k 点收敛。

### P4：HSE/sHG 和长时窗口

先完成 PBE/sHG 的矩阵和 $P/J$ 门，再在最近 HSE 分支身份核对后复用同一套
fixture。当前带 LibRI/LibXC 的 DZP 构建已经通过 1 个 TD 步的 HSE/sHG+Berry
功能冒烟；TZDP 资源边界、HSE 物理精度、远端节点和生产性能仍保持
UNDETERMINED。长时窗口按当前阶段决策暂不安排。

作为本机边界 smoke，将同一 HSE/sHG 输入的 `estep_per_md` 从 5 扩到 20，仍用
$2\,\mathrm{MPI}\times1\,\mathrm{OMP}$ 分别运行两阶。两边均得到 21 个有限观测
样本和相同的最终能量 $-206.5676894094995$ eV，`current_tot.txt` 逐字节相同；
全窗口 C/m$^2$ 极化最大差为 $1.802\times10^{-3}$ C/m$^2$，最后 6 个样本的
最大差为 $5.401\times10^{-4}$ C/m$^2$。这只关闭了 20 子步的短长时有限性
检查，不能外推到生产长时、HSE 收敛或物理精度。

随后尝试在同一台本机、同一 MoS$_2$ DZP HSE/sHG 输入上启用固定波函数
`link_order`/determinant compare，资源为 $2$ MPI $\\times2$ OMP、$2\\times2\\times1$
网格、`td_tend=1`、order-2 factor-8。该进程在 TD 初始化之前停止：日志停在
LibRI 辅助基组构造，`ORB::Jl(x)` 的内存分配警告已达到约 667.5 MB，未写出任何
TD/Berry 样本，也没有正常退出码或计时文件。运行结束后检查到 WSL 约 22 GiB
可用内存且无残留目标进程；由于没有可用的内核 OOM 记录，只将其标为本机资源压力/
外部终止证据，不判为 Berry 实现错误或 HSE 精度结果。当前 HSE compare 仍保持
未闭合，后续不得在相同内存上限下盲目重跑。

随后对三个 compare 入口 `compare_cached_prepare`、`compare_link_orders` 和
`compare_determinant_orders` 做了源码审查：临时矩阵均为单个 link 调用内的局部
`std::vector`，没有按 TD 步或样本累积的容器；因此本次内存峰值没有证据指向
compare 诊断的内存泄漏，而与日志所示的 Berry 初始化前 LibRI 辅助基组分配相符。

为重新核对当前源码而不是旧的 HSE 冒烟二进制，在 checkpoint
`cf324437ebf405e70076a401decf17d15558f028`（分支
`codex/berry-phase-diagnostics-phase2`）上重新配置了
`ENABLE_MPI=ON`、`ENABLE_LCAO=ON`、`ENABLE_OPENMP=ON`、`ENABLE_ELPA=ON`、
`ENABLE_LIBRI=ON`、`ENABLE_LIBXC=ON` 和 `ENABLE_BERRY_DIAGNOSTICS=ON` 的构建。
二进制 `abacus_std_para` 的 SHA-256 为
`51cd3e8a6b2205d194f65d7ada84d20a573d1ae92178d772297c4b67fea7af9c`。
沿用 Si 两原子、DZP 轨道、2×1×1 k 点的 HSE/sHG 短输入，固定为
2 MPI×4 OMP（8 个逻辑核心）、`estep_per_md=5`；order-2 和 opt-in order-3
均正常退出并写出 6 行 `current_tot.txt` 与 18 条 C/m$^2$ 极化分量。两种阶数
的 Berry diagnostics 三方向均为 `lu_info_max=0`、`det_nonfinite_rank_calls=0`。
order-2 的墙钟/峰值 RSS 为 6.07 s/611420 kB，order-3 为 6.46 s/664532 kB；
同一输入的 `INPUT`、`KPT`、`STRU` SHA-256 分别为
`c4c44c0297e5fcad74f4470e4e0c6cb153577280692588a103de808689914f5d`、
`21fc510c3257d08959bb57ff7e6d1c17d437286853f861b2c1fb9abeb4603334` 和
`70c290598ba1086b304e53250d8757d14a8475c811827e9d4332f47d989c15ea`。
在这个粗 k 点、短 TD 窗口上，order-3 相对 order-2 的 C/m$^2$ 极化逐条最大差为
$(0,1.4311\times10^{-4},1.4311\times10^{-4})$，`current_tot.txt` 三分量最大
逐元素差为 $1.66\times10^{-10}$，末态能量最大差为
$3.45\times10^{-8}$ eV。这只证明当前源码的 HSE/sHG+Berry 功能和新阶数路径
可以运行；它不是 HSE 精度、k 点收敛、长时稳定性或生产默认切换的验收。

### P3b：PBE 短窗时间步与 k 点筛查

在不启动 HSE 或长时窗口的前提下，使用同一单层 MoS$_2$ PBE DZP 输入、
$10\times10\times1$ 网格、$k=0.45\,\mathrm{fs}^{-1}$、$10^4$ V/m 场和
order-2 factor-1，固定 $2$ MPI $\times2$ OMP（4 个逻辑核心），把终点统一到
0.54 fs。`td_dt=0.005` fs 的 108 步运行退出码为 0，墙钟 109.18 s、峰值
RSS 1.806 GiB；`td_dt=0.0025` fs 的 216 步运行也退出码为 0，墙钟 191.45 s、
峰值 RSS 1.805 GiB。与已有 `td_dt=0.01` fs 结果在共同时间点比较，极化分量的
最大绝对差分别为 $2.54\times10^{-11}$ 和 $1.22\times10^{-11}$ C/m$^2$，
电流绝对差分别为 $1.43\times10^{-12}$ 和 $9.21\times10^{-14}$；步长减半
确实降低了差异，但极化差异比例约为 2.1，尚不足以宣布严格的二阶时间收敛。
这组数据只作为时间步筛查，不能替代生产场强、长时和独立物理参考门。

随后在同一场和同一二阶 factor-1 路径上，用 `td_dt=0.01` fs、54 步的 0.54 fs
短窗比较 $8\times8\times1$、$10\times10\times1$ 和 $12\times12\times1$。
相对于 $10\times10\times1$，先减去各自 $t=0$ 极化后的最大差为：

| k 网格 | 最大极化差 (C/m$^2$) | 最大电流绝对差 | 墙钟 | 峰值 RSS |
| --- | ---: | ---: | ---: | ---: |
| $8\times8\times1$ | $5.34\times10^{-11}$ | $3.79\times10^{-13}$ | 63.61 s | 1.77 GiB |
| $12\times12\times1$ | $2.66\times10^{-11}$ | $6.17\times10^{-14}$ | 72.79 s | 1.76 GiB |

三组运行均得到 55 个有限极化样本；Berry diagnostics 的 165 条记录中，
`lu_info_max`、`lu_info_nonzero_rank_calls` 和 `det_nonfinite_rank_calls` 均为 0。
结果目录为 `/tmp/berry-mos2-k045-dt005-20260918`、
`/tmp/berry-mos2-k045-dt0025-20260918` 和 `/tmp/berry-mos2-kmesh-20260918`。
运行二进制 SHA-256 为
`3b0dc2029ba6306e771f92883066a62b82507233b4f3b7a45af12939d888a81d`；
这些运行使用代码 checkpoint `f7c7da5504c5028a33efc14dae4e023ae0ecd7e2`
构建的二进制，之后的 `c6f1cfe6f74031fb1d404fff7d746fa622e8a820` 只修改文档。
输入哈希已随外部结果目录保留：`dt=0.005` 的 `INPUT` 为
`07ead7aee7e9a4fd09dc6347a5bb4c5fa15b319e6b572fd5313e8bcd6aa33b14`，
`dt=0.0025` 为 `47408adf190180723b46cc2367f4fc768553d1f1e67ea3a94d1b603fd672fa9a`；
8×8 和 12×12 的 `INPUT/KPT` 分别为
`544d69220a7bfa0b3fd92f019d1bbc704c228aecc553bf34cbb218ae68cea6fe` /
`c13fff54e1e9cd006409fadd2836e857e697fc623348f39ccb1839dee151f269` 和
`9af5a6d6c3ff28aa948447470f3521e198ca03e6a0d270e06298ddeda5122bf9` /
`6e27e54bc67d444e5a650ccfcea09c6ef7e7d4277c408dcb463354c8f69b1646`。
这组短窗说明 10×10 位于 8×8 与 12×12 的稳定区间内，但还没有预先声明的
生产容差，因此不触发默认设置切换。

## 6. 当前决策

当前决策是：**保留二阶和新加入的三阶实现为 opt-in；factor 8 的成套高-$k$ 重建已经通过
Pb 代表性 AO、Si 的 s/p/d 与交叉通道独立 $Q_{ij}$ 局部门、静态 determinant、
HSE/sHG 20 子步有限性 smoke，以及 MoS$_2$ 稳定 $k$ 的两个信号尺度短窗
$P/J$ 数值诊断，并通过了预声明的稳定场短窗固定波函数/积分 $P/J$ 工程门。**
长时窗口暂不作为当前阶段的必需测试。Gaussian fixture、
helper 单测、AO/link/reference、固定波函数机械比较以及 HSE+sHG smoke 证明了
候选路径的数学缩放、局部矩积分、编译链接和短程运行闭合；完整 link 的物理
容差、严格时间步/k 点收敛、三阶模式的生产资源边界、factor 8 的生产资源边界和生产默认切换仍未通过。
HSE/sHG 与长时窗口继续后置；下一步应把本轮短窗筛查与独立指数/占据子空间
参考绑定，预先写明生产误差阈值，再决定是否扩大精度模式。路线 B 继续作为
独立参考或后续高精度路线，默认一阶行为保持不变。

当前源码还加入了 `RealThirdOrderChannelsRoundTripToCartesianTensor` 聚焦单测；
在 2 MPI×1 OMP 下与原有 Berry determinant 测试合计 10/10 通过，覆盖了
L=1/L=3 实球谐通道到十个笛卡尔三阶单项式的转换。

截至当前阶段，真实 AO link、占据子空间 determinant 和稳定场短时 $P/J$ 三个
工程 evaluator 已在同一工作树上重新返回 `PASS`。合并后的验收包保存在外部
manifest：
`C:\\Users\\15425\\AppData\\Local\\Temp\\berry-phase2-precision-dossier-20260919.json`
（SHA-256 `a6a06575c2cfcf040f13927a7a156d1b091fcf82bd33dbff074c1d1a347e5e00`）。
它明确保留 legacy order-1 默认，并把独立占据子空间指数参考、生产时间步/k 点
收敛、HSE/sHG 精度和长时窗口列为未闭合边界；因此这些 `PASS` 不能单独触发
生产默认切换。

## 2026-09-23：三阶矩独立参考与生产候选边界

本轮在 diagnostics 构建的 `BERRY_MOMENT_PROBE` 中附加可选的十个笛卡尔
`R3=(xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz)` 分量；非 diagnostics
构建的物理路径不变。独立工具直接读取原始 `.orb` 径向数据，用球坐标求积
计算 $S,T,Q,R3$ 与 $\exp(-i\mathbf q\cdot\mathbf r)$，并检查 x、y、z
和斜方向的四级 $q$ 减半。真实 Si 轨道的独立积分给出 order-2 约
$8.00$--$8.07$、order-3 约 $15.99$--$16.00$ 的误差减半比；这验证
参考积分与 Taylor 阶数，尚不是生产积分表的测试。

在同一 PbTiO$_3$ 固定电荷 nscf 输入上，使用本机重新构建的 diagnostics
二进制（SHA-256
`8ed3e6d15f9466bc6019c2922c800902065ee6a559709981df349d5858d3a1e6`）
各运行一次 order-3 factor-1 与 factor-8；两次均退出 0，并各输出 5 条
Pb $s$-$s$ 的有限 R3 probe。使用 Pb 轨道、径向 1601 点、极角与方位角
各 96 点的独立积分，非零分量的最大绝对差约 $4.13\times10^{-5}$
（factor-1）和 $4.10\times10^{-5}$（factor-8）；相对于每条记录最大的
参考分量，最大比值约 $2.84\times10^{-5}$。零位移记录的 R3 在数值零附近，
只解释绝对误差，不用逐分量相对误差作放行依据。把独立角向网格从
$32\times32$ 提升到 $96\times96$ 会明显改变若干记录的差值，且 factor-8
没有一致降低残余；因此这组探索性结果不能指定生产 R3 容差或证明 Fourier
辅助网格是当前误差主因。该小输入的 ABACUS 总时约为 factor-1 的 19 s 与
factor-8 的 88 s；这是单次初始化成本，不是生产 TD 的性能比。输入
`INPUT/KPT/STRU` SHA-256 分别为
`30fbf50b06b44fdf0184623bbe1ac033e3236305e468b35233f79fab678ab4de`、
`589d730570217da2f4bf75cbbd9b806f5be8a8b28ff22c2678300409f65137fe`、
`f2811a81631d5a27ae453b11d3c482a3fc2b3a40ff4bd1eb22e45616c377d964`。
原始日志在 `/tmp/berry-r3-probe-IkS6iA` 与
`/tmp/berry-r3-probe-f8-9UMXvM`，独立 JSON 在 Windows 临时目录的
`berry_r3_pb_reference_f{1,8}_qdense2_20260923.json`。

在已推送的 `f8c788382dc35a4ffdb3c60bf22abf4948165853` 上重新核对同一
二进制后，又用相同输入和 factor-1 对 Pb $p$-$s$（$L_1=1,L_2=0$）及
$d$-$s$（$L_1=2,L_2=0$）各采集 5 条真实 C++ R3 probe；均退出 0，
无非有限分量。径向 1601 点、角向 $96\times96$ 的独立积分下，
$p$-$s$ 最大绝对差 $6.57\times10^{-4}$、相对该记录最大参考分量
约 $7.30\times10^{-5}$；$d$-$s$ 分别为 $6.57\times10^{-6}$ 和
$2.14\times10^{-5}$。$p$-$s$ 最大差出现在零位移记录，径向 801 点、
角向 $64\times64$ 的复核约为 $6.57\times10^{-4}$，说明该项不随这次
独立求积加密明显消失。日志位于 `/tmp/berry-r3-probe-l1-4DHcMN` 与
`/tmp/berry-r3-probe-l2-lIGTb0`，JSON 为 Windows 临时目录的
`berry_r3_pb_reference_l{1,2}_20260923.json`。这些是局部矩积分误差的
定量证据，不代替完整占据子空间和 $P/J$ 的生产精度门。

当前生产候选仍以 **order-1 默认、固定离子/晶格、LCAO、普通 KPAR=1**
为界；order-2/3 和 factor-8 都是显式精度实验模式。三阶真实 AO 的
更多角动量/元素/位移、实际占据子空间完整 link 的独立指数参考、生产信号
下的 $P/J$ 与时间步/k 点收敛、HSE 物理精度和资源成本还需分别过门。

在同一已推送的 runtime 源码和 diagnostics ON PBE 二进制上，随后对
MoS$_2$ $10\times10\times1$、2 MPI $\times$ 2 OMP、factor-1 的前
4 条 x 方向实际占据子空间 link 做了 order-2/order-3 与直接指数积分的
匹配比较。四条 link 的 `exact_info=0` 且 `status=AVAILABLE`。
order-2 相位绝对误差分别为
$(6.505,5.255,2.019,2.226)\times10^{-4}$ rad，order-3 为
$(1.288,2.346,1.101,0.454)\times10^{-4}$ rad，即逐条改善约
$5.05,2.24,1.83,4.91$ 倍。然而前两条的 $|\Delta\log|\det||$
分别从 order-2 的 $6.19\times10^{-5},6.36\times10^{-4}$ 增至
order-3 的 $1.56\times10^{-3},1.35\times10^{-3}$；不能把相位改善
称为复 link 全面改善。原始日志位于
`/tmp/berry-f8c788-exact4-order2-zDHEy7` 和
`/tmp/berry-f8c788-exact4-8PEb4o`。此输入 `scf_thr=0.2`、仅一子步，
是固定波函数算法检查而非物理 P/J 精度测试；直接指数参考本身也尚无
径向/Lebedev 加密收敛回执。下一阶段须对 x/y/z、更多 links 和 k 网格
分别预声明相位、幅值与 P/J 的容差，再决定高阶模式的使用范围。

相同源码、二进制、输入及 4-link 限额继续检查 y 方向时，order-2 的四条
相位绝对误差为 $(3.036,1.774,2.496,0.434)\times10^{-4}$ rad，
order-3 为 $(2.181,4.684,3.414,1.338)\times10^{-4}$ rad；
**只有第一条改善，其余三条变差**。四条的 `exact_info=0`、
`status=AVAILABLE`，不等于误差过门。order-3 的 $|\Delta\log|\det||$
在前两条也变大。原始日志：`/tmp/berry-f8c788-exact4-y-o2-REAte1` 与
`/tmp/berry-f8c788-exact4-y-o3-GJJ0Fc`。该反例阻止“order-3 普遍
优于 order-2”的结论。应先用更密的直接指数求积和独立高阶矩检查分离
参考误差与生产表误差，再决定是否修改三阶公式或辅助网格；z 方向、
完整 k 串及物理 $P/J$ 仍未验收。
