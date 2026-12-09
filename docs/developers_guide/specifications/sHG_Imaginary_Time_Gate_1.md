# sHG 虚时离散算符与 Gate 1 验证

本实现基于 `a4ac58a6e8f50a78b107b29fdf6d7bc5c2cffa6d`。蓝图原件 SHA-256 为 `260b3adecccb46518bb14ace8ea94507b45dca36e4a7cf0cb1290d723e25cc2e`。

## 变分闭合

对全网格的每条有向闭合 k 串，令 $B_j=\langle u_j^{\rm AO}|u_{j+1}^{\rm AO}\rangle$。最后一条边使用未折回的相邻 k 点构造周期部分重叠，待乘的系数则按 ordinary $e^{ikR}$ Bloch 约定缝合。设 $M_j=C_j^\dagger B_j C_{j+1}$，其极分解单位因子为 $Q_j$。记 $P_j=Q_0\cdots Q_{j-1}$，$W=P_N$。使用

$$
T_j=W^{-j/N}P_j,\qquad Y_j=C_j T_j^\dagger .
$$

$T_N=T_0$，因此可以在整条串上用蓝图指定的周期谱导数。逐 k 的旋转 $U_j$ 使 $T_j\mapsto U_0^\dagger T_jU_j$，而 $Y_j\mapsto Y_jU_0$，从而保留每个 k 独立的占据规范自由度。相对于原系数，$D_TC=(D Y)_jT_j$，其冻结线性作用满足 $D_T^\dagger=-D_T$。在普通 NAO Bloch 约定下把每轴权重取为 $\mathbf E\cdot\mathbf a_\alpha/(2\pi)$。采用 ABACUS 第一分量最快的 MP 索引，偶数网格的 Nyquist 模导数取零。

把局域 AO 块 $V_H=\operatorname{Herm}(V_{\rm src})$ 保留一次。对于当前 $C$ 冻结的 $D_T$，

$$
V^d=V_H+\frac{i}{2}[D_T,S],\qquad
K=V^d+i S D_T=V_H+\frac{i}{2}\{S,D_T\}.
$$

评价的标量场能为 $N_k^{-1}\operatorname{Re}\langle C,K[C]C\rangle$。若直接使用最短或最近邻平行输运而丢弃 Wilson 环相位，连续极限中 $iS D_T$ 会抵消 $V_H$ 的占据迹。在原子极限，额外可见最邻近链 $Q=\exp(-i b\tau)$，单纯把它乘回就会抵消 $E\tau$。本实现用 Wilson 根把该相位分布到周期输运框架，原子极限保留 $E\tau$。数值上另用 Berry 环作为独立方向导数参照，未把它叠加到场能。主支上的 Wilson 本征相位靠近 $\pm\pi$ 或占据重叠近奇异时给出错误；跨支跟踪仍需生产接口。

冻结的 $K[C]C$ 本身并非上述标量的完整导数。轨道和几何导数都经过 $M$ 的极分解、$P$ 的连乘和 $W^{-j/N}$ 的矩阵幂。极分解微分在奇异向量框架中的分母为 $\sigma_a+\sigma_b$，Wilson 幂用解析分差。设完整 Wirtinger 导数为 $G$，局域不变性保证 $C_j^\dagger G_j$ 厄米。令 $L_j=(C_j^\dagger C_j)^{-1}C_j^\dagger$，$P_\perp=I-CL$。下式是测试所用的一个厄米代表，作用于当前占据态恰为 $G$：

$$
K_{\rm var}=P_\perp K P_\perp + G L+L^\dagger G^\dagger P_\perp.
$$

此代表的空带块取自冻结算符。当前占据作用的严格变分一致性与任意有限网格上的 RT 传播等价性是两个待分别验证的条件。

约束是每个 k 的 $C_k^\dagger S_k C_k=I$。定态力由同一个标量目标给出：

$$
F_R=-\partial_R(E_{\rm KS}+E_U+E_{\rm field})\big|_{C}
   +N_k^{-1}\sum_k\operatorname{ReTr}[\Lambda_k C_k^\dagger (\partial_R S_k) C_k]
   +F_{\rm ion}.
$$

$\Lambda_k$ 由完整轨道导数得到。场能的显式导数包括 $\partial_R V_{\rm src}$、$\partial_R S$ 和 $\partial_R B$。测试的 $E_U=\frac12 U\operatorname{Tr}(n-n^2)$ 使用完整复自旋矩阵及移动投影子，直接对该能量求导。接口的材料项输入是实际能量泛函，包含相应双计数修正。

## 验证边界

测试模型为两站点、四自旋 AO、两占据带、非正交的周期绝缘链，含显式自旋翻转项与 Dudarev 投影子。力用每次电子重弛豫后的中心差分核对两原子六个坐标。另有三维 `5×6×7` 原子极限检查三条方向上的缝合和场响应。

| 蓝图 Gate 1 条目 | 已验证层级 |
| --- | --- |
| 1–3 谱导数、离散对易子、总厄米性 | 串行模型全矩阵，两个自旋占据列，多轴 MP 索引，含模型 SOC 和 $U$。分布式待验 |
| 4 独立占据旋转 | 模型密度、能量、力及导数作用 |
| 5 BZ 缝合 | 色散绝缘链重选串起点与三方向原子极限 |
| 6 零场 | 独立模型广义本征解的能量、密度及中心差分力。ABACUS 零场 SCF 待验 |
| 7–8 定态力、k 度量项消融 | 模型六分量重弛豫差分，分别去掉 k 度量与 link 导数 |
| 9–10 SOC 自旋相干、Dudarev 力 | 非零复自旋相干、完整投影子导数及删除控制。真实 FR 赝势与 ABACUS DFT+U 线待验 |

WSL CPU 构建的聚焦 CTest 通过，报告 1/1 个目标、9/9 个子测试。谱导数反厄米误差为 $9.93\times10^{-17}$，离散对易子误差为 $2.20\times10^{-16}$，总算符厄米误差为 $1.13\times10^{-16}$，占据梯度协变误差为 $1.76\times10^{-16}$。定态残差为 $7.45\times10^{-13}$ Ha。位移从 $10^{-2}$ 到 $10^{-4}$ bohr 时，力最大误差从 $6.66\times10^{-6}$ 到 $6.37\times10^{-10}$ eV/Å。同一细差分下删去场的 k 度量项、link 项和 Hubbard 投影子导数，最大误差分别为 $5.21\times10^{-2}$、$9.01\times10^{-6}$ 和 $4.66\times10^{-1}$ eV/Å。独立环相位方向导数差在 `9→39` k 点上从 $3.31\times10^{-4}$ 降至 $2.86\times10^{-5}$ Ha。独立的 C++11 编译运行同样通过 9/9 项。

以下命令可复现聚焦测试。

```sh
cmake --build <build> --target MODULE_LCAO_imag_time_hybrid_test
ctest --test-dir <build> -R '^MODULE_LCAO_imag_time_hybrid_test$' --output-on-failure
```

## 生产入口所需工作

- `td_pot_hybrid.cpp:213–242` 给出 `tmp_r - dR*S` 和 Ha 到 Ry 系数，`contributeHk()` 为空。现有实现将其累加到 RT 容器。静场调用须暴露同约定 AO 块和原子导数，固定在一个 Ha/Ry 接口完成换算。
- `unk_overlap_lcao.cpp:1565–1634` 构造内部 Berry AO 矩阵，当前相位为一阶或二阶 Taylor 近似。静场适配须同时提供实际 $B$、$\partial_R B$、跨边界相位和误差对照。将区域宽度或 k 步长减小后再对照完整相位积分可判断近似是否满足力精度。
- `force_stress_lcao.cpp:328–355` 的 `td_stype=2` 路径使用 RT 端点的重叠力及相位修饰 DMR。静场必须接上上述定态约束导数和独立的 DFT+U 投影子力，普通静态 overlap 力和 RT 端点 overlap 力不能重复叠加。
- 新模块进入 LCAO 构建和单测，当前没有 INPUT 或 `ESolver` 调用入口、生产密度/占据回写和 MPI 布局适配。真实体系还须执行蓝图 §3.5 的多观测量连续收敛验收以及分布式、无场 SCF、有限场总力对照。使用真实 AO 数据完成这些检查后，才能进行无慢升场的 RT 续算接缝测试。

## 真实 NAO 二阶重叠导数

跨 k 矩阵复用 `unkOverlap_lcao::prepare_midmatrix_pblas` 的二阶 Taylor kernel。令当前相邻边 $\mathbf q=\mathbf k_R-\mathbf k_L$ 按未折回的右端确定，并使用左 AO 为矩原点，$P=S-i\mathbf q\cdot T-\mathbf q^\top Q\mathbf q/2$。每个晶格像的固定晶胞原子导数为

$$
\partial_{I\alpha} B_{ijR}=e^{i\theta_{ijR}}
\big[(\delta_{Ij}-\delta_{Ii})\partial_{\Delta_\alpha}P
 -i\delta_{Ii}q_\alpha P\big].
$$

同一原子的平移像只有左中心相位导数。位移单位为 bohr。`Orb11` 和 `Orb21` 的静场接口直接对矩值所用的径向三次插值求导，沿用旧 `cal_grad_overlap` 的调用继续使用原梯度表。插值节点的导数可能不连续，做收敛检验时应记录位移是否跨越节点。

使用真实 `H_gga_8au_60Ry_2s1p.orb` 轨道生成两原子 S/T/Q 矩。二阶 spinor AO 跨 k 矩阵在原子坐标加减位移后重新积分，遍历六个坐标及全部矩阵元素。1 和 4 MPI 的聚焦 CTest 都通过，每个 rank 各 13 项。中心差分步长由 $10^{-3}$ 降到 $10^{-4}$ bohr 时，最大导数误差由 $1.23835\times10^{-7}$ 降到 $7.77056\times10^{-10}$ bohr$^{-1}$，最大导数幅值为 $0.300474$ bohr$^{-1}$。两原子共同平移只留整体相位因子的导数，右端折回前后的 AO 矩阵一致。测试使用 `lcao_rmax=18` bohr，为该轨道的两中心最大间距 $16$ bohr 及插值缓冲留出空间。这个测试验证实际 NAO 积分及矩阵导数，材料总力仍需在 SCF 驱动中核对。

## 真实自旋 SCF 与静场力入口

`shg_imag_time=1` 在普通自旋 SCF 收敛后进入静场变分流程。`shg_imag_field` 指定三个 Cartesian 场分量，单位为 Ha 原子制。首个接口使用同一 MPI k pool 上的分布式 H/S 与 AO 链，在各 rank 重建全网格稠密块。每次试探波函数通过 `dm_from_psi`、`cal_dmr`、实际 FFT 网格与势重建生产 DMR、Hartree、XC 和在位 Hubbard 势。线搜索以带能同时加回相应的能量修正。谱预条件器只改下降方向，残差仍按原始重叠度量计算。

静场总力使用生产短程和非局域力、SOC 和 DFT+U 力。重叠力读入由定态乘子构造的 $C\Lambda C^\dagger$，场力再补 AO 偶极、k 度量、跨 k 链和离子项。`SHG_IMAG_FORCE_RY_BOHR` 记录未做漂移平移的最终返回力。`eig_occ.txt` 中保留的是用于起步的母 SCF 谱。

局部 2 MPI 验证采用 Dojo FR Si₂、PBE+SOC、$U_{\mathrm{eff}}=1.0$ eV、`gga_grad=2` 和 `3×3×3` 全 k 网格。零场 SCF 在 21 次迭代收敛。虚时接管处的能量为 $-8.378628170596876$ Ha，轨道残差为 $5.54\times10^{-12}$ Ha，第二原子的原始 z 力为 $-0.002737227180801197$ Ry/bohr。能量及该力分量复现普通 SCF。测试二进制及源树身份保存在局部作业回执中。

在 `[001]` 的 $0.02$ V/Å 上，使用相同离散目标，对真实占据切向方向以 $10^{-5}$ 中心差分。切向解析导数为 $0.01204287104926176$ Ha，差分为 $0.01204287434219964$ Ha。此检查覆盖该方向上的实际能量与轨道梯度，有限场定态总力仍依赖重弛豫位移对照。
