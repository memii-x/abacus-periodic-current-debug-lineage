# ABACUS SOC reduced fixed-frame RT-TDDFT：实现目标与开发规范

**源码基线：** `3dfda6cf2f36e4bf58810d5187514d5c7bef2fca`
**仓库：** https://github.com/memii-x/abacus-periodic-current-debug-lineage
**目标：** 在现有 ABACUS CPU LCAO `td_stype=2` 保场 fixed-frame RT-TDDFT 框架中，实现全相对论 SOC 的旋量传播、空间幺正子群 k 星约化、自洽电荷/磁化反馈及物理观测量；保证 reduced-k 与同一离散方程下的 full-k 结果一致，并提供可复现的正确性测试和性能数据。

本文以指定 commit 的源码审计为实现依据。代码约定、矩阵方向、单位和时层均按该 commit 描述。实现范围为固定离子、均匀时变电场、无外磁场、绝缘体、全相对论赝势、共用同一套空间 AO 的二分量旋量。先闭合自洽半局域泛函路径，并将 HSE/EXX 纳入后续完整实现路径。

---

## 1. 最终交付目标

完成一个可用的 SOC reduced fixed-frame RT-TDDFT 路径，具备以下能力：

1. 以现有空间 AO sewing、k 星路由、Bloch 相位和固定规范为基础，建立与 ABACUS 现有存储方向一致的旋量 sewing。
2. 在共用空间 AO 的 spin-fast 旋量基中，保持现有 fixed-frame 的有限场变换、连接项、CN 左右矩阵、历史矩阵处理和端点正交化约定。
3. 复用现有 fully relativistic SOC 非局域赝势核及 `td_stype=2` 的实空间折叠/有限场处理。
4. 建立 spinor WFC、DMK、DMR 的完整数据流，恢复电荷密度和三个磁化分量，并将其反馈到同一个自洽非共线 Hxc 势。
5. 将 SOC 旋量 k 星约化接入实时传播，并保证代表点权重、成员点恢复、分布式 WFC/DMK 和实空间密度累加一致。
6. 将接受端点的旋量状态接入电流、Berry 极化和力等物理量消费者。
7. 提供 full-k/reduced-k 的单步、短轨迹、观测量一致性测试，以及逐阶段性能基准。
8. 在半局域路径完成后，将旋量密度、交换算符、k 星约化及 fixed-frame 约定扩展到 HSE/EXX。

## 2. 全局数据布局与符号约定

### 2.1 旋量 AO 排列

空间 AO 数为 \(N\)。采用 AO 优先、自旋 spin-fast 排列：

\[
i(\mu,s)=2\mu+s,\qquad s=0,1,
\]

\[
C\in\mathbb C^{2N\times n_{\rm occ}}.
\]

一个旋量矩阵的元素写作 \(H_{\mu s,\nu s'}\)。同一空间 AO 的两个自旋分量共用空间基函数，因此：

\[
S_{\rm spin}=S_{\rm AO}\otimes I_2.
\]

哈密顿量具有一般非共线结构：

\[
H=H_0\otimes I_2+
H_x\otimes\sigma_x+
H_y\otimes\sigma_y+
H_z\otimes\sigma_z.
\]

实现中必须统一 spin-fast 索引、分布式行列坐标、tile 索引和投影子内部索引。投影子存储的自旋块顺序与全局 AO 的 spin-fast 布局是两个不同层次，转换必须显式处理。

### 2.2 物理密度矩阵与内部 DMK

物理密度矩阵：

\[
P=CWC^\dagger.
\]

实时代码内部存储：

\[
Q=\bar CWC^T=P^*.
\]

其中 \(W\) 已包含代表点星权重；恢复成员点时按星大小 \(m_r\) 分配。不能将 \(P\) 与 \(Q\) 的复共轭方向混用。

### 2.3 源码方向的 sewing 定义

ABACUS 的空间矩阵 \(M_0\) 按成员到代表的操作方向存储；WFC 恢复从代表到成员，实际左乘存储矩阵的共轭转置。

普通 SOC 的 `cal_Ms_impl` 已调用 `SpinRotation::so3_to_su2`，自旋矩阵存储为 \(U_g\)，行是映射后原子/自旋，列是原原子/自旋。统一定义：

\[
M_{r\leftarrow f}^{\rm SOC}=M_0\otimes U_g,
\]

\[
\boxed{
B_{f\leftarrow r}^{\rm SOC}
=(M_{r\leftarrow f}^{\rm SOC})^\dagger
=M_0^\dagger\otimes U_g^\dagger.
}
\]

代表点 WFC 恢复：

\[
\boxed{C_f=(M_0^\dagger\otimes U_g^\dagger)C_r.}
\]

因此，存储时使用 \(U_g\)，恢复 WFC 时使用 \(U_g^\dagger\)。不得把两者的方向混为一谈。

空间 AO sewing 的相位、原子映射、实球谐旋转及周期像完全继承现有 \(M_0\) 构造，不另建一套 Bloch 规范。

---

## 3. 空间群、k 路由与双群 sewing

### 3.1 继承的空间约定

使用行向量分数坐标：

\[
\mathbf x'=\mathbf xR_g+\mathbf t_g.
\]

倒格分数坐标操作：

\[
K_g=R_g^{-T}.
\]

源码的星映射按成员点乘操作匹配代表点：

\[
\mathbf k_fK_g=\mathbf k_r+\mathbf G_{\rm map}.
\]

从代表点恢复成员点时，使用逆路由：

\[
\mathbf k_rK_g^{-1}=\mathbf k_f+\mathbf G_{\rm rec}.
\]

实际 AO 中心的返回晶格向量：

\[
\mathbf L_{g,a}
=\operatorname{round}
(\mathbf x_aR_g+\mathbf t_g-\mathbf x_{g(a)}).
\]

现有正号 Bloch 和式下，空间 sewing 元素为：

\[
[M_0(\mathbf k_r,g)]_{g(a),m;\,a,m'}
=
e^{-i2\pi\mathbf k_r\cdot\mathbf L_{g,a}}
[T_l(g)]_{mm'}.
\]

相位使用输出代表点 \(\mathbf k_r\)。整数 BZ 裹回、原子周期像和分数平移相位均由现有 \(M_0\) 路径处理。

### 3.2 SU(2) 提升与轴矢量

对笛卡尔正交空间操作 \(\mathcal R_g\)，自旋按轴矢量变换：

\[
R_g^{(s)}=\det(\mathcal R_g)\mathcal R_g.
\]

使用现有 `SpinRotation::so3_to_su2` 构造 \(U_g\)，并验证：

\[
U_g\sigma_jU_g^\dagger
=\sum_i(R_g^{(s)})_{ij}\sigma_i.
\]

反演的自旋旋转为单位矩阵；镜面操作使用轴矢量旋转对应的 SU(2) 提升。空间轨道部分的反演宇称仍由现有 \(T_l(g)\) 处理。

对恢复后的密度，若 \(C_f=U_g^\dagger C_r\)，则磁化向量满足：

\[
\mathbf m_f=(R_g^{(s)})^T\mathbf m_r.
\]

磁序初态还必须满足磁矩原子映射和实际保场子群条件。应与现有 `analyze_magnetic_group_nspin4` 的磁矩映射检查及 `field_symmetry` 保场操作取交。

### 3.3 双群乘法和相位

对按实际输出 k frame 选取的 sewing 矩阵，检查：

\[
M_0(\mathbf k_2,r)M_0(\mathbf k_1,l)
=
e^{-i2\pi\mathbf k_2\cdot\Delta\mathbf t}
M_0(\mathbf k_2,g_{lr}),
\]

\[
\mathbf k_1\equiv\mathbf k_0K_l,\qquad
\mathbf k_2\equiv\mathbf k_1K_r,
\]

\[
\Delta\mathbf t=\mathbf t_lR_r+\mathbf t_r-\mathbf t_{lr}.
\]

旋量部分同时检查：

\[
U_rU_l=\eta_sU_{g_{lr}},\qquad \eta_s=\pm1.
\]

完整乘法因子：

\[
\boxed{
\omega(\mathbf k_2)
=\eta_s e^{-i2\pi\mathbf k_2\cdot\Delta\mathbf t}.
}
\]

必须按输出 k frame 选取每一步矩阵，不得在不同 k frame 间重复使用同一块 sewing。

### 3.4 必须覆盖的 C3 与分数平移测试

使用源码审计中的非自逆 C3：

\[
R_g=K_g=
\begin{pmatrix}
0&1&0\\0&0&1\\1&0&0
\end{pmatrix},
\]

\[
q_0=(0.13,0.27,0.41),\quad
q_1=(1.41,0.13,0.27),\quad
q_2=(0.27,0.41,0.13).
\]

验证代表到成员的逆路由、整数裹回以及 \(g,g^2\) 对应的输出 k frame。

采用审计中的三中心 s 轨道和分数平移：

\[
\mathbf x_j=(j/3,j/3,j/3),\qquad
\mathbf t=(1/3,1/3,1/3),
\]

输入列的 return lattice 为 \((1,1,1)\)，空间三次组合产生整胞相位 \(z=e^{-i2\pi(0.81)}\)。验证：

\[
M_0(g)^3=zI,\qquad
U_g^3=-I,\qquad
(M_0\otimes U_g)^3=-zI.
\]

同时验证镜面、反演、滑移和一般低对称回退。

---

## 4. SOC fixed-frame 与 CN 传播

### 4.1 规范变换

采用：

\[
D_A(\mu,\mu)=e^{+i\mathbf A\cdot\boldsymbol\tau_{a(\mu)}},
\qquad
\mathcal D_A=D_A\otimes I_2.
\]

\(\mathbf A\) 为 Hartree 原子单位下的矢势，单位 bohr\(^{-1}\)；\(\boldsymbol\tau\) 为笛卡尔 AO 中心，单位 bohr。

定义：

\[
Y=\mathcal D_A^\dagger C,\qquad C=\mathcal D_AY.
\]

旋量 fixed-frame sewing：

\[
\boxed{
Y_f=(M_0^\dagger\otimes U_g^\dagger)Y_r.
}
\]

### 4.2 连接项与单位

采用：

\[
\dot{\mathbf A}=-\mathbf E_{\rm Ha}.
\]

定义：

\[
(V_E)_{\mu\mu}=2\mathbf E_{\rm Ha}\cdot\boldsymbol\tau_{a(\mu)},
\qquad
\mathcal V_E=V_E\otimes I_2.
\]

其中 \(V_E\) 已含 Ha 到 Ry 的因子 2，数值按 Ry 表示；\(H\) 按 Ry 表示；时间步 \(h\) 按原子时间表示。输入电场由 V/Å 转换到 Ha/(e·bohr)，时间由 fs 转换到原子时间。

最终公式：

\[
\boxed{
S_Y=\mathcal D_A^\dagger S^s\mathcal D_A,
}
\]

\[
\boxed{
H_Y^{\rm Ry}
=\mathcal D_A^\dagger H^{s,\rm Ry}\mathcal D_A
-S_Y\mathcal V_E.
}
\]

连接项必须按右乘 \(S_YV_E\) 实现，不能交换成 \(V_ES_Y\)。一般 \(H_Y\) 不要求为普通厄米矩阵；应保持源码的矩阵乘法方向。

### 4.3 历史/当前矩阵的共同传播相位

每个时间步定义：

\[
A_p=(A_L+A_R)/2.
\]

历史实空间 H/S 和当前 SCF 实空间 H/S 都分别在同一个 \(A_p\) 下折叠和变换。连接项分别使用：

\[
E_L=E(t_n),\qquad E_R=E(t_{n+1}).
\]

然后对已经变换的两套矩阵分别做算术平均：

\[
\bar H_Y=\tfrac12[H_{Y,L}(A_p,E_L)+H_{Y,R}(A_p,E_R)],
\]

\[
\bar S_Y=\tfrac12[S_{Y,L}(A_p)+S_{Y,R}(A_p)].
\]

CN：

\[
L_{\rm CN}=\bar S_Y+i(h/4)\bar H_Y^{\rm Ry},
\]

\[
R_{\rm CN}=\bar S_Y-i(h/4)\bar H_Y^{\rm Ry},
\]

\[
\boxed{
L_{\rm CN}Y_*
=R_{\rm CN}D_{A_L}^\dagger C_n.
}
\]

\(h/4\) 同时包含 CN 半步因子和 Ry 到 Ha 的换算。传播器的左右矩阵公式与求解器接口保持现有实现。

### 4.4 到达端点正交化与物理系数

到达端点：

\[
A_R=A_L-\int_{t_n}^{t_{n+1}}E(t)\,dt.
\]

使用到达端点 overlap：

\[
S_Y(A_R)=\mathcal D_{A_R}^\dagger S^s(A_R)\mathcal D_{A_R}.
\]

占据 Gram：

\[
G_{\rm occ}=Y_*^\dagger S_Y(A_R)Y_*.
\]

调用现有等权/带权占据子空间正交化算法，右乘其修正矩阵 \(T\)：

\[
Y_{\rm orth}=Y_*T.
\]

恢复物理系数：

\[
\boxed{
C_{n+1}=\mathcal D_{A_R}Y_*T.
}
\]

所有接受端点物理量使用 \(A_R\) 下的物理 \(C_{n+1}\)、H/S 和相应 DMK。端点正交化必须保留现有带权 SVD 处理规则。

---

## 5. 全相对论非局域 SOC 赝势与电流

### 5.1 已有静态 SOC 算子复用

指定 commit 已具备以下 SOC 非局域核构造链：

- UPF `has_so`、`PP_RELBETA`、`PP_DIJ` 读取；
- `setup_nonlocal.cpp` 的 SOC 系数构造；
- `soc.cpp` 中两侧球谐/旋量系数乘法；
- `atom_pseudo.cpp` 中四个自旋块存储；
- `Nonlocal::calculate_HR` 和 `cal_HR_IJR` 的 AO–投影子积分及实空间非局域矩阵。

静态核可写为：

\[
D^a_{ps,p's'}
=d^{\rm ion}_{pp'}
\sum_M c_{pms}^{M}\overline{c_{p'm's'}^{M}},
\]

\[
[V_{\rm NL}(R)]_{\mu s,\nu s'}
=
\sum_{a,T,p,p'}
\langle\mu|\beta_{ap,T}\rangle
D^a_{ps,p's'}
\langle\beta_{ap',T}|\nu\rangle.
\]

固定几何下的投影子、两中心积分、静态 \(D\) 和 \(V_{\rm NL}(R)\) 复用现有缓存。

### 5.2 `td_stype=2` 有限场折叠

沿用现有 sHG 实空间折叠：

\[
V_{\rm NL}^s(k,A)
=
\sum_R
e^{+i2\pi k\cdot R}
e^{+iA\cdot R_{\rm bohr}}
V_{\rm NL}(R).
\]

随后通过固定规范：

\[
V_{\rm NL,Y}
=\mathcal D_A^\dagger V_{\rm NL}^s\mathcal D_A.
\]

AO 中心相位由 \(\mathcal D_A\) 处理；实空间晶胞平移相位由现有 `TD_info` / `folding_HR_td` 处理。保持这两层分工，避免重复添加连续核相位。

`td_stype=1` 的 `TDNonlocal` 使用随 A 变化的 AO–β 投影积分，属于另一条速度规范链，应保留其独立语义。

### 5.3 电流

现有两种电流都包含非局域贡献。

`out_current=1` 的非局域速度块：

\[
v_{\alpha,\rm NL}(R)
=-\frac{i}{2}[r_\alpha,V_{\rm NL}^{\rm Ry}]_R.
\]

将空间位置矩阵扩展为自旋单位阵结构，与 SOC 四自旋块非局域核组合后形成旋量速度矩阵。

`out_current=2` 的矩阵公式：

\[
\boxed{
\mathcal V_\alpha=
\partial_\alpha H+
iHS^{-1}r_\alpha
-ir_\alpha S^{-1}H
-HS^{-1}\partial_\alpha S.
}
\]

完整 SOC H 中已包含非局域 SOC 项，因此其导数和矩阵乘积均需在旋量维度执行。H 用 Ry，速度矩阵用 Ry·bohr；沿用现有电子电荷、体积和输出单位约定。

接受端点的 H/S、DMK、WFC 和 A 必须来自同一 source version。实现并验证两种电流输出的旋量版本。

---

## 6. Spinor DMK/DMR 与自洽电荷/磁化反馈

### 6.1 旋量 DMK sewing

令：

\[
M_A=D_AM_0D_A^\dagger,\qquad
B_{f\leftarrow r}=M_A^\dagger\otimes U_g^\dagger.
\]

物理密度矩阵成员恢复：

\[
P_f=\frac1{m_r}
(M_A^\dagger\otimes U_g^\dagger)
P_r
(M_A\otimes U_g).
\]

内部 \(Q=P^*\) 的恢复公式：

\[
\boxed{
Q_f=
\frac1{m_r}
(M_A^T\otimes U_g^T)
Q_r
(\bar M_A\otimes\bar U_g).
}
\]

该式在 \(U_g=I_2\) 时严格退化为现有：

\[
Q_f=\frac1{m_r}M_A^TQ_r\bar M_A.
\]

恢复 WFC 不乘星权重；DMK/DMR 的成员贡献按星大小分配，代表点 \(W\) 已含星权重。

### 6.2 四个实空间分量

对物理密度矩阵 \(P\)，定义自旋块：

\[
P_{\mu\nu}^{(s)}
=
\begin{pmatrix}
P_{\mu\uparrow,\nu\uparrow}&P_{\mu\uparrow,\nu\downarrow}\\
P_{\mu\downarrow,\nu\uparrow}&P_{\mu\downarrow,\nu\downarrow}
\end{pmatrix}.
\]

\[
\rho(\mathbf r)
=\sum_{\mu\nu}\phi_\mu\phi_\nu^*
\operatorname{Tr}_s P_{\mu\nu}^{(s)},
\]

\[
m_i(\mathbf r)
=\sum_{\mu\nu}\phi_\mu\phi_\nu^*
\operatorname{Tr}_s[P_{\mu\nu}^{(s)}\sigma_i].
\]

显式分量：

\[
\rho=P_{\uparrow\uparrow}+P_{\downarrow\downarrow},
\]

\[
m_x=P_{\uparrow\downarrow}+P_{\downarrow\uparrow},
\]

\[
m_y=i(P_{\uparrow\downarrow}-P_{\downarrow\uparrow}),
\]

\[
m_z=P_{\uparrow\uparrow}-P_{\downarrow\downarrow}.
\]

内部 \(Q=P^*\) 对应：

\[
Q_0=Q_{\uparrow\uparrow}+Q_{\downarrow\downarrow},
\]

\[
Q_x=Q_{\uparrow\downarrow}+Q_{\downarrow\uparrow},
\]

\[
\boxed{Q_y=-i(Q_{\uparrow\downarrow}-Q_{\downarrow\uparrow}),}
\]

\[
Q_z=Q_{\uparrow\uparrow}-Q_{\downarrow\downarrow}.
\]

必须用纯 \(+y\) 自旋态测试 \(m_y\) 符号。

### 6.3 自洽势与对称性

非共线自洽势使用：

\[
V_{\rm Hxc}[\rho,\mathbf m]
=
V_0[\rho,\mathbf m]I_2+
\mathbf B_{\rm xc}[\rho,\mathbf m]\cdot\boldsymbol\sigma.
\]

每轮 SCF 从同一接受端点的 spinor DMK/DMR 构造 \(\rho,m_x,m_y,m_z\)，再构造标量和矢量势。初态磁序、外场保留的空间子群和传播后磁化的协变性均需检查。

对每个允许操作：

\[
\rho(g\mathbf r,t)=\rho(\mathbf r,t),
\]

\[
\mathbf m(g\mathbf r,t)
=R_g^{(s)}\mathbf m(\mathbf r,t).
\]

空间幺正操作必须同时保留完整驱动、初态和自洽解。第一阶段使用实际保留的空间幺正子群；磁序约束与保场子群取交。

### 6.4 建议的职责接口

可采用类或函数实现，但职责应明确：

- `SpinorDMK`：一个旋量 k 槽的四个复数自旋块；
- `SpinorSewing`：代表到成员的旋量 sewing；
- `SpinorDMR`：\(\rho,m_x,m_y,m_z\) 的网格表示；
- `SpinorDensityAccumulator`：星权重、k 星贡献和通信；
- `NoncollinearHxc`：四分量自洽势；
- `AcceptedSpinorState`：同一接受端点的 WFC、DMK、DMR、H/S 和 A。

现有普通 `dmr_k.cpp` 有 SOC 分支；实时 `dmr_td.cpp` 流式恢复入口和接受态电流密度检查仍有 `nspin=4` 断点，需要扩展到 spinor RT 数据流。

---

## 7. Berry link 与极化

### 7.1 跨 k 空间 AO 核

复用现有 `unkOverlap_lcao` 的空间积分、位置矩、Taylor 展开和相位缓存。

现有空间核：

\[
K_{\mu\nu}(k_L,k_R;A_R)
=
\sum_R
e^{i[
\mathbf K_R\cdot R_{\rm bohr}
-\mathbf q\cdot\tau_\mu
+\mathbf A_R\cdot R_{\rm bohr}
]}
\mathcal I_{\mu\nu}^{R}(\mathbf q),
\]

\[
\mathcal I_{\mu\nu}^{R}
=s_{\mu\nu}^{R}
-i\mathbf q\cdot\mathbf m_{\mu\nu}^{R}
-\tfrac12\mathbf q^TT_{\mu\nu}^{R}\mathbf q.
\]

三类相位符号固定为：

- 右 k 与晶胞平移：正号；
- \(\mathbf q\) 与左 AO 中心：负号；
- 接受端点 \(A_R\) 与晶胞平移：正号。

旋量核：

\[
\boxed{K_{\rm spin}=K_{\rm spatial}\otimes I_2.}
\]

### 7.2 占据态 link

用接受端点完整旋量占据列：

\[
\boxed{
\mathcal U_{LR}
=C_{\rm occ,L}^\dagger
(K_{\rm spatial}\otimes I_2)
C_{\rm occ,R}.
}
\]

沿用现有两次 GEMM、分布式 LU 和 determinant 相位流程。实现真正的 spinor 占据列、`nspin=4` 占据分类和 `stringPhase` 计算分支。

SOC 下每条已占据旋量带按一个电子态计数，按实际占据权重和电子数口径处理，不沿用标量单自旋分支的额外简并因子。

### 7.3 BZ 闭合

最后一个 link 回到首 k 点时，右侧 WFC 取首点，但 \(\mathbf q\) 保持连续前向路径：

\[
\mathbf q\sim k_0+\mathbf G-k_{N-1}.
\]

复用现有 BZ 裹回与跨 k 积分相位；不重复乘独立的 \(e^{-i\mathbf G\cdot\mathbf r}\) 因子。

同一 k 的占据列右乘局部幺正矩阵 \(W_k\) 时：

\[
\mathcal U_{LR}\mapsto W_L^\dagger\mathcal U_{LR}W_R.
\]

闭弦 determinant 乘积应保持规范不变，且首点占据态在闭合处必须复用同一状态。

---

## 8. 物理观测量与接受端点状态

统一使用接受端点的物理状态：

\[
C_{n+1}=D_{A_R}Y_*T.
\]

每个消费者必须绑定同一 step、source version 和 \(A_R\)：

| 物理量 | 输入 |
|---|---|
| 电荷密度 | 接受端点 spinor DMK |
| 磁化密度 | 同一 DMK 的四个自旋块 |
| 电荷电流 | 接受端点 DMK、H/S、完整旋量速度算符 |
| Berry 极化 | 完整 k 串的接受端点旋量占据态及跨 k 核 |
| 离子力 | 接受端点物理密度、波函数和相应非局域导数 |

物理量采样可以遵循现有输出频率，但每次采样必须使用同一接受端点版本的数据。

---

## 9. 实施顺序与阶段验收

以下阶段构成完整交付路径，每阶段都应实现、测试并形成可复现记录。

### 阶段 1：旋量 sewing 与群结构

实现 spin-fast 的 \(M_0\otimes U_g\)、WFC 恢复共轭转置、k 路由、输出 k frame、双群乘法及磁化轴矢量映射。

验收：
- 无 SOC 极限退化到现有标量 sewing；
- 非自逆 C3 路由和三次双群符号正确；
- 分数平移、滑移、反演和镜面操作的组合相位正确；
- sewing 的矩阵方向与现有 `restore_unitary_wfc_full_order_impl` 一致。

### 阶段 2：SOC fixed-frame 与 CN

将 \(D_A,V_E,S_Y,H_Y\) 扩展到 spin-fast 旋量矩阵；历史和当前 H/S 共用 \(A_p\)；端点使用 \(A_R\) 正交化并恢复物理系数。

验收：
- 有限 A 下 S/H 协变；
- 连接项右乘方向正确；
- CN 左右矩阵和现有离散公式一致；
- 端点占据 Gram 和投影满足预期；
- 与同一 fixed-frame 下 full-k SOC 传播逐步对照。

### 阶段 3：SOC 非局域算子接入

复用现有 fully relativistic 静态 SOC 四自旋块和 `td_stype=2` 的实空间折叠/有限场路径，确认非局域项在旋量 H 中完整进入。

验收：
- 静态非局域 SOC 矩阵厄米性和自旋块正确；
- 有限场折叠与 fixed-frame 协变；
- H 中局域、非局域、SOC 和场连接项的来源可追踪；
- 电流算符包含非局域 SOC 贡献。

### 阶段 4：Spinor DMK/DMR 与自洽反馈

实现四自旋块 DMK 恢复、星权重、网格投影、\(\rho,\mathbf m\) 恢复及非共线 Hxc 反馈。

验收：
- \(P\) 与内部 \(Q=P^*\) 的公式一致；
- \(m_y\) 符号通过纯 \(+y\) 自旋测试；
- full-k/reduced-k 的 \(\rho,m_x,m_y,m_z\) 一致；
- SCF 势满足空间旋量协变；
- 自旋非对角块在有限场传播中保持正确。

### 阶段 5：SOC reduced-k 实时传播

将旋量 sewing 接入代表点传播、完整 k 星恢复、分布式 WFC/DMK/DMR 和每步自洽反馈。

验收：
- 同一 fixed-frame、同一离散传播器下 full-k 与 reduced-k 的单步 WFC、Gram、占据投影和 DMK/DMR 一致；
- 短轨迹中的电荷、磁化、SCF 势和电流一致；
- 一般低对称体系正确回退到完整 k 网格。

### 阶段 6：电流、Berry 极化和力

将接受端点 spinor state 接入两种电流、Berry link、BZ 闭合和力计算。

验收：
- `out_current=1` 和 `out_current=2` 均支持旋量；
- 与 full-k 的端点电流对照；
- Berry 普通 link、BZ 裹回 link 和一点弦均通过；
- full-k/reduced-k 极化变化一致；
- 力使用完整旋量密度和非局域导数。

### 阶段 7：性能优化与基准

在正确性路径上测量并优化：

1. SOC k 星约化；
2. Pauli 四分量批量矩阵操作；
3. 多右端传播和分解复用；
4. DMR 网格累加及 MPI 通信；
5. 静态 SOC、AO sewing、几何积分和 Berry 空间核缓存；
6. 可选双群不可约分块、守恒自旋分块和 Krylov 预条件器。

统一记录每轮 SCF 和每个 RT 时间步的：
- H/S 构造；
- 有限场折叠；
- CN 分解与求解；
- 占据正交化；
- DMK/DMR；
- Hxc；
- MPI 通信；
- 电流/Berry/力采样。

full-k 与 reduced-k 比较时，保持相同积分网格、占据、SCF 阈值、时间步、MPI/OMP 配置和输出采样。报告总 wall time、阶段 wall time、内存、通信量和数值误差。

### 阶段 8：HSE/EXX 扩展

将旋量 DMK、非共线交换算符、SOC k 星约化和 fixed-frame 接入现有 HSE/EXX 保场约化路径。检查自旋非对角交换项、跨 k 交换通信、ACE/低秩压缩误差和有限场协变性。

---

## 10. 必须保留的回归测试

| 类别 | 测试 |
|---|---|
| 基线退化 | SOC 关闭时与现有 scalar fixed-frame 一致 |
| 自旋方向 | \(+x,+y,+z\) 纯自旋态及一般复数混合态 |
| 双群 | C3 三次负号、镜面平方、反演、滑移组合 |
| Bloch 相位 | 非自逆 k 星、分数平移、BZ 裹回 |
| 有限场 | 非零 A/E 下 S/H sewing 协变 |
| CN | 共同 \(A_p\) 左右矩阵、端点 \(A_R\) Gram |
| 非局域 SOC | 四个自旋块、有限场折叠、速度贡献 |
| 密度 | \(P/Q\) 共轭、四分量 DMR、星权重 |
| 自洽 | \(\rho,\mathbf m\) 与 Hxc 协变 |
| full/reduced | 单步和短轨迹 WFC、DMK、DMR、H/S |
| 电流 | 两种输出定义的 full/reduced 对照 |
| Berry | 普通 link、BZ 边界 link、一点弦、闭弦规范不变性 |
| 回退 | 无有效对称操作时完整 k 传播 |

误差应分别报告绝对误差、相对误差、时间累计误差和物理守恒量漂移，并记录网格、矩阵分布、MPI/OMP、编译器和硬件环境。

---

## 11. 源码接口与审计定位

所有行号均对应指定 commit。

### Sewing 与对称性
- `source/source_cell/module_symmetry/symm_rotation_k.cpp`
  - `cal_Ms_impl`：L353–370
  - SOC spin-fast 块写入：L1523–1550
  - WFC 恢复 GEMM：L1141–1190
  - DMK 恢复 GEMM：L996–1036
  - sewing 矩阵存储：L419–433
- `source/source_cell/module_symmetry/symm_rot_spin.cpp`
  - proper part：L17–19
  - SU(2) 构造：L35–125
  - Pauli 变换：L128–167
- `source/source_cell/module_symmetry/field_symmetry.cpp`
  - 保场条件：L142–153
- `source/source_cell/module_symmetry/irreducible_sector.cpp`
  - return lattice：L65–108

### Fixed-frame 与传播
- `source/source_lcao/module_rt/fixed_sewing_frame.cpp`
  - 算子协变审计：L92–131
  - AO 中心相位：L186–243
  - 连接项：L218–237
  - 系数变换：L346–368
- `source/source_lcao/module_rt/evolve_psi.cpp`
  - 占据列打包：L284–321
  - 进 frame 和传播矩阵：L363–430
  - 端点 overlap：L399–413
  - 正交化与恢复：L472–515
- `source/source_lcao/module_rt/solve_propagation.cpp`：L15–78
- `source/source_lcao/module_rt/occupied_lowdin_parallel.cpp`：L317–417、L562–583
- `source/source_estate/module_pot/td_field_manager.cpp`：L63–72、L132–175、L253–264
- `source/source_esolver/esolver_ks_lcao_tddft.cpp`：L1381–1407、L1895–1937、L2404–2413

### SOC 非局域核与电流
- `source/source_lcao/setup_nonlocal.cpp`：L18–85、L127–170
- `source/source_pw/module_pwdft/soc.cpp`：L184–204
- `source/source_cell/atom_pseudo.cpp`：L71–106
- `source/source_lcao/module_operator_lcao/nonlocal.cpp`：L121–225、L234–325
- `source/source_lcao/module_rt/td_folding.cpp`：L15–33、L79–98
- `source/source_io/module_current/td_current_io_comm.cpp`：L353–567、L581–652、L786–804

### DMK/DMR
- `source/source_estate/module_dm/dmr_k.cpp`：L15–69
- `source/source_estate/module_dm/dmr_td.cpp`：L16–24
- `source/source_io/module_current/accepted_current_density.cpp`：L54–76

### Berry
- `source/source_io/module_unk/unk_overlap_lcao.cpp`：L680–815、L1139–1185、L1557–1623、L1690–1837
- `source/source_io/module_unk/berryphase.cpp`：L27–41、L63–256、L344–424、L596–642
- `source/source_io/module_unk/berryphase_lcao_moments.cpp`：L10–25
- `source/source_io/module_unk/berryphase_lcao_determinant.cpp`：L47–83

源码审计已提供独立小矩阵复算结果：C3 合成、spinor 三次负号、有限 A 的 S/H 协变、DMK 星权重、CN 两条矩阵路径、端点 Gram 和 Berry 裹回均达到约 \(10^{-15}\) 的代数残差。该结果属于 NumPy 小矩阵复算；指定 commit 尚未由本审计执行完整 ABACUS 编译或材料级 SOC full-k/reduced-k 运行。

---

## 12. 最终验收定义

项目完成的判据是：

1. SOC reduced fixed-frame 能在指定范围内完成自洽实时传播。
2. sewing、有限场 fixed-frame、CN、端点正交化和 SOC 非局域核全部遵守本文件约定。
3. spinor DMK/DMR 正确恢复 \(\rho,m_x,m_y,m_z\)，并进入非共线自洽势。
4. full-k 与 reduced-k 在同一离散方程下，对 WFC、占据投影、H/S、DMK/DMR、短轨迹、电流、Berry 极化和力给出一致结果。
5. 完整保留无 SOC 退化路径及一般低对称 full-k 回退。
6. 提供可复现的测试输入、误差报告、性能剖析和优化前后 wall-time 对比。
7. 将半局域实现扩展到 HSE/EXX 旋量实时路径，并提供相应交换算符与数值验证。

**最终目标：在不改变现有 fixed-frame 离散传播约定的前提下，使 ABACUS 的 LCAO RT-TDDFT 支持全相对论 SOC 的空间幺正子群约化、自洽旋量动力学和完整物理观测量，并获得可量化的实际加速。**
