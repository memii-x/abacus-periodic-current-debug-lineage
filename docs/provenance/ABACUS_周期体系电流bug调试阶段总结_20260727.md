# ABACUS 周期体系 RT-TDDFT 电流偏移 bug 调试阶段总结

**报告日期：** 2026-07-27  
**研究对象：** 周期性 MoS\(_2\)、LCAO RT-TDDFT、`out_current = 1`、sHG/erf 缓变场  
**阶段状态：** 已取得实质性修复；平台残余电流相对 legacy 版本降低约 **99.41%**，并实现电流与 Berry-phase 极化导数的高度一致。  

---

## 1. 执行摘要

本轮调试针对一个稳定可复现的数值异常：缓变场结束后，体系几乎没有真实激发，但周期体系的 `current_tot.txt` 仍出现随时间步缩小而降低的平台电流偏移。已有物理判断和时间步收敛性均表明，它不是实际激发后的物理残余电流，而主要是数值误差。

最终定位到波函数度量恢复链路中的两个连续问题：

1. **时间层不一致。** 传播得到的是端点 \(t_{n+1}\) 的系数 \(C_{n+1}\)，但 legacy 代码曾使用传播器内部的中点 overlap \(S_{n+1/2}\) 做归一化；后续密度、电流和 Berry 极化使用的却是端点基组及端点 overlap \(S_{n+1}\)。
2. **只恢复逐带范数，没有恢复带间正交。** legacy 归一化只使用
   \[
   D_{nn}=\frac{1}{\sqrt{\operatorname{Re}M_{nn}}},\qquad D_{mn}=0\;(m\ne n),
   \]
   其中 \(M=C^\dagger SC\)。这能把 \(M_{nn}\) 拉回 1，却不能消除 \(M_{mn}\;(m\ne n)\)。因此它是“逐列归一化”，不是严格的 \(S\)-正交化。

两层修复的定量效果如下。所有数据统一采用 0–2 fs 平均值作为基线、16–17.5 fs 平均值作为平台：

| 版本 | \(\Delta t\) (fs) | 平台 shift | shift / 电流峰值 | 相对上一级改善 |
|---|---:|---:|---:|---:|
| legacy：中点 \(S\) + 逐带归一化 | 0.01 | \(-2.2729\times10^{-8}\) | 8.617% | — |
| endpoint：端点 \(S\) + 逐带归一化 | 0.01 | \(-3.2764\times10^{-9}\) | 1.199% | 85.59% |
| full-band Löwdin：端点 \(S\) + 全带正交化 | 0.01 | \(-1.3416\times10^{-10}\) | 0.0485% | 相对 endpoint 再改善 95.91% |

full-band Löwdin 相对 legacy 的累计改善为

\[
1-\frac{1.3416\times10^{-10}}{2.2729\times10^{-8}}
=99.41\%.
\]

在更长的 15–25 fs 平台上，扣除零场基线后的平均电流为
\[
3.1754\times10^{-11},
\]
仅为主峰的 \(0.0115\%\)。此外，25 fs 全程中 \(J_y\) 与经过单位换算的 \(dP_y/dt\) 的相关系数达到 \(0.9999915\)，RMS 残差为峰值的 \(0.1266\%\)。

目前最合理的阶段结论是：

> 电流平台偏移的主导误差不是 `current1` 物理算符漏项，也不是单独的矢势时间层、简单密度平均或电流取中点问题，而是传播后波函数没有在**观测时刻的 AO 度量**下恢复完整的 \(S\)-正交约束。端点度量修复消除了第一层误差，全带 Löwdin 正交化进一步消除了非对角正交误差。

这一结果是强证据，但尚不能单凭一次算例宣称连续时间传播方程在所有体系和规范下已经绝对正确。仍需补充时间步收敛、时间反演/无场守恒和多体系回归，以量化正交约束恢复之后剩余的传播离散误差。不同正交化频率或约束保持积分器的对照可作为鲁棒性与成本优化测试，但不再作为判断是否应满足 \(M=I\) 的前置条件。

---

## 2. 版本控制与可复现性

### 2.1 科学母版

本轮正式计算没有使用官方 `2257279b` 源码树。所有科学结论均建立在下列正确谱系上：

关键功能提交及其设计文档的完整顺序为：

```text
服务器 f09748a + 用户未提交的 erf/sHG 定制源码
    └── f086efed74b382a84c41516667174f94ef84190c
        └── 69251a36b  current1 物理算符分项账本
            └── 16767e262  端点归一化 A/B 设计
                └── f20637dcb  端点 overlap 诊断
                    └── 43da3627e  端点 S 归一化修复
                        └── 05f42637a  占据分块诊断设计
                            └── 04a3a64af  占据分块 overlap 诊断
                                └── 5ef17b42c  全带 Löwdin 设计
                                    └── 2cab0f7cf  全 23 带 Löwdin 正交化
```

其中 `f086efe` 是服务器 `f09748a + 16 个 dirty 定制源码文件` 的已提交完整快照；16/16 个定制源码文件的 SHA-256 已核对一致。因此它是本轮 PBE+sHG+erf 计算的正式、稳定母版。

### 2.2 最终源码、二进制与任务

- 源码树：`/home/zya/opt/abacus-patched/current-overlap-metric-legacy-f086-20260726/source`
- 分支：`codex/current1-endpoint-normalization-f086-20260726`
- 最终提交：`2cab0f7cff3ea80300a9e5629fde7407318bfc83`
- 正式二进制：`/home/zya/opt/abacus-patched/current-overlap-metric-binaries-20260726/abacus_current1_fullband_lowdin_f086_2cab0f7cf`
- 二进制 SHA-256：`fcb6ab042926884888183dab9c38d27c1652f3d061eb9d9f5c6cd07a34eb1329`
- 正式任务：`/home/zya/abacus-runs/mos2-current1-fullband-lowdin-f086-dt0010-k1212x1-2500-20260726`
- 并行方式：2 MPI \(\times\) 6 OpenMP，共 12 个逻辑核心
- 物理时间：\(\Delta t=0.01\) fs，2500 步，25 fs
- 退出码：0
- 总运行时间：56 min 2 s

最终源码工作树干净，任务目录中保留 `RUN-PROVENANCE.md`、`exit.code`、输入文件、完整输出及二进制哈希。

---

## 3. 问题定义与最初判断

### 3.1 观测到的异常

在 erf 缓变场下，电场足够平滑，体系基本不应产生明显的真实激发。电流主峰随外场变化，但场结束后 `current_tot.txt` 的 \(J_y\) 没有回到零场基线，而是在负值处形成平台。

关键经验事实是：

- legacy 总电流的平台 shift 随 \(\Delta t\) 减小而明显减小；
- \(\Delta t=0.005\) fs 的 legacy shift 小于 \(\Delta t=0.01\) fs；
- 偏移在电流各物理分项中以相近趋势出现；
- 分子体系曾未出现同类偏移，但它走的是 gamma-only 路线，不能由此认定周期体系 \(R=0\) 分项出现偏移就是错误。

因此主假设从一开始就应是“时间离散或非正交 AO 度量处理误差”，而不是“存在真实稳态电流”。

### 3.2 需要区分的三个层次

调试过程中必须区分：

1. **传播状态是否正确：** \(C_{n+1}\) 是否满足端点的正交和粒子数约束；
2. **密度是否正确：** \(D=CFC^\dagger\) 是否由正确的状态和固定占据构造；
3. **电流算符是否正确：** `current1` 的梯度项、非局域赝势对易子项和实空间晶格平移求和是否完整。

单看总电流不能判断是哪一层出错，因此先建立可闭合的算符分项账本，再转向传播态的 overlap 度量。

---

## 4. 调试流程：从排除算符接线到定位波函数度量

### 4.1 建立 `current1` 物理算符分项账本

将总电流拆成

\[
\mathbf J
=\mathbf J_{\nabla,R=0}
+\mathbf J_{\nabla,R\ne0}
+\mathbf J_{\mathrm{V_{nl}},R=0}
+\mathbf J_{\mathrm{V_{nl}},R\ne0},
\]

并逐步输出：

- 梯度项 \(R=0\)；
- 梯度项 \(R\ne0\)；
- 非局域赝势对易子项 \(R=0\)；
- 非局域赝势对易子项 \(R\ne0\)；
- 两类小计、重构总电流、原总电流及 residual。

对应源码：

- `source/source_lcao/module_rt/velocity_op.h:18-22`：两类物理算符枚举；
- `source/source_lcao/module_rt/velocity_op.cpp:42-140`：非局域对易子容器；
- `source/source_lcao/module_rt/velocity_op.cpp:143-210`：梯度项容器；
- `source/source_io/module_current/td_current_io.cpp:128-171`：获取分项算符并构造分项累加器；
- `source/source_io/module_current/td_current_io.cpp:262-325`：由同一密度矩阵分别收缩各算符和 \(R\) 分块；
- `source/source_io/module_current/td_current_io.cpp:26-73`、`341-349`：写出 `current_tot_components.txt`。

代码中的收缩形式可概括为

\[
J_\alpha
=-\frac{1}{\Omega}
\sum_{\mathbf R,\mu\nu}
\operatorname{Re}\!\left[
D_{\nu\mu}(\mathbf R)\,
v_{\mu\nu,\alpha}(\mathbf R)
\right],
\]

其中速度算符进一步分为梯度项和 \([V_{\rm nl},r_\alpha]\) 项。程序实际通过实部和虚部分量完成等价收缩：

\[
\operatorname{Re}(D v)
=\operatorname{Re}D\,\operatorname{Re}v
-\operatorname{Im}D\,\operatorname{Im}v.
\]

结果显示：

- 分项重构总和与原 `current_tot.txt` 闭合，residual 低于约 \(10^{-21}\)；
- 平台偏移主要来自梯度项，但 \(R=0\) 与 \(R\ne0\) 均有同向贡献；
- 非局域项也有较小的同类偏移；
- 各项共同变化，不支持“漏了一条独立电流项”或“某个分项输出接错”的解释。

这一阶段排除了总电流组装错误，并为后续所有 A/B 提供了内部守恒账本。

### 4.2 排除的候选机制

#### A. 简单端点密度平均

尝试用相邻端点密度做简单平均后，\(\Delta t=0.01\) fs 的平台 shift 反而恶化约 19.78%。这说明仅对输出密度做算术平均并不能恢复传播态的几何约束，而且会混入两个不同时刻的状态。

#### B. 单独改变电流中的矢势时间层

只把电流算符中的 \(\mathbf A\) 从原时间层换成端点层，shift 只改善约 0.56%，主峰基本不变。因此单独的 \(\mathbf A\) 接线不是主因。

#### C. 相干中点波函数电流

保存相邻时刻波函数并构造相干中点电流后，平台 shift 只改善约 0.65%，主峰改变约 0.024%，两条曲线相关系数约 0.9999996。说明“电流应该取中点”不是主导误差。

#### D. \(R=0/R\ne0\) 分解

两块都出现偏移。结合 gamma-only 分子路线与周期多 \(k\) 点路线的差异，不能把 \(R=0\) 的偏移本身当作额外 bug，也不能只修 \(R\ne0\) 项。

这些反例共同把搜索范围收缩到：**传播后的系数、非正交 AO 度量以及相邻时间层之间的一致性。**

本轮主要假设的判别过程可压缩为：

| 假设 | 关键测试 | 结果 | 判定 |
|---|---|---|---|
| 总电流漏项/接线错误 | 梯度、非局域、\(R=0/R\ne0\) 分项闭合 | residual \(<10^{-21}\) | 排除 |
| 电流矢势时间层错误 | 只替换电流中的 \(\mathbf A\) | 仅改善约 0.56% | 非主因 |
| 电流应取相干中点 | 保存相邻波函数构造中点电流 | 仅改善约 0.65% | 非主因 |
| 密度应做端点平均 | 简单密度平均 A/B | shift 恶化 19.78% | 排除该实现 |
| 端点态使用了错误 overlap | 输出 \(C^\dagger S_{\rm end}C\)，改用 \(S_{\rm end}\) 归一化 | shift 改善 85.59% | 第一层根因坐实 |
| 逐带归一化遗漏非对角正交 | 输出全 \(M\) 与 OO/OU/UU；实施全带 Löwdin | 相对 endpoint 再改善 95.91% | 第二层根因获强证据 |

---

## 5. 数学原理：非正交 AO 基组中的正确约束

### 5.1 AO 系数、overlap 与正交条件

在非正交原子轨道基组中，

\[
|\psi_{n\mathbf k}\rangle
=\sum_\mu C_{\mu n}^{\mathbf k}|\phi_{\mu\mathbf k}\rangle,
\qquad
S_{\mu\nu}^{\mathbf k}
=\langle\phi_{\mu\mathbf k}|\phi_{\nu\mathbf k}\rangle.
\]

轨道的物理内积不是 \(C^\dagger C\)，而是

\[
M^{\mathbf k}
=(C^{\mathbf k})^\dagger S^{\mathbf k} C^{\mathbf k}.
\]

一组独立的正交 Kohn–Sham 轨道必须满足

\[
M^{\mathbf k}=I.
\]

这同时包含两类条件：

\[
M_{nn}=1
\quad\text{和}\quad
M_{mn}=0\;(m\ne n).
\]

因此“每条带的范数都是 1”只是必要条件，不是充分条件。

### 5.2 密度矩阵与粒子数

设占据矩阵

\[
F=\operatorname{diag}(f_1,f_2,\ldots,f_{N_b}),
\]

AO 表示下的密度矩阵为

\[
D=CFC^\dagger.
\]

粒子数由非正交度量下的迹给出：

\[
N_e=\operatorname{Tr}(DS)
=\operatorname{Tr}(FC^\dagger SC)
=\operatorname{Tr}(FM).
\]

当 \(M=I\) 时，

\[
N_e=\operatorname{Tr}F.
\]

这解释了为什么只监测电荷或 \(\operatorname{Tr}(FM)\) 还不够：对角元可能已被恢复，使总粒子数看上去稳定，但 \(M_{mn}\ne0\) 仍表示不同轨道之间不正交，并可能污染对非正交误差敏感的电流。

### 5.3 离散传播与端点度量

传播器使用中点 Hamiltonian/overlap 构造离散传播算符是合理的时间积分策略。令未经修正的端点系数为 \(\widetilde C_{n+1}\)。无论传播器内部使用何种中点近似，端点物理态都应满足

\[
C_{n+1}^\dagger S_{n+1} C_{n+1}=I.
\]

legacy 流程中，传播器内部的 `Stmp` 可能已是中点量 \(S_{n+1/2}\)，但同一个 `Stmp` 又被送入归一化。于是实际强制的是

\[
C_{n+1}^\dagger S_{n+1/2}C_{n+1}\approx I,
\]

而不是观测所需的端点条件。

定义

\[
M_m=\widetilde C^\dagger S_{n+1/2}\widetilde C,\qquad
M_e=\widetilde C^\dagger S_{n+1}\widetilde C.
\]

若用中点对角缩放 \(D_m\) 修正，

\[
C'=\widetilde C D_m,\qquad
(D_m)_{nn}=(M_m)_{nn}^{-1/2},
\]

则端点度量为

\[
\begin{aligned}
(C')^\dagger S_{n+1}C'
&=D_m^\dagger M_eD_m\\
&=D_m^\dagger M_mD_m
 +D_m^\dagger(M_e-M_m)D_m.
\end{aligned}
\]

第一项本身仍保留 \(M_m\) 的非对角元，第二项则是中点与端点度量不一致引入的误差。因此 legacy 流程同时存在“错误时间层”和“只修对角元”两类残差。

端点修复位于：

- `source/source_lcao/module_rt/evolve_psi.cpp:69-100`：生成端点波函数；
- `source/source_lcao/module_rt/evolve_psi.cpp:104-107`：改为将端点 `s_mat.p` 传给 `norm_psi`；
- 提交：`43da3627e`。

修复后，对角误差降到约 \(10^{-15}\)，平台 shift 下降 85.59%，直接证实时间层不一致是主误差之一。

### 5.4 legacy 逐带归一化为什么不能消除非对角误差

legacy 代码把 \(M\) 改写为纯对角缩放矩阵：

\[
D=\operatorname{diag}\!\left(
\frac{1}{\sqrt{\operatorname{Re}M_{11}}},
\ldots,
\frac{1}{\sqrt{\operatorname{Re}M_{N_bN_b}}}
\right),
\]

再执行

\[
C'=CD.
\]

于是

\[
M'=D^\dagger MD.
\]

其对角元满足 \(M'_{nn}\approx1\)，但对角外元素为

\[
M'_{mn}
=\frac{M_{mn}}
{\sqrt{\operatorname{Re}M_{mm}\operatorname{Re}M_{nn}}},
\qquad m\ne n,
\]

并不会变为零。

旧实现可在提交 `43da3627e` 的
`source/source_lcao/module_rt/norm_psi.cpp:212-270` 中追溯：原矩阵的非对角元被设为零，含义只是“不使用它们构造修正矩阵”，并不是把物理波函数的非对角 overlap 真正消掉。

端点版本实测的最大非对角误差仍达到约

\[
\max_{m\ne n}|M_{mn}|\approx2.91\times10^{-4}.
\]

因此“对角已经恢复到机器精度”与“轨道已经严格正交”是两个完全不同的结论。

### 5.5 为什么能量/密度看似收敛，电流仍可能有明显偏移

初始 SCF 的能量或密度收敛，解决的是给定 Hamiltonian 与密度之间的自洽问题；RT 内循环的收敛解决的是当前电子步的时变 Hamiltonian 与传播密度之间的自洽问题。它们不能自动替代

\[
C^\dagger SC=I
\]

这一独立的几何约束。更合适的做法不是把最大非对角元与能量阈值二选一，而是：

- 用能量/密度 residual 判断自洽迭代；
- 把 \(M=I\) 当作每次传播后必须满足的不变量；
- 用 \(\max|M_{nn}-1|\) 和 \(\max|M_{mn}|\) 作为硬验证条件。

若写成 \(C\rightarrow C+\delta C\)，一阶电流误差为

\[
\delta J_\alpha
\simeq
\operatorname{Tr}\!\left[
F\left(
\delta C^\dagger v_\alpha C+
C^\dagger v_\alpha\delta C
\right)
\right].
\]

总电荷只约束 \(\operatorname{Tr}(FM)\)，许多非对角误差会在迹中消失；局域密度也可能因空间积分和带求和而表现稳定。电流则含有复相位、梯度、非局域对易子和不同实空间平移项，常由较大分项相加或相消得到，因此对小的相干非正交误差更敏感。Berry 极化再做时间差分时，某些随时间累积的相位误差还会被 \(1/\Delta t\) 放大。这解释了为何密度或 \(\Delta P/\Delta t\) 的平台变化可以很小，而电流 shift 仍足以被观察到。

---

## 6. 第二层修复：全带对称 Löwdin 正交化

### 6.1 算法

对 Hermitian 正定的

\[
M=C^\dagger SC
\]

作本征分解

\[
M=U\Lambda U^\dagger,
\qquad \Lambda_i>0.
\]

构造对称逆平方根

\[
X=M^{-1/2}
=U\Lambda^{-1/2}U^\dagger,
\]

并修正系数

\[
C'=CX.
\]

则

\[
\begin{aligned}
(C')^\dagger SC'
&=X^\dagger C^\dagger SCX\\
&=M^{-1/2}MM^{-1/2}\\
&=I.
\end{aligned}
\]

实现中先显式 Hermitize \(M\)，再使用 `zheev` 求解；若
\[
\lambda_{\min}\le10^{-12}
\]
或出现非有限值则立即中止。修正后重新计算 \(C'^\dagger SC'\)，对角和非对角最大误差任一超过 \(10^{-10}\) 同样中止。

### 6.2 为什么选择对称 Löwdin

令

\[
A=S^{1/2}C,\qquad A^\dagger A=M.
\]

对 \(A\) 做极分解，

\[
A=Q\,M^{1/2},
\]

则最近的列正交矩阵是

\[
Q=A M^{-1/2}.
\]

返回 AO 表示即

\[
C'=S^{-1/2}Q
=CM^{-1/2}.
\]

因此对称 Löwdin 不是任意地“重做一套轨道”，而是在 \(S\) 度量下把当前整组轨道投影到最近的正交 frame。只要 \(M\) 正定，\(X\) 可逆，故

\[
\operatorname{Range}(CX)=\operatorname{Range}(C),
\]

完整 23 带张成的子空间没有改变。

### 6.3 与占据数、未占据轨道的关系

需要明确：

- \(C_{\mu n}\) 是第 \(n\) 条轨道在所有 AO 基函数上的展开系数；
- “未占据”表示 \(f_n=0\)，不表示该列 \(C_{\mu n}=0\)；
- 初始 SCF 在所有 \(k\) 点完成本征求解后，根据能量计算 `wg`；
- RT 传播中正常路径不重新按瞬时能量分配占据，物理激发由已占据轨道随时间演化来表示。

对应源码：

- `source/source_hsolver/hsolver_lcao.cpp:72-100`：逐 \(k\) 点求本征对并调用 `calculate_weights`；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:386-411`：初始 SCF 中正交化后重建密度；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:820-846`：RT 阶段沿用 `wg` 构造密度，没有正常的瞬时重新占据步骤；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:690-706`：诊断中明确按初始 `wg` 划分 OO、OU、UU 块。

全带修正后

\[
D'=C'FC'^\dagger
=CXFX^\dagger C^\dagger.
\]

一般情况下 \(D'\ne D\)，因为 \(X\) 可能含有初始占据—零权重块，且

\[
XFX^\dagger\ne F.
\]

但电子数严格保持：

\[
\operatorname{Tr}(D'S)
=\operatorname{Tr}(FX^\dagger MX)
=\operatorname{Tr}F.
\]

也可以把 \(XFX^\dagger\) 形式上记成一个“有效 \(F\)”，但这只是在密度公式中的代数重写。若只改 \(F\) 而不改 \(C\)，传播态本身仍不满足 \(C^\dagger SC=I\)，后续直接使用 \(C\) 的能量、电流、Berry 相位和下一步传播仍会看到不正交 frame，因此不能替代对波函数的修正。

全 23 带子空间不变，并不在纯代数意义上保证最初 13 条占据列单独张成的子空间逐列不变；但这一事实不能被直接解释为“不物理的占据—未占据混合”。修正前的 \(C\) 已经违反精确的等时约束 \(C^\dagger SC=I\)，而程序使用的 \(D=CFC^\dagger\)、能量、电流、Berry 相位和下一步传播公式都以正交轨道 frame 为前提，因此 \(D_{\rm before}\) 不是具有优先正确性的另一套物理解，不能把 \(D'\ne D_{\rm before}\) 本身当作 Löwdin 引入物理误差的证据。

当前实现也不是在传播完成后仅为观测量做一次事后投影：初始 SCF 的每次迭代均在广义本征求解后正交化并以 \(C'\) 重建密度；RT 的每次自洽迭代均在传播后正交化，再以同一个 \(C'\) 构造密度、Hamiltonian 和下一次传播。它求解的是始终位于 \(M=I\) 约束面上的闭环自洽轨迹。初始 SCF 的 \(M-I\) 只有 \(10^{-15}\)，故初始化处 \(X-I\) 仅为机器误差量级；RT 强场区的最大修正约为 \(5.3\times10^{-6}\)，而对称 Löwdin 又是在 \(S\) 度量下恢复约束的最小改动。

因此，“全带正交化可能通过改变固定占据列而偶然抵消电流误差”已不再作为当前方案的主要未决风险。后续比较占据块正交化、全带正交化或不同执行频率，目的应是检验实现鲁棒性、寻找更低成本的等价约束保持方案，而不是重新质疑严格 \(M=I\) 这一必要物理约束。

### 6.4 正交化频率

当前验证版按既定方案：

- 初始 SCF：每个 SCF 迭代的广义本征求解之后正交化一次，再重建密度；
- RT：每个电子步内，每次自洽迭代传播后正交化一次，再构造该迭代的密度。

这样每次进入密度更新和下一次自洽迭代时都满足同一个 \(M=I\) 不变量。验证问题坐实后，可再测试“每电子步只做一次”的低成本版本，但不能在尚未验证时提前降低约束频率。

---

## 7. 全带 Löwdin 的源码实现位置

### 7.1 变换构造与安全检查

文件：`source/source_lcao/module_rt/norm_psi.cpp`

- `35-58`：检查维度并显式 Hermitize \(M\)；
- `60-80`：统计修正前最大对角/非对角误差；
- `82-109`：`zheev` 本征分解、有限性与正定性检查；
- `112-131`：构造 \(X=U\Lambda^{-1/2}U^\dagger\)；
- `257-312`：用两次分布式 GEMM 构造 \(M=C^\dagger SC\)；
- `339-402`：收集 \(23\times23\) 小矩阵、根进程构造 \(X\)、广播并重分布；
- `404-424`：执行 \(C\leftarrow CX\)；
- `426-435`：重新测量端点 metric，并以 \(10^{-10}\) 为硬阈值验证；
- `498-500`：记录正交化总耗时。

头文件 `source/source_lcao/module_rt/norm_psi.h:20-86` 定义 `PsiMetric`、`LowdinStats`、metric 测量接口和正交化接口。

### 7.2 传播调用链

- `source/source_lcao/module_rt/evolve_psi.cpp:69-100`：构造传播算符并得到新波函数；
- `source/source_lcao/module_rt/evolve_psi.cpp:104-114`：用端点 `s_mat.p` 做 Löwdin，再计算 `ekb`；
- `source/source_lcao/module_rt/evolve_elec.cpp:54-114`：遍历所有 \(k\) 点并聚合最坏 metric 与耗时；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:318-367`：RT 的两条传播路径在密度构造前调用 `solve_psi`；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:369-415`：初始 SCF 求解、全 \(k\) 点正交化和密度重建；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:417-448`：输出 `lowdin_orthonormalization.txt`。

### 7.3 诊断输出

- `source/source_lcao/module_rt/norm_psi.cpp:135-255`：从 \(C^\dagger SC\) 计算全体及 OO/OU/UU 分块 metric；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:667-706`：每个电子步用实际端点 \(S\) 测量 metric；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:707-749`：聚合最大对角、全体非对角及 OO/OU/UU 块；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:751-784`：写出 `overlap_metric_endpoint.txt`；
- `source/source_esolver/esolver_ks_lcao_tddft.cpp:417-448`：写出每次迭代的 Löwdin 修正前后误差、本征值范围、最大变换幅度和耗时。

### 7.4 单元测试

文件：`source/source_lcao/module_rt/test/norm_psi_test.cpp`

- `94-118`：验证一般 Hermitian 正定 metric 修正后成为单位阵；
- `124-144`：单位阵不变；
- `146-160`：纯对角 metric；
- `162-168`：非正定输入被拒绝；
- `170` 以后：占据分块 metric 统计。

当前正式实现是 CPU/ScaLAPACK 路径。GPU tensor 路线尚未切换到同一全带 Löwdin 算法，不能把本报告结论直接外推到 GPU 路径。

---

## 8. 验证结果

### 8.1 端点度量修复 A/B

\(\Delta t=0.01\) fs、17.5 fs 对照：

| 分项 | legacy shift | endpoint shift | 改善 |
|---|---:|---:|---:|
| total | \(-2.2733\times10^{-8}\) | \(-3.2798\times10^{-9}\) | 85.6% |
| grad total | \(-2.3791\times10^{-8}\) | \(-3.3769\times10^{-9}\) | 85.8% |
| grad \(R=0\) | \(-1.0544\times10^{-8}\) | \(-1.3094\times10^{-9}\) | 87.6% |
| grad \(R\ne0\) | \(-1.3247\times10^{-8}\) | \(-2.0674\times10^{-9}\) | 84.4% |
| \(V_{\rm nl}\) total | \(+1.0585\times10^{-9}\) | \(+9.7083\times10^{-11}\) | 90.8% |

结果说明端点 overlap 错配不是局限于某个电流分项，而是通过共同的传播态/密度影响所有算符项。

### 8.2 时间步证据

同样以 0–2 fs 和 16–17.5 fs 定义 shift：

| 算法 | \(\Delta t\) (fs) | shift |
|---|---:|---:|
| legacy | 0.01 | \(-2.2729\times10^{-8}\) |
| legacy | 0.005 | \(-1.0724\times10^{-8}\) |
| endpoint | 0.01 | \(-3.2764\times10^{-9}\) |
| endpoint | 0.005 | \(-9.9824\times10^{-10}\) |

legacy 和 endpoint 两条路线都随 \(\Delta t\) 缩小而改善，证明剩余误差仍含时间离散成分。endpoint \(\Delta t=0.005\) fs 在 17.5 fs 的分块非对角误差约为：

\[
\begin{aligned}
\max|M_{\rm OO}|&=7.76\times10^{-5},\\
\max|M_{\rm OU}|&=3.83\times10^{-6},\\
\max|M_{\rm UU}|&=5.56\times10^{-5}.
\end{aligned}
\]

误差不仅存在于占据—未占据块，也存在于 OO 和 UU 块，进一步支持“完整 frame 的离散正交性漂移”判断。

### 8.3 Löwdin 自身的数值行为

初始化 SCF 共 22 次迭代，修正前的 \(M-I\) 已在 \(10^{-15}\) 量级，说明广义本征求解器本身给出了正确的初态，初始化 Löwdin 几乎是恒等变换。

早期 RT：

- 第 2 步修正前最大非对角误差约 \(1.48\times10^{-12}\)，修正后约 \(3.10\times10^{-15}\)；
- 第 3 步修正前约 \(2.97\times10^{-12}\)，修正后约 \(2.68\times10^{-15}\)。

外场较强的第 1358 步：

\[
\begin{aligned}
\max|M_{nn}-1|_{\rm pre}&=1.4430\times10^{-6},\\
\max|M_{mn}|_{\rm pre}&=1.0355\times10^{-5},\\
\lambda_{\min}&=0.999986916,\\
\lambda_{\max}&=1.000012985,\\
\max|X-I|&=5.178\times10^{-6},\\
\max|M_{nn}-1|_{\rm post}&=9.33\times10^{-15},\\
\max|M_{mn}|_{\rm post}&=3.92\times10^{-15}.
\end{aligned}
\]

到第 2501 步，修正前的非对角误差仍约 \(1.064\times10^{-5}\)，修正后维持在约 \(4.0\times10^{-15}\)。这说明误差会在每次离散传播中持续产生，而 Löwdin 每次都将它稳定投影回物理约束面；矩阵始终远离奇异，未触发安全阈值。

### 8.4 电流平台改善

full-band Löwdin 的统一口径结果：

\[
\Delta J_y(16\text{--}17.5\ {\rm fs})
=-1.3416\times10^{-10}.
\]

相对端点逐带归一化继续改善 95.91%，相对 legacy 累计改善 99.41%。25 fs 曲线在 15–25 fs 的长平台没有继续发生可见单向漂移，扣除初始基线后的均值为 \(3.18\times10^{-11}\)。

对照图：

![legacy、endpoint 与 full-band Löwdin 的 Jy 对比](figures/current1_lowdin_progress_overlay_y.png)

![full-band Löwdin 相对旧路线的 Jy 差值](figures/current1_lowdin_progress_diff_y.png)

### 8.5 \(J_y\) 与 \(dP_y/dt\) 的一致性

周期体系中，宏观电流与 Berry-phase 极化满足

\[
\mathbf J(t)=\frac{d\mathbf P(t)}{dt},
\]

其中需处理单位换算、晶格方向投影和极化分支。分析中将 Berry 极化投影到笛卡尔 \(y\) 方向，使用与既有工作流一致的前向差分：

\[
\left.\frac{dP_y}{dt}\right|_{t_n}
\approx
\frac{P_y(t_{n+1})-P_y(t_n)}{\Delta t}.
\]

只拟合一个单位比例因子 \(a\)：

\[
a=\arg\min_a
\sum_n\left[J_y(t_n)-a\frac{\Delta P_y}{\Delta t}\right]^2,
\]

没有拟合常数偏置，也没有平移时间轴。

25 fs 全程结果：

| 指标 | 数值 |
|---|---:|
| 相关系数 | 0.9999915102 |
| 电流峰值 | \(2.7648\times10^{-7}\) |
| RMS residual | \(3.5002\times10^{-10}\) |
| RMS residual / 峰值 | 0.1266% |
| 最大 residual / 峰值 | 0.2871% |
| 15–25 fs residual 平均值 | \(2.7529\times10^{-11}\) |

![Jy 与缩放后的 dPy/dt](figures/current1_lowdin_jy_vs_dpydt.png)

![Jy-dPy/dt 残差](figures/current1_lowdin_jy_minus_dpydt.png)

这是一项重要的内部一致性证据：电流算符和 Berry 极化对同一修正轨迹给出了几乎相同的时间响应，且不再需要人为平台 offset。不过二者仍共享同一传播轨迹，因此该一致性不能单独替代时间步收敛和守恒性测试。

### 8.6 性能

正式任务的 `lowdin_orthonormalization.txt` 共记录 9287 条自洽迭代数据；每条数据聚合该次迭代全部 144 个 \(k\) 点的正交化：

- 单次遍历全部 144 个 \(k\) 点的 Löwdin 总耗时平均 0.03965 s；
- 最小 0.03296 s，最大 0.05846 s；
- 折算到每电子步平均约 0.147 s；
- 该计时包含 \(M\) 构造、收集、`zheev`、广播、\(CX\) 和修正后复核，不只是 \(23\times23\) 本征分解。

对于当前 23 带规模，成本可接受；后续大带数体系需要再评估通信和 \(N_b^3\) 本征分解开销。

---

## 9. 当前结论及其边界

### 9.1 已经可以确认

1. `current1` 分项账本严格闭合，平台 shift 不是简单的总电流漏项或分项输出接线错误。
2. 端点波函数曾使用中点 overlap 归一化，这是明确的时间层不一致；改用端点 \(S\) 后 shift 降低约 85.6%。
3. 逐带归一化只能修复 \(M\) 的对角元，不能恢复不同轨道之间的正交；端点版本仍存在最高约 \(10^{-4}\) 的非对角误差。
4. 每次自洽迭代做全带对称 Löwdin 后，端点 \(M-I\) 被压到 \(10^{-14}\)–\(10^{-15}\)，平台 shift 相对 legacy 累计降低约 99.41%。
5. 25 fs 内平台稳定，且 \(J_y\) 与 \(dP_y/dt\) 高度一致。因此“不完整的端点 \(S\)-正交恢复”是当前最强、且已有直接修复证据的根因。

### 9.2 尚不能过度宣称

1. 严格 \(M=I\) 是必要的物理约束，但单个体系上的显著改善不能证明离散传播器的所有移动基组/规范项都已完备。
2. 全带 Löwdin 在纯代数上可能改变固定占据列的具体 frame，但这不构成当前方案“不物理”的独立证据：修正前的非正交 \(C\) 不是可信的物理参照，当前算法又从初始 SCF 起闭环使用修正后的 \(C'\)。\(\max|X-I|\sim5\times10^{-6}\) 表明约束恢复是小修正；剩余问题是传播器是否还有更高阶离散误差，以及能否用保持同一约束的积分器更直接、更低成本地实现。
3. \(J=dP/dt\) 的吻合是强内部证据，不是独立于传播轨迹的绝对真值校验。
4. 当前结论只覆盖 CPU/ScaLAPACK、PBE、当前 sHG/erf 与测试体系；HSE、spin、GPU tensor 和更多材料仍需回归。

因此更准确的表述是：

> 当前修复从初始 SCF 到 RT 自洽传播全程恢复了旧流程缺失的必要正交约束，并几乎消除了已知平台偏移。现有证据支持这是对传播轨迹本身的约束修复，而不是只在观测量层面产生的偶然误差抵消。legacy 版本违反 \(M=I\)，不能作为默认正确的参照；是否还存在更小的传播离散误差，需要下一阶段收敛、可逆性和多体系测试决定。

---

## 10. 建议的下一阶段测试

按优先级建议：

1. **full-band Löwdin 的 \(\Delta t=0.005\) fs、25 fs 正式点。**  
   目的不是再次证明 shift 会下降，而是判断修复后剩余的 \(10^{-10}\) 量级误差是否仍按时间阶数收敛，并排除 \(\Delta t=0.01\) 下的偶然抵消。

2. **无场长期守恒测试。**  
   检查总能量、粒子数、\(M-I\)、电流基线和 Berry 极化是否在长时间内稳定。

3. **正向—反向传播或时间反演测试。**  
   对同一轨迹反转场或传播方向，检查最终密度、能量和极化能否返回初态。这比单看电流平台更直接地检验传播器系统误差。

4. **正交化实现的鲁棒性与成本优化测试。**  
   与以下方案对照：
   - 只对固定占据块 \(C_{\rm occ}\) 做 \(M_{\rm OO}^{-1/2}\)；
   - 当前全 23 带 Löwdin；
   - 每次迭代一次与每电子步一次。
   
   当前“每次自洽迭代做全 23 带 Löwdin”应作为已验证参考方案。若其他同样保持目标正交约束的方案给出一致电流，可确认结果对具体实现不敏感，并据此选择成本更低的版本；若结果不同，应首先检查简化方案是否在密度构造或电子步之间重新放松了 \(M=I\)，而不能据此恢复 legacy 逐带归一化的正确性。

5. **多体系与多规范回归。**  
   至少覆盖另一周期绝缘体、不同 \(k\) 网格、不同场强；HSE+sHG 应在 `f086efe + 电流修复 + 已验证 HFX 相位补丁` 的组合版本上测试。

6. **GPU tensor 路径实现与等价性测试。**  
   当前 GPU 路径尚未继承全带 Löwdin，不应静默得到与 CPU 不同的算法。

---

## 11. 结果与资产索引

### 正式结果

- full-band Löwdin 25 fs：  
  `/home/zya/abacus-runs/mos2-current1-fullband-lowdin-f086-dt0010-k1212x1-2500-20260726`
- endpoint \(\Delta t=0.01\) fs：  
  `/home/zya/abacus-runs/mos2-current1-endpoint-norm-f086-dt0010-k1212x1-1750-20260726`
- legacy \(\Delta t=0.01\) fs：  
  `/home/zya/abacus-runs/mos2-current1-overlap-metric-legacy-f086-dt0010-k1212x1-1750-20260726`
- endpoint \(\Delta t=0.005\) fs：  
  `/home/zya/abacus-runs/mos2-current1-endpoint-norm-occblocks-f086-dt0005-k1212x1-5000-20260726`
- legacy \(\Delta t=0.005\) fs：  
  `/home/zya/abacus-runs/mos2-current1-operator-ledger-f086-dt0005-k1212x1-20260726`

### 关键输出

- `OUT.ABACUS/current_tot.txt`：总电流；
- `OUT.ABACUS/current_tot_components.txt`：物理算符与 \(R\) 分项账本；
- `OUT.ABACUS/overlap_metric_endpoint.txt`：端点 metric、OO/OU/UU 分块；
- `OUT.ABACUS/lowdin_orthonormalization.txt`：每次迭代的修正前后误差、本征值和耗时；
- `OUT.ABACUS/running_md.log`：Berry 极化及完整运行日志。

### 本地分析材料

- `figures/current1_lowdin_progress_overlay_y.png`
- `figures/current1_lowdin_progress_diff_y.png`
- `figures/current1_lowdin_jy_vs_dpydt.png`
- `figures/current1_lowdin_jy_minus_dpydt.png`
- `figures/current1_lowdin_jy_dpydt_metrics.json`
- `plot_lowdin_progress.py`
- `compare_lowdin_dpdt.py`

### 前序交接文档

- `ABACUS_周期体系电流调试工作交接_20260725.md`

该交接文档记录了更早的 HSE/sHG 相位问题、版本谱系、服务器任务和被排除的候选路线；本报告则以 2026-07-27 的最终 full-band Löwdin 结果更新阶段结论。
