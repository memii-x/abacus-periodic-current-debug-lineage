# ABACUS 周期体系 RT-TDDFT 正交约束修复技术说明

**日期：** 2026-07-29  
**对象：** 周期性 MoS\(_2\)、LCAO RT-TDDFT、PBE、sHG/erf 缓变场  
**目的：** 说明平台电流偏移的审查路径、两层传播态修复、数学依据、源码实现和当前结论边界。

## 1. 执行摘要

本轮调试针对以下稳定异常：平滑缓变电场结束后，体系几乎没有真实激发，但
current_tot.txt 的 \(J_y\) 仍停留在非零平台，而且该平台偏移随时间步缩小而下降。
这首先指向数值误差，而不是稳定的物理残余电流。

审查没有直接从传播器开始。首先逐项核对周期 LCAO 电流公式、速度算符实现、
密度矩阵收缩和 sHG 相位，并建立 current1 物理算符分项账本。分项之和与原总
电流逐步闭合到约 \(10^{-21}\) 以下，未发现公式漏项或明显接线错误。随后分别
替换电流 observable 中的矢势时间层、构造相干中点电流，两种改法对平台偏移
都只有约 \(0.6\%\) 的影响。由此，排查重点从“电流怎样输出”转向“进入电流和
极化计算的波函数怎样传播”。

最终识别出连续两层传播态约束问题：

1. 传播器产生端点系数 \(C_{n+1}\)，但旧流程曾使用中点 overlap
   \(S_{n+1/2}\) 做传播后归一化；端点密度、电流和 Berry 极化实际要求
   \(C_{n+1}^{\dagger}S_{n+1}C_{n+1}=I\)。
2. 旧 norm_psi 只独立缩放每条带，使 \(M=C^\dagger SC\) 的对角元回到 1，
   却没有消除非对角元，因此只完成逐带归一化，没有完成轨道间正交化。

第一层修复将归一化度量改为端点 \(S\)，在 \(\Delta t=0.01\) fs 测试中使平台
shift 降低约 \(85.6\%\)。第二层修复在初始 SCF 和每次 RT 自洽迭代中施加
full-band 对称 Löwdin 约束，使

\[
C^\dagger SC-I
\]

从传播后约 \(10^{-5}\) 的非对角误差恢复到 \(10^{-14}\)–\(10^{-15}\)，并使
平台 shift 相对原流程累计降低约 \(99.41\%\)。修复后的 \(J_y\) 与 Berry-phase
\(dP_y/dt\) 在 25 fs 内高度一致。

这里的 full-band Löwdin 不是收敛后对观测量做一次事后修饰。正交化后的系数
立即用于重建密度、更新 Hamiltonian 和继续自洽；最终得到的是满足正交约束的
闭环自洽轨迹。占据/活动子空间正交化仍值得测试，但其主要价值是降低成本、
处理金属适用边界和检验结果对约束范围的鲁棒性，而不是因为当前 full-band
方案已经被证明会“混入非占据态并破坏正确密度”。

## 2. 理论约束

### 2.1 非正交 AO 基组中的轨道度量

LCAO 波函数写为

\[
|\psi_{n\mathbf k}(t)\rangle
=
\sum_\mu C_{\mu n}^{\mathbf k}(t)
|\phi_{\mu\mathbf k}(t)\rangle .
\]

由于数值原子轨道不是正交基，

\[
S_{\mu\nu}^{\mathbf k}(t)
=
\langle\phi_{\mu\mathbf k}(t)|\phi_{\nu\mathbf k}(t)\rangle ,
\]

轨道 frame 的度量为

\[
M^{\mathbf k}(t)
=
C^{\mathbf k\dagger}(t)S^{\mathbf k}(t)C^{\mathbf k}(t).
\]

独立 Kohn–Sham 轨道必须满足

\[
M^{\mathbf k}=I,
\]

也就是同时满足

\[
M_{nn}=1,\qquad M_{mn}=0\quad(m\ne n).
\]

逐带范数为 1 只是必要条件，不足以证明不同轨道彼此正交。

### 2.2 密度、占据与电子数

设初始占据矩阵为

\[
F=\operatorname{diag}(f_1,\ldots,f_{N_b}),
\]

则 AO 表示下的密度矩阵为

\[
D=CFC^\dagger .
\]

非正交度量下的电子数为

\[
N_e
=
\operatorname{Tr}(DS)
=
\operatorname{Tr}(FC^\dagger SC)
=
\operatorname{Tr}(FM).
\]

这解释了为什么总电荷看上去稳定并不能证明轨道 frame 正确：即便对角元已经
恢复，非对角正交误差仍可能存在。电流包含复相位、梯度、非局域赝势对易子和
不同晶格平移项，常由较大分项相消得到，因此比总电荷更容易显露小的相干误差。

## 3. 先审查观测端

### 3.1 电流公式与程序实现

current1 的周期 LCAO 收缩可以概括为

\[
J_\alpha
=
-\frac{1}{\Omega}
\sum_{\mathbf R,\mu\nu}
\operatorname{Re}\!\left[
D_{\nu\mu}(\mathbf R)
v_{\mu\nu,\alpha}(\mathbf R)
\right].
\]

速度算符由两类物理项构成：

\[
\hat{\mathbf v}
=
\hat{\mathbf v}_{\nabla}
+
\hat{\mathbf v}_{\mathrm{nl}},
\]

其中分别对应梯度项和非局域赝势对易子项。审查覆盖：

- source/source_lcao/module_rt/velocity_op.h：物理算符分项枚举；
- source/source_lcao/module_rt/velocity_op.cpp：梯度项和非局域对易子矩阵；
- source/source_io/module_current/td_current_io.cpp：由同一密度矩阵收缩各分项；
- sHG 的 DMK→DMR 相位规则及晶格 \(\mathbf R\) 处理。

新增账本把总电流拆为

\[
\mathbf J
=
\mathbf J_{\nabla,R=0}
+
\mathbf J_{\nabla,R\ne0}
+
\mathbf J_{\mathrm{nl},R=0}
+
\mathbf J_{\mathrm{nl},R\ne0}.
\]

逐步重构值与原 current_tot.txt 闭合，残差低至 \(10^{-21}\) 以下。各分项
虽然具有不同绝对大小，但平台偏移随版本和时间步共同变化，不支持“漏了一条
独立电流项”或“总电流文件接错”的解释。

### 3.2 observable 时间层 A/B

为了判断偏移是否只来自输出时刻定义，做过两类隔离测试：

1. 只替换电流算符中的矢势时间层。平台 shift 约改善 \(0.56\%\)，主峰几乎
   不变。
2. 保存相邻时刻波函数并构造相干中点电流。平台 shift 约改善 \(0.65\%\)，
   主峰改变约 \(0.024\%\)，与端点电流相关系数约为 \(0.9999996\)。

两种改法都只改变 observable 的取样方式，没有改变被保存并继续传播的状态。
它们的影响远小于后续传播态修复，因此不是本轮平台 shift 的主因。本文不再
展开这些实验版本的代码细节。

## 4. 第一层问题：端点态使用了中点 overlap

### 4.1 旧调用关系

对于测试所用传播器，旧流程先构造相邻端点 Hamiltonian 和 overlap 的平均：

\[
H_{n+1/2}\approx\frac{H_n+H_{n+1}}{2},\qquad
S_{n+1/2}\approx\frac{S_n+S_{n+1}}{2},
\]

再用它们构造离散传播方程。将中点量用于传播器本身是时间积分近似；问题在于
传播得到 \(C_{n+1}\) 后，旧代码继续把同一个中点 Stmp 传给 norm_psi。

于是程序恢复的是

\[
C_{n+1}^\dagger S_{n+1/2}C_{n+1}\approx I,
\]

而端点密度、电流、Berry 极化和下一步保存状态所要求的是

\[
C_{n+1}^\dagger S_{n+1}C_{n+1}=I.
\]

sHG 下 \(S=S(\mathbf k+\mathbf A(t))\)，外场变化时
\(S_{n+1}-S_{n+1/2}=O(\Delta t)\)。因此该错配能够产生随时间步收敛的状态
误差，并在外场停止后保留为电流平台偏移。

### 4.2 修复

提交 43da3627ee45962f42a2b6d6d1ecbe6214dd8f68 保留中点
\(H_{n+1/2}\)、\(S_{n+1/2}\) 的传播器逻辑，只把传播后归一化的输入改成真正
的端点 s_mat.p：

- source/source_lcao/module_rt/evolve_psi.cpp:45-107：中点矩阵用于传播；
- 同文件 :103-107：端点 \(S\) 送入 norm_psi。

这是一项单变量修复：没有改电流公式，也没有把端点 \(S\) 强行代替传播器内部
的中点 \(S\)。

### 4.3 直接证据

在 \(\Delta t=0.01\) fs、17.5 fs 的严格 A/B 中：

- 最大端点对角 metric 偏差由 \(1.3049\times10^{-4}\) 降至
  \(4.4410\times10^{-15}\)；
- 平台 shift 由约 \(-2.2733\times10^{-8}\) 降至
  \(-3.2798\times10^{-9}\)，绝对值降低约 \(85.6\%\)；
- 最大非对角误差仍约为 \(2.9077\times10^{-4}\)。

前两项坐实了时间层错配；最后一项暴露出第二层问题。

## 5. 第二层问题：逐带归一化不是正交化

### 5.1 旧算法

旧 norm_psi 由

\[
M=C^\dagger S_{\mathrm{end}}C
\]

只构造对角缩放

\[
D_{nn}
=
\frac{1}{\sqrt{\operatorname{Re}M_{nn}}},
\qquad
D_{mn}=0\quad(m\ne n),
\]

并令

\[
C'=CD.
\]

修正后的度量为

\[
M'=D^\dagger MD.
\]

它能使 \(M'_{nn}\approx1\)，但

\[
M'_{mn}
=
\frac{M_{mn}}
{\sqrt{\operatorname{Re}M_{mm}\operatorname{Re}M_{nn}}}
\]

并不会自动变为零。旧代码把修正矩阵的非对角元写成零，含义只是“不使用
这些信息修正 \(C\)”，不是把物理轨道的非对角 overlap 消掉。

### 5.2 为什么会继续调查非对角误差

端点 \(S\) 修复后出现了非常明确的证据组合：

- 对角偏差已经降到机器精度；
- 电流 shift 已下降 \(85.6\%\)，但仍有约 \(1.2\%\) 峰值的平台偏移；
- 最大非对角误差几乎没有改善，仍达到约 \(2.91\times10^{-4}\)；
- \(\Delta t=0.005\) fs 时，OO、OU、UU 三块都保留非对角误差：

\[
\max|M_{\mathrm{OO}}|\approx7.76\times10^{-5},
\quad
\max|M_{\mathrm{OU}}|\approx3.83\times10^{-6},
\quad
\max|M_{\mathrm{UU}}|\approx5.56\times10^{-5}.
\]

这说明误差不只是某一个占据—未占据交叉块的问题，而是整个离散轨道 frame
没有保持正交。于是“对角已经归一”与“整个 KS 轨道组满足物理约束”必须分开。

## 6. full-band 对称 Löwdin 修复

### 6.1 数学形式

对 Hermitian 正定矩阵

\[
M=C^\dagger SC
\]

作本征分解

\[
M=U\Lambda U^\dagger ,
\]

构造

\[
X=M^{-1/2}
=
U\Lambda^{-1/2}U^\dagger ,
\qquad
C'=CX .
\]

于是

\[
C'^\dagger SC'
=
M^{-1/2}MM^{-1/2}
=
I.
\]

在 \(S^{1/2}C\) 表示中，这等价于极分解给出的最近正交 frame，因此不是任意
重做一套轨道，而是将当前数值轨道以对称、最小改动方式投影回约束面。

### 6.2 为什么当前参考实现选择全带

当前传播器实际求解并保存 nbands 条轨道，后续代码也把它们作为一个 KS
轨道 frame 使用。full-band 方案直接对程序当前维护的完整 frame 施加

\[
C_{\mathrm{all}}^\dagger SC_{\mathrm{all}}=I,
\]

具有三个现实优点：

1. 约束定义明确，不需要先引入体系依赖的占据阈值、活动空间或金属分数占据
   规则；
2. 可以同时修复 OO、OU、UU 三块中已经观测到的误差；
3. 适合作为正确性优先的参考实现，便于后续简化方案与它做 A/B。

更重要的是，当前实现不是把一个已经收敛且正确的密度拿出来做一次随意旋转。
实际迭代为

\[
\rho_{\mathrm{in}}^{(m)}
\rightarrow H[\rho_{\mathrm{in}}^{(m)}]
\rightarrow C_{\mathrm{raw}}^{(m)}
\rightarrow C_{\mathrm{orth}}^{(m)}
\rightarrow \rho_{\mathrm{out}}^{(m)}
\rightarrow \Delta\rho^{(m)}.
\]

正交化后的 \(C_{\mathrm{orth}}^{(m)}\) 会进入密度、Hamiltonian 和下一次迭代。
中间迭代本来就不是最终物理解；未正交的 legacy 中间态也带有数值误差，不能
被先验地视为“原本正确的密度”。最终解应同时位于正交约束面并满足密度自洽。

### 6.3 收敛边界：最后一次迭代发生了什么

当前代码每次 SCF 迭代的真实顺序是：

1. hamilt2rho_single() 求解或传播得到新的 \(C\)；
2. norm_psi() 对 \(C\) 做 Löwdin 正交化；
3. weight_dm_rho() 用正交后的 \(C\) 和固定 wg 构造密度；
4. ESolver_KS::hamilt2rho() 计算
   \(\Delta\rho=\|\rho_{\mathrm{out}}-\rho_{\mathrm{in}}\|\)；
5. chgmixing_ks() 根据 scf_thr，以及可选能量和 DFT+U 条件，设置
   conv_esolver；
6. 主循环决定是否退出。

因此最后一次迭代留下的 \(C\) 已经正交化，drho 也是用该 \(C\) 产生的密度
计算的。退出以后没有额外再正交一次，也不需要补一次。

从实现角度看，密度是显式收敛量，而正交性是每轮直接施加的构造约束，不是
两个完全对等、都等待自然变小的 residual。若完整 post-Löwdin 检查超过
\(10^{-10}\)，程序将失败退出，而不是把明显失败的正交化结果当作收敛解。

相关源码：

- source/source_esolver/esolver_ks.cpp:81-159：密度生成、drho 和退出顺序；
- source/source_esolver/esolver_ks_lcao_tddft.cpp:318-415：RT 与初始 SCF
  的 Löwdin→密度调用；
- 同文件 :820-845：由正交后 psi 构造 DMK/DMR 和实空间密度；
- source/source_estate/module_charge/chgmixing.cpp:35-75：密度/能量收敛判断。

### 6.4 占据或活动子空间方案的正确定位

对于零温整数占据绝缘体，

\[
D=C_{\mathrm{occ}}F_{\mathrm{occ}}C_{\mathrm{occ}}^\dagger ,
\]

因此只传播并正交化真正参与密度的占据子空间，在理论上可能与 full-band 结果
极其接近，并显著降低传播、通信和 \(N_b^3\) 小矩阵处理成本。

对于金属或有限温度展宽，活动空间不能简单写成固定的整数 \(N_{\mathrm{occ}}\)。
初始 SCF 先由能级、费米能和 smearing 得到分数占据；标准封闭体系 RT 中这些
权重随后保持固定。应传播所有初始占据权重不可忽略的态，并保留费米面上方的
安全缓冲，控制被截断电子数。

因此，占据/活动子空间方案的价值是：

- 判断本次改善主要需要 OO 约束还是完整 frame 约束；
- 降低大能带数体系的正交化和传播成本；
- 建立绝缘体、金属、分数占据和强激发下的适用规则；
- 检验结果对约束范围的鲁棒性。

它不是对当前 full-band 方案物理性的否定。现有数据也不能在测试前直接断言
两者必然完全相同。

## 7. 源码实现

### 7.1 端点度量与诊断

- f20637dcba3b0c0495246e1347169bcd2697f7f0：
  保留旧归一化，增加端点 \(C^\dagger S_{\rm end}C\) 诊断；
- 43da3627ee45962f42a2b6d6d1ecbe6214dd8f68：
  将传播后的归一化度量改为端点 \(S\)；
- 04a3a64af：
  将端点 metric 按初始占据划分为 OO、OU、UU 三块。

主要文件：

- source/source_lcao/module_rt/evolve_psi.cpp；
- source/source_lcao/module_rt/norm_psi.cpp/.h；
- source/source_esolver/esolver_ks_lcao_tddft.cpp。

### 7.2 full-band Löwdin

提交 2cab0f7cff3ea80300a9e5629fde7407318bfc83 完成：

1. 分布式 GEMM 构造 \(M=C^\dagger SC\)；
2. 将小型 \(N_b\times N_b\) metric 收集到 BLACS 根进程；
3. 显式 Hermitize \(M\)；
4. 使用 zheev 本征分解；
5. 检查 NaN/Inf、返回码、特征值有限性和
   \(\lambda_{\min}>10^{-12}\)；
6. 构造 \(X=M^{-1/2}\) 并广播/重分布；
7. 分布式右乘 \(C\leftarrow CX\)；
8. 重新计算 \(C^\dagger SC\)，误差超过 \(10^{-10}\) 时退出；
9. 初始 SCF 和 RT 每次自洽迭代都使用正交后的 \(C\) 重建密度；
10. 输出修正前后 metric、本征值范围、最大变换量和耗时。

核心位置：

- source/source_lcao/module_rt/norm_psi.cpp:35-130：
  Hermitize、zheev、正定性检查和 \(M^{-1/2}\)；
- 同文件 :257-435：分布式 \(M\)、\(CX\) 和 post 检查；
- source/source_esolver/esolver_ks_lcao_tddft.cpp:318-415：
  RT/初始 SCF 接线；
- source/source_lcao/module_rt/test/norm_psi_test.cpp：
  一般 Hermitian 正定矩阵、单位阵、对角矩阵和非正定输入单测。

后续提交 7b99985c083f657d0b98d881084504bb9d59599a 和
28d013be6c9fc552b48fce0a91e6e32e92300403 将昂贵的完整 post 检查改为
默认每 100 个电子步抽查；Löwdin
变换本身及本征分解安全检查仍在每次传播迭代执行。

### 7.3 输出文件

- current_tot.txt：标准总电流；
- current_tot_components.txt：梯度、非局域和 \(R=0/R\ne0\) 分项账本；
- overlap_metric_endpoint.txt：端点 metric 及 OO/OU/UU 分块；
- lowdin_orthonormalization.txt：Löwdin 前后误差、本征值和计时；
- running_md.log：Berry-phase 极化与自洽日志。

## 8. 独立的 Endpoint-A 时间层试验

Endpoint-A 不属于上述两层根因修复。它从 full-band Löwdin 基线独立派生，
保持电流 observable 不变，只改变 Hamiltonian 构造时看到的矢势时间层。

旧更新方式在 update_At() 入口和出口分别加入半个增量；Endpoint-A 改为

\[
\mathbf A_n=\mathbf A_{n-1}+\Delta\mathbf A_n,
\]

把缓存增量一次应用为端点值，再由传播器继续对相邻端点 Hamiltonian 做既有
平均。提交为：

- 设计：bf89b94e6；
- 实现：7b6a281c6ea5560735d878609c7a6dc0cb0f2a52。

相关源码：

- source/source_estate/module_pot/H_TDDFT_pw.cpp:290-366；
- source/source_estate/module_pot/vector_potential_time_layer.h。

\(\Delta t=0.01\) fs、25 fs 对照中，Endpoint-A 的主峰相对基线只改变约
\(0.00053\%\)，平台绝对值略增约 \(1.38\%\)。直接比较显示局部响应存在接近
一个时间步的错位，但并非严格整体平移；对齐一个时间步后 RMS 差异只小幅下降。
在 \(\Delta t=0.05/0.08\) fs 的大步长测试中，Endpoint-A 与 legacy-H +
Löwdin 均保持稳定，现有结果没有显示 Endpoint-A 具有明确稳定性优势。

因此应把 Endpoint-A 保留为传播时间层离散方案的独立研究分支，不应把它与
端点 \(S\) 和 full-band Löwdin 两层根因合并。

## 9. 版本谱系

本项目的科学母版不是未修改的官方 2257279b。核心谱系为：

    f09748a48
    └─ f086efed7  f097 + 16 个 erf/sHG 定制源码文件的正式快照
       └─ 69251a36b  current1 分项账本
          └─ f20637dcb 端点 overlap 诊断
             └─ 43da3627e 端点 S 归一化
                └─ 04a3a64af 占据分块诊断
                   └─ 2cab0f7cf full-band Löwdin
                      ├─ 7b99985c0 legacy-H + Löwdin 检查降频
                      └─ 7b6a281c6 Endpoint-A + Löwdin
                         └─ 28d013be6 Endpoint-A 检查降频

7b99985c0 与 28d013be6 是从不同传播时间层分支派生的并列正式版本，不能
误写成一条线性谱系。

## 10. 当前结论与边界

已经可以确认：

1. 电流公式、主要源码接线和物理分项重构没有发现能解释平台 shift 的漏项；
2. observable 时间层修改只产生约 \(0.6\%\) 的小影响，不是主因；
3. 端点态使用中点 overlap 归一化是明确的时间层不一致；
4. 逐带归一化没有恢复带间正交，是端点修复后剩余误差的强诱因；
5. full-band Löwdin 从初始 SCF 到 RT 自洽传播恢复了必要的
   \(C^\dagger SC=I\) 约束，并几乎消除了已知平台偏移；
6. 修复后的 \(J_y\) 与 \(dP_y/dt\) 高度一致，大步长下也显著优于无
   Löwdin 母版。

仍不能过度宣称：

- 单一 MoS\(_2\)、PBE、CPU/ScaLAPACK 路线不能证明所有材料、泛函、规范、
  spin 和 GPU 路径均已正确；
- \(J=dP/dt\) 是强内部一致性证据，但两者共享同一传播轨迹，不是完全独立
  的真值校验；
- full-band 与占据/活动子空间正交化的差别仍需正式 A/B；
- 剩余更高阶传播误差需要时间步收敛、无场守恒、时间反演和长时演化检验。

本轮代码审查可以阶段性收尾。后续工作的重点应从继续寻找 observable 接线
错误，转为多体系、多场强、长时间、大时间步和活动子空间性能测试。
