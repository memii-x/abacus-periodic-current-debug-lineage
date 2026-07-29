# ABACUS 周期体系 RT-TDDFT 电流修复测试结果汇总

**日期：** 2026-07-29

**体系：** 周期性 MoS$_2$，PBE，sHG/erf $y$ 向缓变场

**范围：** 汇总已有 current1、端点度量、full-band Löwdin、传播时间层和大时间步测试。本文不重新修改或运行程序。

## 1. 结论摘要

已有测试形成了连续证据链：

1. 电流公式、主要源码接线和分项总账没有发现漏项；重构 residual 低于
   $10^{-21}$。
2. 只改电流 observable 的时间层或改成相干中点电流，对平台 shift 仅有约
   $0.6\%$ 的影响。
3. 将传播后归一化从中点 $S$ 改为端点 $S$，平台 shift 降低约
   $85.6\%$。
4. 将逐带归一化改为每次自洽迭代的 full-band 对称 Löwdin，平台 shift 相对
   原流程累计降低约 $99.41\%$。
5. $\Delta t=0.01$ fs、25 fs 的 full-band Löwdin 结果中，
   $J_y$ 与缩放后的 $dP_y/dt$ 相关系数达到 $0.9999915$。
6. 在 $\Delta t=0.05$ 和 $0.08$ fs 的三版本六组大步长测试中，无
   Löwdin 母版的电流明显失稳；两种 full-band Löwdin 路线均保持稳定。
7. Endpoint-A 相对 legacy-H + Löwdin 主要表现为小量时间错位，现有数据没有
   显示明确稳定性优势。

因此，本轮最强结论是：传播后没有在观测时刻的 AO 度量下恢复完整
$C^\dagger SC=I$ 约束，是平台电流偏移的主要数值来源。后续重点转为长时、
多体系、强激发、金属/分数占据和活动子空间性能测试。

## 2. 版本与指标

### 2.1 核心版本

| 名称 | 主要行为 | 提交 |
|---|---|---|
| 科学母版 / Mother | 原始时间层与旧逐带归一化，无 full-band Löwdin | f086efed7 |
| current1 分项账本 | 不改总电流，增加物理算符与 $R$ 分项 | 69251a36b |
| Endpoint-S 逐带归一化 | 传播后改用端点 $S$，仍逐带缩放 | 43da3627e |
| Endpoint-S full-band Löwdin | 原 Hamiltonian 时间层，端点 $S$ 全带正交 | 2cab0f7cf |
| Endpoint-A full-band Löwdin | 端点矢势 Hamiltonian 时间层，端点 $S$ 全带正交 | 7b6a281c6 |
| legacy-H + Löwdin 检查降频 | 原 Hamiltonian 时间层，默认每 100 电子步做完整 post 检查 | 7b99985c0 |
| Endpoint-A + Löwdin 检查降频 | Endpoint-A，默认每 100 电子步做完整 post 检查 | 28d013be6 |

### 2.2 指标口径

短程三阶段比较统一使用：

- 初始基线：0–2 fs 平均电流；
- 平台窗口：16–17.5 fs 平均电流；
- 平台 shift：

$$
\Delta J_{\mathrm{shift}}
=
\langle J_y\rangle_{\mathrm{platform}}
-
\langle J_y\rangle_{\mathrm{baseline}}.
$$

25 fs 长平台结果主要使用 15–25 fs。大时间步六组测试使用 15 fs 之后的可用
平台，并将 $\Delta t=0.08$ fs 数据线性插值到 $\Delta t=0.05$ fs 时间网格
后做跨步长差异比较。不同窗口的数值不直接混用。

$J_y-dP_y/dt$ 比较只拟合单位比例因子，不拟合常数偏置，也不平移时间轴。

## 3. 观测端审查与排除

### 3.1 current1 分项闭合

总电流被拆为：

$$
\mathbf J
=
\mathbf J_{\nabla,R=0}
+
\mathbf J_{\nabla,R\ne0}
+
\mathbf J_{\mathrm{nl},R=0}
+
\mathbf J_{\mathrm{nl},R\ne0}.
$$

分项使用与原总电流相同的密度矩阵和收缩路径。逐步重构 residual 低于约
$10^{-21}$，早期 smoke test 中可到 $10^{-28}$ 量级。这证明新增账本没有
改变 current_tot.txt，也没有发现能解释平台 shift 的总电流漏项。

Endpoint-S 修复对所有主要分项同时产生改善：

| 分项 | Mother/legacy shift | Endpoint-S shift | 绝对值降低 |
|---|---:|---:|---:|
| total | $-2.2733\times10^{-8}$ | $-3.2798\times10^{-9}$ | 85.6% |
| gradient total | $-2.3791\times10^{-8}$ | $-3.3769\times10^{-9}$ | 85.8% |
| gradient $R=0$ | $-1.0544\times10^{-8}$ | $-1.3094\times10^{-9}$ | 87.6% |
| gradient $R\ne0$ | $-1.3247\times10^{-8}$ | $-2.0674\times10^{-9}$ | 84.4% |
| $V_{\mathrm{nl}}$ total | $+1.0585\times10^{-9}$ | $+9.7083\times10^{-11}$ | 90.8% |

共同改善说明误差通过同一传播态/密度进入所有算符项，不局限于某一项。

### 3.2 observable A/B

| 试验 | 改动范围 | 平台 shift 变化 | 结论 |
|---|---|---:|---|
| 电流矢势时间层 | 只替换电流中的 $\mathbf A$ | 改善约 0.56% | 非主因 |
| 相干中点电流 | 保存相邻波函数，仅构造额外中点 observable | 改善约 0.65% | 非主因 |
| 相干中点主峰 | 同上 | 改变约 0.024% | 波形几乎不变 |
| 相干中点与端点相关系数 | 同上 | 约 0.9999996 | 两者几乎等价 |
| 简单端点密度平均 | 只平均相邻端点密度 | shift 恶化约 19.78% | 排除该实现 |

这些结果只用于排除观测端解释，不构成当前传播修复的一部分。

## 4. 第一层修复：Endpoint-S 逐带归一化

### 4.1 $\Delta t=0.01$ fs

| 版本 | $\Delta J_{\mathrm{shift}}$ | $\lvert\Delta J_{\mathrm{shift}}\rvert/\lvert J_{\max}\rvert$ |
|---|---:|---:|
| Mother/legacy：中点 $S$ + 逐带归一化 | $-2.2729\times10^{-8}$ | 8.617% |
| Endpoint-S + 逐带归一化 | $-3.2764\times10^{-9}$ | 1.199% |

Endpoint-S 相对 Mother/legacy 的改善为：

$$
1-\frac{3.2764\times10^{-9}}{2.2729\times10^{-8}}
\approx85.59\%.
$$

同时：

- 最大端点对角偏差：
  $1.3049\times10^{-4}\rightarrow4.4410\times10^{-15}$；
- 最大端点非对角偏差：两版仍约 $2.9077\times10^{-4}$。

因此端点 $S$ 修复坐实了第一层根因，也明确留下第二层问题。

### 4.2 时间步证据

使用相同 0–2 fs 基线和 16–17.5 fs 平台：

| 算法 | $\Delta t$ (fs) | $\Delta J_{\mathrm{shift}}$ |
|---|---:|---:|
| Mother/legacy | 0.01 | $-2.2729\times10^{-8}$ |
| Mother/legacy | 0.005 | $-1.0724\times10^{-8}$ |
| Endpoint-S 逐带归一化 | 0.01 | $-3.2764\times10^{-9}$ |
| Endpoint-S 逐带归一化 | 0.005 | $-9.9824\times10^{-10}$ |

两条路线都随时间步缩小而改善，说明剩余误差仍包含传播离散成分。Endpoint-S
$\Delta t=0.005$ fs 的分块非对角误差为：

| 分块 | 最大非对角误差 |
|---|---:|
| OO | $7.76\times10^{-5}$ |
| OU | $3.83\times10^{-6}$ |
| UU | $5.56\times10^{-5}$ |

误差并非只集中在 OU 块。

## 5. 第二层修复：full-band Löwdin

### 5.1 正交约束恢复

$\Delta t=0.01$ fs、2500 步任务中：

| 指标 | 全程极值或范围 |
|---|---:|
| 修正前最大对角偏差 | $1.4473\times10^{-6}$ |
| 修正前最大非对角偏差 | $1.0644\times10^{-5}$ |
| 修正后最大对角偏差 | $1.2547\times10^{-14}$ |
| 修正后最大非对角偏差 | $7.3612\times10^{-15}$ |
| 全程最小 $\lambda_{\min}$ | 0.9999868332 |
| 全程最大 $\lambda_{\max}$ | 1.0000131457 |

初始化 SCF 的 $M-I$ 本来就在 $10^{-15}$ 量级，说明基态广义本征求解正常；
非对角误差是在离散 RT 传播中持续产生的。第 1358 步强场区，
$\max|X-I|\approx5.18\times10^{-6}$，修正量很小，且 metric 始终远离奇异。

### 5.2 平台 shift 的累计改善

| 版本 | $\Delta t$ (fs) | $\Delta J_{\mathrm{shift}}$ | $\lvert\Delta J_{\mathrm{shift}}\rvert/\lvert J_{\max}\rvert$ | 相对上一级 |
|---|---:|---:|---:|---:|
| Mother/legacy | 0.01 | $-2.2729\times10^{-8}$ | 8.617% | — |
| Endpoint-S 逐带归一化 | 0.01 | $-3.2764\times10^{-9}$ | 1.199% | 改善 85.59% |
| Endpoint-S full-band Löwdin | 0.01 | $-1.3416\times10^{-10}$ | 0.0485% | 再改善 95.91% |

相对 Mother/legacy 的累计改善为：

$$
1-\frac{1.3416\times10^{-10}}{2.2729\times10^{-8}}
\approx99.41\%.
$$

25 fs 曲线在 15–25 fs 没有继续出现可见单向漂移。该窗口原始 $J_y$ 平均值
为 $6.3240\times10^{-11}$；采用既有零场基线扣除口径后，平台 shift 约为
$3.18\times10^{-11}$，只占主峰约 $0.0115\%$。

### 5.3 $J_y$ 与 $dP_y/dt$

25 fs 全程只拟合一个单位比例因子：

$$
a=\arg\min_a
\sum_n
\left[
J_y(t_n)-a\frac{P_y(t_{n+1})-P_y(t_n)}{\Delta t}
\right]^2.
$$

没有拟合常数偏置，也没有时间平移。

| 指标 | 数值 |
|---|---:|
| 时间步 | 0.01 fs |
| 比较点数 | 2500 |
| $J_y$ 峰值 | $2.7648\times10^{-7}$ |
| 相关系数 | 0.9999915102 |
| RMS residual | $3.5002\times10^{-10}$ |
| RMS residual / 峰值 | 0.1266% |
| 最大 residual / 峰值 | 0.2871% |
| 15–25 fs residual 平均值 | $2.7529\times10^{-11}$ |

这是强内部一致性证据，但电流和极化共享同一传播轨迹，不能替代独立的时间步
收敛、能量守恒或时间反演测试。

### 5.4 数值通过次数与成本

正式 MoS$_2$ 任务记录：

$$
9287\ \text{次 SCF 迭代}
\times
144\ k\text{ 点}
\approx
1.337\times10^6\ \text{次 Löwdin}.
$$

这些变换全部通过当时逐次执行的完整 post 检查，没有触发
$10^{-10}$ 退出阈值。

| 指标 | 数值 |
|---|---:|
| 每次遍历 144 $k$ 点的平均 Löwdin 时间 | 0.03965 s |
| 最小 / 最大 | 0.03296 / 0.05846 s |
| 折算每电子步平均 | 约 0.147 s |

该计时包含 $M$ 构造、分布式收集、zheev、广播、$CX$ 和完整 post 复核。
后续已将完整 post 复核默认改为每 100 电子步一次；正交化本身仍每次执行。

## 6. Endpoint-A 与 legacy-H + Löwdin

$\Delta t=0.01$ fs、25 fs 对照：

| 指标 | legacy-H + Löwdin | Endpoint-A + Löwdin |
|---|---:|---:|
| 峰值 | $2.7647676\times10^{-7}$ | $2.7647822\times10^{-7}$ |
| 峰值时间 | 8.78 fs | 8.79 fs |
| 15–25 fs $J_y$ 平均 | $6.3240\times10^{-11}$ | $6.4110\times10^{-11}$ |
| $J_y-dP_y/dt$ 相关系数 | 0.9999915102 | 0.9999915107 |
| RMS residual / 峰值 | 0.12660% | 0.12660% |

差异指标：

- 主峰变化约 $0.00053\%$；
- 平台绝对值变化约 $+1.38\%$，没有改善；
- 两条 $J_y$ 曲线最大差异约为参考峰值的 $0.1786\%$；
- 直接 RMS 差异为 $2.0191\times10^{-10}$；
- 将 Endpoint-A 延迟一个时间步后，RMS 降至 $1.9217\times10^{-10}$；
- 反方向平移则增至 $5.9607\times10^{-10}$。

因此存在接近一个时间步的局部错位，但不是严格的整体平移。两种方案在小时间步
下给出非常接近的稳定轨迹。

## 7. 0.05/0.08 fs 三版本六组大时间步测试

### 7.1 设计

测试保持同一 MoS$_2$ 对象和物理场计划，按时间步重新换算所有以电子步为
单位的场参数：

- $\Delta t=0.05$ fs：500 步，共 25.00 fs；
- $\Delta t=0.08$ fs：313 步，共 25.04 fs；
- 三版本：Mother（无 Löwdin）、legacy-H + Löwdin、Endpoint-A + Löwdin。

六组数据均为有限数值并到达目标物理时间。

### 7.2 单组稳定性

| 版本 | $\Delta t$ (fs) | $\lvert J_y\rvert_{\max}$ | 15 fs 后平台均值 | $\lvert\langle J_y\rangle_{t\ge15\mathrm{fs}}\rvert/\lvert J_{\max}\rvert$ | $J_y-dP_y/dt$ 相关系数 | RMS residual / 峰值 |
|---|---:|---:|---:|---:|---:|---:|
| Mother，无 Löwdin | 0.05 | $2.2796\times10^{-7}$ | $-1.8524\times10^{-7}$ | 81.26% | 0.78960 | 56.01% |
| legacy-H + Löwdin | 0.05 | $2.7740\times10^{-7}$ | $-6.2107\times10^{-10}$ | 0.2239% | 0.999944 | 0.3413% |
| Endpoint-A + Löwdin | 0.05 | $2.7741\times10^{-7}$ | $-6.1674\times10^{-10}$ | 0.2223% | 0.999944 | 0.3418% |
| Mother，无 Löwdin | 0.08 | $5.3230\times10^{-7}$ | $-3.7140\times10^{-7}$ | 69.77% | 0.54434 | 47.81% |
| legacy-H + Löwdin | 0.08 | $2.7903\times10^{-7}$ | $-2.0139\times10^{-9}$ | 0.7217% | 0.999826 | 0.6794% |
| Endpoint-A + Löwdin | 0.08 | $2.7909\times10^{-7}$ | $-2.0040\times10^{-9}$ | 0.7181% | 0.999824 | 0.6808% |

Mother 的主峰时间甚至漂移到 22.95/23.60 fs，电流与极化导数的一致性显著
破坏；这已经不是小平台残差。两种 Löwdin 路线则保持正确主峰位置、低平台
偏移和高相关性。

### 7.3 跨时间步稳定性

以各方法的 $\Delta t=0.05$ fs 为参考，将 0.08 fs 插值后比较：

| 方法 | 电流 RMS 差异 / 参考峰值 | 电流最大差异 / 参考峰值 | 极化 RMS 差异 / 参考峰值 | 极化最大差异 / 参考峰值 |
|---|---:|---:|---:|---:|
| Mother，无 Löwdin | 60.57% | 137.71% | 0.5179% | 0.8927% |
| legacy-H + Löwdin | 0.4282% | 0.9114% | 0.1951% | 0.2627% |
| Endpoint-A + Löwdin | 0.5569% | 1.3247% | 0.2593% | 0.5729% |

这组测试支持两个判断：

1. full-band Löwdin 对大时间步电流稳定性具有决定性作用；
2. Endpoint-A 没有优于 legacy-H + Löwdin，后者在本组跨步长指标中反而略小。

### 7.4 极化平台与线性介电常数

对平台期多个小窗口分别平均极化并拟合线性介电常数，得到：

| 版本 | $\Delta t$ (fs) | $\epsilon_r$ 拟合值 | 窗口标准差 | 窗口峰峰值 | 每 10 fs 线性漂移 |
|---|---:|---:|---:|---:|---:|
| Mother，无 Löwdin | 0.05 | 3.12556 | $7.74\times10^{-4}$ | $2.17\times10^{-3}$ | $-1.04\times10^{-3}$ |
| legacy-H + Löwdin | 0.05 | 3.12280 | $2.23\times10^{-4}$ | $5.78\times10^{-4}$ | $-1.55\times10^{-4}$ |
| Endpoint-A + Löwdin | 0.05 | 3.12280 | $2.23\times10^{-4}$ | $5.69\times10^{-4}$ | $-1.57\times10^{-4}$ |
| Mother，无 Löwdin | 0.08 | 3.14061 | $5.90\times10^{-4}$ | $1.84\times10^{-3}$ | $-1.78\times10^{-3}$ |
| legacy-H + Löwdin | 0.08 | 3.12815 | $2.29\times10^{-4}$ | $6.29\times10^{-4}$ | $-8.96\times10^{-5}$ |
| Endpoint-A + Löwdin | 0.08 | 3.12815 | $2.28\times10^{-4}$ | $6.27\times10^{-4}$ | $-9.74\times10^{-5}$ |

两种 Löwdin 路线在相同步长下的 $\epsilon_r$ 几乎相同，平台窗口波动和长期
漂移也明显小于 Mother。Mother 的极化曲线仍可保持相对平滑，因此单看极化
外观会低估电流层面已经发生的失稳；$J=dP/dt$ 一致性是更敏感的联合判据。

## 8. 已验证、强证据与待验证

| 层级 | 结论 |
|---|---|
| 已验证 | current1 分项严格闭合，未发现公式漏项或总账接线错误 |
| 已验证 | observable 矢势时间层和相干中点电流只产生约 0.6% 的小影响 |
| 已验证 | 端点态曾使用中点 $S$ 归一化；改用端点 $S$ 后 shift 降低约 85.6% |
| 已验证 | 旧逐带归一化不能消除非对角 $M_{mn}$ |
| 强证据 | full-band Löwdin 将 $M-I$ 压到机器精度，并使 shift 累计改善 99.41% |
| 强证据 | 25 fs 的 $J_y-dP_y/dt$ 高度一致，大时间步下修复版明显更稳定 |
| 已验证 | Endpoint-A 与 legacy-H + Löwdin 很接近，主要存在小量时间错位 |
| 待验证 | 占据/活动子空间 Löwdin 是否与 full-band 在各体系中等价 |
| 待验证 | 金属分数占据、强激发、HSE、spin、GPU tensor 路径 |
| 待验证 | 无场长时守恒、时间反演、长时吸收谱和多台阶场 |

## 9. 数据与分析资产

本报告数字来自以下已有机器可读结果：

- figures/three_stage_current_polarization_metrics.json；
- figures/current1_lowdin_jy_dpydt_metrics.json；
- results/endpointA_fullband_lowdin_ab_20260727/metrics.json；
- analysis/mos2_bigdt_25fs_20260728/metrics.json；
- analysis/mos2_bigdt_25fs_20260728/dataset_metrics.csv；
- analysis/mos2_bigdt_25fs_20260728/cross_dt_metrics.csv；
- analysis/mos2_bigdt_25fs_20260728/same_dt_method_metrics.csv；
- analysis/mos2_bigdt_25fs_20260728/dielectric_plateau_fit/dielectric_summary.csv。

上述生产输出和图片不上传源码仓库；仓库只记录结果数字、分析口径、版本提交和
本地资产路径。完整历史说明见：

- docs/provenance/SCIENTIFIC-LINEAGE.md；
- docs/provenance/ABACUS_周期体系电流bug调试阶段总结_20260727.md；
- docs/provenance/ABACUS_周期体系RT-TDDFT正交约束修复技术说明_20260729.md。
