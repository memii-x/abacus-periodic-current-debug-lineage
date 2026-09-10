# 对称性 MPI、观测量采样与布局边界

## 1. 三层状态不能混写

对称性恢复至少有三层验收：

$$
\mathrm{DMK}\rightarrow\mathrm{DMR}\rightarrow\{\rho,J,F,P\}.
$$

某一层通过不自动推出下一层。当前Route-A只在显式门控、$KPAR=1$和短程2/4 MPI参考路径中有多步电流与离线layer证据；默认多MPI仍fail-closed。DMR全局相对Frobenius已较小，但最大绝对差与full/full rank布局噪声同量级，阈值需要独立校准，不能静默放宽。

## 2. cache的作用域由调用路径决定

`DMK_full`原位刷新和可复用DMR workspace只帮助`td_field_symmetry=true`时从代表k恢复full-BZ的重复工作。普通full-BZ传播不填充这套`DMK_full`，因此：

$$
\Delta t_{\mathrm{restore}}<0 \not\Rightarrow \Delta t_{\mathrm{generic\ HSE}}<0.
$$

HfO₂同binary生命周期A/B显示workspace阶段和`restore_dmr`局部耗时明显下降，但总墙时几乎不变；这只支持局部归因，不是材料级speedup证书。

## 3. current路径与泛函是独立开关

`out_current=2`选择Hamiltonian/commutator current实现，其timer虽名为`cal_current_exx`，PBE/PBEsol同样可能进入该路径。它不表示输入使用HSE。`out_current=1`选择velocity-operator current路径，可避开full-HR/rR构造，但两种输出仍须在具体体系和frame下验证。

## 4. 物理时间采样不改变传播步长

`td_observable_interval`和dense-window参数只控制current/Berry输出时刻，不改变电子传播步长$\Delta t_{\mathrm{TD}}$：

$$
n_{\mathrm{stride}}=\max\left(1,\operatorname{round}\frac{\Delta t_{\mathrm{out}}}{\Delta t_{\mathrm{TD}}}\right).
$$

dense window内使用更密stride，窗外恢复regular stride；restart仍由`out_freq_td`控制。比较不同$\Delta t_{\mathrm{TD}}$时必须先按真实物理时刻对齐，不能把输出稀疏化误当作传播误差。

## 5. 小横向分量需绝对量与相对量并报

对近零分量$J_\perp$，单独使用

$$
\frac{\|\Delta J_\perp\|}{\|J_\perp\|}
$$

会因分母接近零而失真。应同时报告绝对差、相对于主响应的scale，以及该横向分量是否由晶体对称性允许。exact-coordinate MoS₂控制显示驱动$J_y$强闭合、弱$J_z$改善，但不能由此把跨host差异全归因于坐标小数。
