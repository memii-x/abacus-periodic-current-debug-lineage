# 字段选参与半程镜像采样中心

## 为什么改变 `eta` 会改变所选的 `k`

当前 shifted-erf builder 先以

$$
k_{warm}=\frac{E_g}{2\hbar\sqrt{\ln(1/\eta)}}
$$

给出 $k$ 搜索 warm start；随后扫描 $k,c$，并要求所有指定时间步的 stage 谱都满足

$$
\Lambda_h(k,c)\le\eta.
$$

最后按总传播步数、闭合窗和最大残余等目标，从可行候选中重新选择。因而改变
`eta` 会同时改变 warm-start 区间与候选可行域；选出的 $k$ 变化约 $0.04$ 不代表
对一条固定场曲线做纯水平平移，也不是通用的线性换算。源码实现见
`tools/rt_field_builder.py` 的 warm-start、候选扫描和 $Λ_h\le\eta$ 门。

`eta` 只是离散 stage 谱上的工程约束，不保证真实材料中无激发，也不等价于
传播误差或物理响应收敛。

## 非网格镜像中心

当物理中心 $t_0$ 不落在采样网格时，不能把左侧最近样本当成中心。应先线性插值
得到精确 $Y(t_0)$，并对每个反射时刻 $2t_0-t$ 插值；否则中心偏移一个采样步会
污染 $2Y(t_0)-Y(2t_0-t)$ 的镜像残差。力镜像的修正诊断图为：

- `../../../../tmp/symmetry-platform-check-20260921/force_mirror_residual_corrected.png`
- `../../../../tmp/symmetry-platform-check-20260921/force_platform_overlay_corrected.png`

这些图验证的是网格中心修正后的完整轨迹对照，不是截断半窗留出、步长收敛或
生产级节时验收。
