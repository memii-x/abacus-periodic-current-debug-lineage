# 半程传播与对称恢复：先过原始曲线门

对归一化 shifted-erf 场，令 $t_0$ 为场的物理中心。理想连续场满足

$$
E(t_0+\tau)+E(t_0-\tau)=F,\qquad \dot E(t_0+\tau)=\dot E(t_0-\tau).
$$

因此可以提出候选恢复规则

$$
P(t_0+\tau)+P(t_0-\tau)\approx2P(t_0),\quad
F_i(t_0+\tau)+F_i(t_0-\tau)\approx2F_i(t_0),\quad
J(t_0+\tau)\approx J(t_0-\tau).
$$

用户指出 HfO₂ 电流结果有问题，本次正例明确排除 HfO₂、GaP 和铌酸锂。对不需要场减零场、只减同一轨迹初始 Berry 常数的完整单场轨迹，使用：

- MoS₂ PBE/TZDP `24x24x1` 的 x/y；
- AlP PBE/TZDP `10x10x10` 的 x/y/z；
- NaCl PBE/TZDP `10x10x10` 的 x。

重算得到：

- `E(t0+tau)+E(t0-tau)=F` 的采样残差不超过 `0.031% RMS`；
- `J_parallel` 左右对称 RMS `0.709--2.335%`，峰值 `1.220--4.187%`；
- `P_parallel` 中心对称 RMS `0.591--2.119%`，峰值 `0.915--3.192%`；
- 同向逐原子力的最大 RMS `0.062%`，最大峰值 `0.164%`；
- 积分 `J→P` 相关为 `0.999970--1.000000`。

MoS₂ z 的场向 P 为数值零，J/P 也不形成可解释闭合，因此不作为正例。结论是：这些剩余材料支持把 P/F 和 raw-J 镜像写成候选验证门，但尚不能证明生产级逐点恢复，更不能直接宣称节约一半时间。下一步必须用同一输入做真正半窗截断与留出重建，明确 `t0` 不落在输出网格时的插值规则，并同时保留 raw-J、积分、绝对幅值和噪声门。

证据入口：`data/systematic-rt-p1-20260917/{MoS2_E1e5_{x,y},AlP_E1e5_{x,y,z},NaCl_E1e5_x}/`、对应 `analysis/systematic-rt-p1-20260917/figures/`。
