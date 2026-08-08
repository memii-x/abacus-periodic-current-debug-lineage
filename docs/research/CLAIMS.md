# 结论账本

| ID | 状态 | 结论 | 证据 | 边界/下一步 |
|---|---|---|---|---|
| C-001 | supported | HSE/sHG 输入密度 HFX 相位符号错误是原始 Pa/Pb 大漂移的根因。 | B-20260727；6×6、8×8 old/patched | 不自动推出 current2 已正确。 |
| C-002 | supported | MoS₂ ramp 平台漂移主要由传播子空间正交性丢失驱动，Endpoint-A 时间层不是主导项。 | 基线；`metrics.json` 中无 Löwdin shift/peak .8126/.6977，Löwdin .002239/.007217 | 适用于已测 ramp 条件。 |
| C-003 | supported | 分布式 full-band Löwdin 与旧 rank-0 实现数值等价。 | AlP dt=.02 fs 相对 RMS `7.32e-5`、最大差 `3.84e-12`、峰值比 `.9999958` | 等价性不等于 full-band 算法物理上最终正确。 |
| C-004 | supported | full-band Löwdin 后残余电流仍有显著有限时间步误差。 | AlP dt=.01/.02/.04/.08；45–50 fs 均值 `3.08e-10/3.71e-10/6.46e-10/1.84e-9` | 需 occupied-only 和更小 dt 对照。 |
| C-005 | supported | HHG 比低频极化更敏感于正交处理/空带处理。 | P RMS 约 .2%，J RMS约2–4.3%，H3 强度差最高约45.7% | 方法标签与运行身份已由指标包和 registry 交叉核对。 |
| C-006 | provisional | 减少 nbands 会减弱部分时间步敏感性，但不是 J≠dP/dt 的唯一根因。 | n32/n42：J RMS .564%/.02 fs、2.18%/.04 fs；NRMSE仍约9% | n32 是代理实验，不是 occupied-only。 |
| C-007 | excluded | “吸收谱 full-band Löwdin 与 native 在机器精度重合，因此 Löwdin 对吸收谱无影响”。 | 所谓 Löwdin r6 实际 runtime 为 `slurm_125_abacus_std_para_f09748a`；并未使用 Löwdin binary | 原表和图只可视为近同算法复现；需重跑正确 A/B。 |
| C-008 | supported | Endpoint-S 与 native 在 MoS₂ 吸收谱 dt=.0048 fs 下近机器精度重合。 | J 最大相对差 `2.28e-11`；频谱 `6.01e-12` | 仅一个 dt，不能外推至强场 HHG。 |
| C-009 | provisional | occupied-only 是比 full-band Löwdin 更物理一致的方向，因为全带变换可混合占据/空带并改变 `CFC†`。 | 数学推导、代码与 smoke；Runs 47955/47995/48050 完成 | 缺与 legacy/Endpoint-S/full-band 的正式定量科学 A/B。 |
| C-010 | supported | 中点 H/S 只服务传播；端点状态的 Löwdin、电流、能带应使用端点 H/S/A。 | endpoint-H/S 设计、测试和版本 `da491848...` | 科学收益仍需 Runs 47955/47995 分析。 |
| C-011 | provisional | 当前证据不支持分布式 Löwdin 新代码存在逐步线性内存泄漏。 | 256 次 helper、ASan/LSan、短 RT RSS | 不是对所有规模的内存上界证明。 |
| C-012 | supported | MPI×OpenMP 最优布局依赖体系；并行布局不改变已测科学结果。 | AlP 最快32×2、MoS₂最快4×16；第30步电流差约1e-17 | 性能数字来自特定机器和规模。 |
| C-013 | hypothesis | HSE current2 的 cell_nearest 重映射后再乘 A 相位可能破坏规范一致性。 | 源码路径差异；patched full-run Jx–dPx/dt corr约.835、NRMSE约.506 | 尚无决定性源码 A/B；不可写成根因。 |
| C-014 | excluded | “初始零占据带必须作为独立轨道传播才能表示激发”。 | 固定占据封闭体系中激发表现在占据 TD 轨道的 Hilbert/AO 演化 | 金属/分数占据需活动空间阈值与缓冲带设计。 |
| C-015 | supported | `full_post_verified=0` 且 post 指标为 `nan` 表示该步未做完整复核，不表示发散。 | `td_lowdin_verify_freq` 实现及输出语义 | 仍须检查实际执行的 Löwdin与有限性保护。 |
