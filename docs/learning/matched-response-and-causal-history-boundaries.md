# 匹配响应与因果history的证据边界

本文只集中方法入口；结果正文在既有分析中维护。

- 初值采用本轨迹native Q0；旧三点均值结果保留在[baseline sensitivity](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/baseline-sensitivity/report.html)，不能把确定性早期变化称独立噪声。
- [Li匹配分析](../../../../analysis/linbo3-sg15-dojo-field-zero-20260929/nonlinear-parity/dt-convergence/report.html)：own-Q0后正负半和/差，每native共同时间跨幅值拟合，再作匹配h²外推与窗口统计。chi3的9.87(11.48)×10⁻²¹m²/V²是1+3+5与1+3两种模型，不是统计误差；三幅值拟合三系数是插值，高R²不验证模型截断。
- [AlP完整六轨迹](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/complete-series-20261028/README.md)：23–31fs、81帧、正号yz三幅值，原始响应先(4Q.01−Q.02)/3再拟合；保留符号与逐原子值，不做ASR。两步长假定h²而非证明，endpoint接缝一致只属必要检查。
- [PYATB匹配参照](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/hfo2-pyatb-matched/README.md)：固定SCF矩阵后再隔离版本、optical grid、eta、omega上限和domega；40eV不因10/40差异变小自动收敛。六材料SCF/光学网格和RT网格分别保留。
- [严格J/P脚本](../../../../analysis/current-polarization-consistency/dojo-tzdp-jp/plot_sg15_stronger.py)：native forward差分对应midpoint、端点J平均、raw梯形积分；无拟合缩放/平滑/移时。跨方向/basis/k/order不作场强单变量结论。
- [因果history负门](../../../../analysis/quasistatic-defect-theory/causal-history-zero-field-stability.md)：每步inner/H/Gram闭合不排除跨步增长；真实SCF、局部阶数、zero稳定性、驱动精度和总成本分别检验。adaptive continuation只能提供候选稳定机制，不能凭35节点或小步长kernel阶数宣称材料通过。

来源：[本轮逐条覆盖](../research/audits/2026-10-29-item-classification.json)。本轮只复算C-110，不重新执行科学轨迹或全量张量拟合。
