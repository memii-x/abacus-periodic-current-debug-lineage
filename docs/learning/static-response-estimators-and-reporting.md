# 静态响应估计、原始闭合与交付值

这里维护跨主题复用的估计口径。具体数字、轨迹和图仅链接原分析，不复制整套结果。审计依据见[10/26证据](../research/audits/2026-10-26-artifact-evidence.json)。

## 半程预测与实测平台

RT-BEC原生运行、半程预测、静态导数与独立FD是不同层次。已有实现按每个步长各自的真实t0插值，以初期三点均值为基线，先构造反射平台，再用同一物理问题的双步长估计：$Q_0=(4Q_h-Q_{2h})/3$。两点总能定义截距，不能独立证明$h^2$渐近区。FD只用于留出比较，不用于挑中心、场宽、正则强度或张量。

方向规划的静态张量可辨识秩与每方向保场子群的K约简是两个问题。母态完整BZ一次SCF，分支传播实际K数、母态/布局/二进制身份都要核对。current/force/Berry各有原生采样钟；预测点不是新增观测。技术与脚本正文见[既有METHOD](../../../../analysis/linear-response-convergence/bec-materials/METHOD.md)、[analyze.py](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/analyze.py)。

## ASR与参照的解释

均匀静态BEC修正为 $Z_a^{ASR}=Z_a-\frac{1}{N}\sum_bZ_b$。保留原始张量、修正量与对称恢复残差；修正后电中性或完全等价的对称原子不能作为独立精度证据。小分量同时列绝对差与有明确分母门的相对差；BEC一般不要求$Z_{ij}=Z_{ji}$。逐原子索引须同时区分全局编号与元素内编号。

介电参照PYATB不是FD；$\epsilon_\infty=I+\chi$，比较epsilon和chi时分母不同。含真空MoS2采用完整超胞体积，不凭空指定二维厚度。HfO2 FD设置不匹配就只能作跨设置上下文。平均约$10^{-3}e$不等于每个张量分量都在此界内。结果与未决性见[Dojo235报告](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/REPORT.md)。

## J与P的严格原生闭合

用原始相邻P差分放在区间中点，与同一时刻的端点J平均比较；用原始J梯形积分和$P(t)-P(0)$比较。逐一报告峰差、相对RMS及积分误差；相关系数、投影拟合幅比和真实绝对峰不是同一量。不得为闭合而拟合scale/lag/平滑或默减电流初值。Berry先在晶格方向展开，再转Cartesian；混合SI与e/bohr²记录会产生错误。近零横向分量不报无意义相对比。

已有复算入口：[51895](../../../../analysis/current-polarization-consistency/dojo-tzdp-jp/plot_hse_51895.py)、[728467](../../../../analysis/current-polarization-consistency/dojo-tzdp-jp/analyze_mos2_complete.py)。前者严格闭合优于后者，但设置不同，不构成单一原因控制。

## 非线性、奇偶与交付取值

固定共同钟、基线和线性权重时，奇偶投影/扣初值与Richardson可交换；自适应窗、拟合权重或lag不同则不可直接交换。LiNbO3 even force采用$(F_++F_-)/2$后扣本身初值，E²+E⁴多幅值拟合中的B2是二阶力导数的一半。AlP横向Ex=0路径使用$\Delta F_x=\kappa E_yE_z+\beta(E_yE_z)^2+\cdots$，单幅值有效kappa不等同于多幅值B2；不额外加2。AlP当前取向C2y/C2z禁止该横向路径的总三次单项式，不禁止所有三阶张量。

当前[18原子交付表](../../../../analysis/alp-alas-cross-force-coefficients-20261009/force-extrapolation/delivery-table.csv)保留AlP实际dt.01/SCF1e-7与Li实际dt.01/SCF1e-10，不采用AlAs力或force timestep extrapolate。历史极化估计51.4/83.8/61.2pm/V的展示不改变其跨阈值/预测条件。AlP旧dt.02三幅值高阶模型支持小污染的敏感性诊断，不精准测得任意高阶张量；不能推广为dt.01多幅值验证。详见[原force分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/force-extrapolation/README.md)。
