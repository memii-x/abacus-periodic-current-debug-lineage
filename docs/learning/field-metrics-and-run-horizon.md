# 电场指标、投影诊断与真实传播时长

审计日期：2026-08-31。适用于已明确连续场、物理窗口和版本的比较；不是通用精度阈值。

## 首步幅度、平均斜率和插值误差

令 $S(t)=\tfrac12\operatorname{erfc}[k(t_0-t)]$、$c=S(0)$，归一场为

$$
E(t)=F\frac{S(t)-c}{1-c},\qquad q_1=\frac{E(h)}F.
$$

$c$ 是原始sigmoid的左尾，不是实际初始场；$E(0)=0$。$Fq_1/h$ 是第一时间区间的平均绝对斜率，只有 $h\to0$ 时才趋近 $E'(0)$。固定 $q_1$ 随步长重求 $t_0$ 会改变连续场，不是同场时间步收敛。

端点线性重构 $L_n(t)$ 满足两端误差为零。应分别报告

$$
\eta_{\infty,n}=\max_{[t_n,t_{n+1}]}|L_n-E|,\quad
\mathrm{MSE}_n=\frac1{h_n}\int_{t_n}^{t_{n+1}}(L_n-E)^2dt,\quad
\mathrm{RMS}_n=\sqrt{\mathrm{MSE}_n}.
$$

最大误差需检查区间内 $E'(t)=s_n$ 的驻点，不能把第一步幅度或中点误差直接当最大误差；非均匀网格的全窗RMS按时长加权。现有脚本的二次函数解析值、erf曲率界、积分细化及固定 $c,kh$ 缩放检查已复现。

## 三类谱与两种误差

区分理想全线 $G_{\rm full}$、实际有限因果窗 $G_{[0,T]}$、端点线性重构导数谱

$$
G_h(\omega)=\sum_n\Delta E_n e^{-i\omega m_n}
\operatorname{sinc}(\omega h_n/2),\qquad \operatorname{sinc}(x)=\frac{\sin x}{x}.
$$

这个求和已包含积分，不能再乘 $h$。均匀网格若输入FFT的是斜率 $\Delta E/h$，才需乘 $h$，并保留中点相位。$|G_h-G|$ 是复谱误差，不等于幅值之差；打印舍入另算一层。

$$
G_h-G_{\rm full}=(G_h-G_{[0,T]})+(G_{[0,T]}-G_{\rm full}).
$$

前项是重构离散误差，后项是截断/有限窗/归一化差异。FOH是分析模型，不自动证明特定ABACUS版本内部采用同样的场或Hamiltonian插值。

## 谱权重不是实测电子数

$I_2=\int_{\mathcal B}|G/F|^2d\varepsilon$ 是谱平方积分，单位为eV；开平方才是L2范数。材料加权指标定义为

$$
W_p=\int_{\mathcal B}\sigma_{\rm abs}(\varepsilon)
\frac{|G(\varepsilon/\hbar)|^2}{\varepsilon^p}d\varepsilon,\quad p=2,3.
$$

$W_2/W_3$ 分别是线性响应下的能量/激发数倾向代理，已包含场幅平方，不能再乘一次 $F^2$。比例必须注明分母、材料谱、方向、窗口和单位。48790对照的0.204%/0.243%与历史慢场对照的98.5%/78.9%使用不同分母，都不是总电子数的百分比。

同frame投影量应称为相对指定参考子空间的泄漏；有限场下可以包含可逆混合。保留零场和有场原始量、时长、k网格及参考子空间，再讨论excess。零场相减不自动产生严格上界，两步长也不能自行证明二阶收敛。

## 场持续步数不等于实际传播总步数

da491谱系WS₂ 48423实际使用 `td_dt=.01`、`estep_per_md=500`、`md_nstep=1`。虽然 `td_tend=2500`，current输出只有501行，按当前提取口径覆盖到5.00 fs。49028仅把 `estep_per_md` 改为2500；截至本轮仍运行中。

因此不能跨版本使用草案中的 `estep_per_md*(md_nstep-1)` 或“md_nstep=1只得初态”作为通用公式。必须记录版本、字段语义、实际输出电子步和末端物理时间。改变dt时，分别检查场时序、传播时长和输出间隔。

## 证据与入口

- 项目根下 `studies/field-design/README.md`（原 `FIELD_METRICS_KNOWLEDGE_BASE.md`，draft v0.2；传播时长段保留上述限制）。
- 项目根下 `analysis/field-metrics-audit-20260830/AUDIT.md`、`check_interval_metrics.py`。
- 项目根下 `results/ws2_2p80_dt_and_pm_20260828/analyze_ws2_2p80.py` 及 `tables/summary.json`；本轮复用其数值函数核验，没有重生成图表或重跑科学作业。
- [统一审计报告](../research/audits/2026-08-31-unified-project-memory-audit.md)保存分类、哈希与尚未闭合的证据范围。
