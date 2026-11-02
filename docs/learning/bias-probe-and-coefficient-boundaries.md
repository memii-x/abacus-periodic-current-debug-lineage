# 偏置探针与系数采用边界

- [AlAs唯一分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/README.md)：own initial、匹配双步长、三幅值E²+E⁴；h²是假设，四符号/零场仍缺。[周期力脚本](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/probe_periodic_force.py)按场幅共享频率，各dt/species独立常数和相位；2E/3E约1.00/.67fs，全窗选频不是交叉验证。本审不执行会覆盖原结果的writer。
- [Note采用](../../../../analysis/systematic-rt-manuscript-20261021/nonlinear-force-asr.json)：匹配h²外推后完整原胞C2/C4分别减atom mean，再平台/同种均值；raw与polarization不变。投影是采用规则，不证明瞬时raw force应满足约束。C-111旧表为历史，C-112指当前；图件A/B预览尚待选择，数值曲线与样式分开。
- [BTO匹配电流](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/compare_bias_current.py)及[网格入口](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/compare_subgroup_meshes.py)：先同源binary/INPUT/STRU/KPT及连续step/共同窗；保留raw xyz，不平滑/减均值，分开检subgroup−full与12full−8full。8.4–10fs平台与9–15fs尾窗不混用；代表点数缩减与总耗时分别记录。
- [原谱实现](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/REPORT.md)：paired dark subtraction、实际probe clock、共同窗和half-amplitude。短时间不等于弱幅度；不同剩余窗峰形差可能来自分辨率。run.exit0不代替应用收尾，SIGTERM保留；zero_probe/网格不足时不推bias-versus-zero吸收。
- [模式与光谱知识](../../../../studies/rt-tddft-dialogue-knowledge/11-photoinduced-forces-soft-modes-and-bias-relaxation.md)：力与刚度、模式投影与电子通道、峰与band/k权重分开。HSE校准/PBE内部对照是策略，不扩大执行授权。
- 后台排障正文仅在[research-ops](../../../../studies/research-ops/README.md)：API/CLI→后台控件→必要前台，自行读取结果；发送成功不代表生效。轻量单线程读/拟合/绘图不因科学核数登记满停止；VPN已连接不盲目重连。静默窗口按根AGENTS现行01:00–10:00。

证据：[逐项状态](../research/audits/2026-11-02-item-classification.json)、[本审核验](../research/audits/2026-11-02-artifact-evidence.json)。
