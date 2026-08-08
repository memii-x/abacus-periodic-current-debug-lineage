# 可复用知识

- Review packet 只表示拟议配置；只有获得真实 scheduler Job ID 才创建 Run；最终完成状态以 Run registry 中 scheduler history 为准。
- `nan` 必须结合语义字段解释。对抽样 Löwdin 验证，`full_post_verified=0` 时 `nan` 是“未计算”。
- 近基态 ramp、线性吸收谱和强场 HHG 对传播缺陷的敏感性不同，不能跨 observable 直接外推。
- 降低 SCF 阈值只减小同一电子步内的非线性残差，不能消除时间积分截断、时间层错误或正交流形漂移。
- 中点传播与端点 observable 是两个问题：前者需要中点 H/S/A，后者需要与 `C_(n+1)` 同层的端点 H/S/A。
- 固定整数占据时，电子激发不要求把初始零占据带当作独立传播轨道；金属或分数占据体系需显式活动空间政策。
- k 点并行与每个 k 点内部带矩阵并行是两层结构；分布式 Löwdin优化后者，不取消 k-pool。
- `nbands=32` 是减少求解带数的代理，不等价于“完整表示、只传播占据活动列”。
- 运行名、分析脚本标签和真实 executable/runtime 可能不一致；科学结论必须核对 Run registry 或 provenance。

## 可复用资产

- `analysis/analyze_mos2_bigdt_25fs_sixway.py`
- `analysis/fit_mos2_plateau_dielectric_sixway.py`
- `analysis/mos2_excitation_absorption_20260731/analyze_completed_excitation.py`
- `results/hhg_alp_20260801/`
- `results/alp_single_n32_fixedocc_analysis_20260802/`
- `worktrees/beta7-current1-distributed-lowdin-hfx-20260730/docs/provenance/`
