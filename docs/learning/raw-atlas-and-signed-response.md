# 原始曲线、符号闭合与张量约定

## 原始步长图集

当前入口是项目 `analysis/dojo-linear-raw-by-dt-20261014/index.html`，生成器 `build_raw_atlas.py`。材料→步长→场方向，72组/648图；每图先native有场/零场，再直接差值。J/P保留初值，P按日志C/m²方向矢量和晶格重建Cartesian；96 run 本次没有分支修正。F逐原子，不平均、不平滑、不跨dt混画。输入/输出/NPZ/图的hash见该manifest和[审计核验](../research/audits/2026-10-15-artifact-evidence.json)。

旧 `analysis/dojo-linear-timestep-20261014/` 的overlay/h²外推保留为历史诊断：旧“raw”J/P实际扣过初值，旧mean-force不能验收逐原子收敛。AlAs Ey/Fy后续六MD_dump/169帧揭示Al与As的dt依赖振荡不同，均值掩盖异常。逐原子报告在 `AlAs-y-atom-resolved-20261014/summary.json`；振荡原因仍open。部分旧HfO2包缺INPUT/KPT，manifest明确引用原提交模板而不伪造历史身份。

## 有符号J/P闭合

脚本 `analysis/alp-alas-nonlinear-sign-audit-20261014/audit_sign.py` 使用 TD_OBSERVABLE_SAMPLE 的真实钟：current index=istep+1，不能直接index×dt。J原生换算因子2.3653370109433897e18，P用打印Cartesian C/m²，前向导数放在中点并与中点J比较，积分用梯形；不平滑或任意缩放。

原++轨迹的DeltaPx与积分Jx同为负，端点幅差1.36–1.93%；AlP1E瞬时ramp残差27.55%、corr .553，因此符号/积分一致不等于微分闭合或张量验收。结构是Al-FCC/anion+quarter取向的反演或x镜像，chi_xyz会翻号。PRL89,117602未明确坐标；PDF p3的chi2定义与项目常用展开有factor4差，文献定义和坐标对应保持open，不能默认为排版错误。

新65d85b分支的order2由INPUT `berry_link_order=2`选择；旧环境变量不再选算法。leading-band Berry视图不修改fractional density weights。四符号/多步长/幅值完整矩阵没有整体授权；当前仅54126–54133八个dt.01正号/零场、mirror-x与reduced控制已提交，当前状态未核。下一步先检查这八例的运行/身份/真实活动算法及响应，再决定缺符号控制，不自动扩张矩阵。
