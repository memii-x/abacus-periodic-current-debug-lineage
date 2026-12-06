# 12 月 3 日项目记忆审计

对照[12 月 2 日冻结](2026-12-02-input-manifest.json)，[本次冻结](2026-12-03-input-manifest.json)有 111 份待审记录和 821 个会话结束标记。其中 8 份记录、17 个标记发生变化，907 个对象未变。唯一缺席的待审记录已在 12 月 2 日归档。变化标记中 10 个无 transcript 路径，7 个路径可读，均保留待独立覆盖。未变处置沿用[上次报告](2026-12-02-authorized-sync-and-claims.md)。

| 冻结来源 | 条目与分类 | 核证及中央落点 |
|---|---|---|
|20261117-163624-bto-biased-relaxed-structure-package-review.md|51 refinement，强场固定离子暂缓，可动离子图交付。|已对原指标的 3557 帧、末帧 35.56 fs、Ti 偏心和受力。50 fs 仍待收尾。CURRENT、RUNS。|
|20261202-190259-soc-reduced-fixed-frame.md|1 new，SOC 固定框架初版。2 refinement，4³ Si 配对与强场残差。|原回执支持 12 项 CTest，以及初版 PBE 38.80→34.76 s、HSE 24.96→22.69 s。RI 子程序 17.37→17.66 s，强场协变残差在全 k 对照也出现。VERSION_LINEAGE、TEST_FAMILIES。后继版本另有测试。|
|20261202-194600-cof2.md|1–2 refinement，资源和方案。3–4 new，分配及官方构建。5 refinement，用户要求保留。|保留现有分配，构建引用 SHA 回执。全 k 静态三档 U 的 SCF/带边表另核，105 点约化的三组未收敛。SOC+U 虚时及实时移交待验。CURRENT、IDEAS、RUNS、AUDIT_GAPS、TEST_FAMILIES。|
|20261202-200343-soc-hse.md|1–2 refinement，V3、反向自旋块和中间性能。3 supersession，f43a9d2d 主线优化。4 new，三路同版本计时。|发布回执和快照支持 16 项 CTest、四组续算。6³ Si 总墙时 PBE 49.40/36.09 s、HSE 28.79/21.78 s。三路的 1.69×/1.46× 是传播阶段标量/SOC 加速。CURRENT、CLAIMS、KNOWLEDGE、VERSION_LINEAGE、TEST_FAMILIES。|
|20261202-235124-cof2-rt-hubbard-current-and-spinor-force-develop.md|1 new，两条隔离开发线的授权及分工。|原交付回执互证相同基线和不同分支。版本和阶段验收见 CURRENT、VERSION_LINEAGE、TEST_FAMILIES。CoF₂ 材料门继续保留。|
|20261203-000001-nspin4-hybrid-gauge-force-development.md|1 new，非共线力候选。2 refinement，局部检查与静态/零场对照。3 conflict，SOC 初态和有限场验收。|核远端完整 SHA、原数组重算静态 FD 差 6.91153e−5 eV/Å。原负责人测试两档混合未收敛，已登记下一触发。AUDIT_GAPS、KNOWLEDGE、VERSION_LINEAGE、TEST_FAMILIES。|
|20261203-000944-rt-onsite-hubbard-current-isolated-implementatio.md|1–2 new，Hubbard 电流实现。3 supersession，完整构建交付。4 conflict，+U 材料闭合。5 refinement，资源收尾及索引交接。|核远端完整 SHA 和 U=0 指标。FeO +U 闭合及双自旋首步异常保留，原负责人已交付失败说明。KNOWLEDGE 挂回 E02，AUDIT_GAPS、VERSION_LINEAGE、TEST_FAMILIES。原共享分析索引由其写者维护。|
|hse-phase-sync-20261202.md|1 new 历史节点，PR8170 的 HSE 相位同步。|8 项 CTest、12 条测试及比较回执。核四配置的基线及重启电流、Berry 和所列矩阵差均为零。VERSION_LINEAGE 已覆盖整条，发布和冻结复核后可归档。|

固定离子 SOC 与 HSE 主线按版本引用测试，Hubbard 电流与非共线力各保留在独立分支。当前主线和两个候选分支的完整 SHA 已现场回读。BTO 的 35.56 fs 图更新了作业 734859 的输出覆盖，50 fs 仍待原生终态。CoF₂ 的构建与资源分配分别登记，零偏置静态结果及其收敛对照来自原结果表。[SOC 主线结果](../../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/README.md) · [轨迹指标](../../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/mobile-direct-20261202/metrics.json) · [CoF₂ 自洽表](../../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/official-67d6746/static-scf.tsv)

两项开发失败已见原负责人最终交付及后续判据。Hubbard 电流须先隔离 FeO 原基线 J/P 链，非共线力须先解决 SOC 初态并补同态有限场总力差分。现有失败键分别为 c9f97ae8/FeO-U5/原闭合指标/01a23773-89a7 与 0c10e778/Si-SOC/verification-soc-mix04/01a23773-8624。未发现需要再次派发的未接办故障。[电流原报告](../../../../../analysis/rt-code-maintenance/history/rt-hubbard-current/REPORT.md) · [力原交付](../../../../../data/rt-spinor-hybrid-force/delivery.json)

八个中央入口已整理。归档范围为已独立完整覆盖的 HSE 相位同步记录，其余七份因仍有未决项或部分历史证据受限而保留。会话标记全部保留。查阅既有证据和轻量复算是本轮操作范围。
