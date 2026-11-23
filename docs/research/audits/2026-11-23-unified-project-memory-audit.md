# 11月23日统一审计与整理

[本次冻结](2026-11-23-input-manifest.json)对照[11/19收尾冻结](2026-11-19-closing-manifest.json)，95份pending、759个SessionEnd中，10份delta和59个marker变化，785个对象未变；1份缺席为上轮已归档同步handoff。未变未决处置沿用[上轮报告](2026-11-19-unified-project-memory-audit.md)。变化marker路径为{'可读': 7, '未提供路径': 51, '缺失': 1}；本轮未做独立完整会话覆盖，全部保留。

|源文件|条目及分类|证据处置、目标与清理|
|---|---|---|
|20261029-154627-alas-note-update-and-critical-audit.md|148 new：Word附件；149 refinement：英文LaTeX；150–151 supersession：最终分组及标题；152 refinement：最终包。|已验ZIP恰含PDF和两份TeX、CRC及逐字节匹配当前交付文件；本审未重新渲染PDF/Word。CURRENT、KNOWLEDGE，保留整份旧稿件delta。|
|20261116-171628-publish-issue8285-spin-current-pr-after-independ.md|13 refinement：最终HSE阈值/Autotest；14 supersession：PR8321合入上游。|原生fixed3项通过、old明确在current第2行失败；最终完整head/merge及9工作流、2docs回执已核。CURRENT、AG-83、VERSION_LINEAGE。旧ASE精确根因仍保留未知；整份保留。|
|20261117-163624-bto-biased-relaxed-structure-package-review.md|3 new提交；4–6 supersession：依赖解除、临时挂起、按用户最终方案原号放行；7 conflict网格；8 refinement净力解释；9–10 new MoS₂.03预测验力；11–13 conflict/refinement较强偏置初猜未过力门；14 conflict BTO两档失败；15–18 supersession/new .06续弛豫及完整光谱；17另有新235可动离子；19 refinement截至01:00进展。|C-114由四条run.exit及CSV独立核证；BTO失败和待配对依原PLAN及原owner已处理记录。CURRENT、RUNS、AG-90、IDEAS、TEST_FAMILIES。仍有待验力/运行输入，整份保留。|
|20261119-013314-moving-ion-rt-tddft-source-audit-of-remote-main.md|5 supersession：25d659回补；6 conflict：有限温匹配负结果；7 supersession：8af72b9修复。|comparison-final有70项真值、34相同输入+2控制，10CTest通过；33正常及3预期失败分别保留。CURRENT、VERSION_LINEAGE、AG、TEST_FAMILIES。后继运动连接为实验补丁，旧源码审查结论按版本保留。|
|20261119-123820-daily-pr8321-ci-clearance-and-suspended-referenc.md|1 duplicate：旧head CI已通过；2 duplicate：暂停参考进程丢失和原owner资源释放；3 supersession：当时移动离子审查交付现有后继修补。|沿用11/19完整核证/回执，冻结历史观察均覆盖；本次具备整份归档条件。后继正文见CURRENT及版本入口。|
|20261119-codex62-project-guidance-01a1ed35.md|1 refinement：项目定位与WSL步骤按需查阅。|根AGENTS现行原文对应，KNOWLEDGE仅引用原规则；整份覆盖，发布后归档。|
|20261120-141230-daily-pr8321-merged-and-bto-authorized-queue-han.md|1 duplicate/supersession：最终PR合并；2 refinement/conflict：三档排队及独立网格失败；3 refinement：独立分支修补进展。|合并已核，网格/弛豫当前限制由原PLAN保留；CURRENT、AG-90、VERSION_LINEAGE。整份保留关联未决输入。|
|20261120-142749-alas-gap-primitive-force-propagation-threshold-s.md|1–4 new/refinement：原胞筛查与GaP选例；5–7 new启动；8–10 supersession：旧三作业取消/部分轨迹与两个独立小诊断；11–14 new/refinement：同一步力分解；15–19 new/refinement：三阈值、有限温、无外推；20–21 new短窗运动连接；22–23 new/refinement：完整ramp；24 new续算及误提交关联。|RUNS/TEST_FAMILIES及KNOWLEDGE。原结果/逐端点回执已读；acceptance=True仅按相应诊断范围保留，完整动力学与35.04fs尚未认证。整份保留。|
|20261121-175549-daily-bto-bias-run-failures-and-spectra-followup.md|1 refinement：55086在谱阶段；2 conflict：55087/8失败；3 duplicate：原负责人交付。|已核abacus-3去重键及PLAN诊断，未重复派发；原本需要同候选更小dt/更密FFT的条件保留。AG-90、RUNS。|
|20261122-134448-daily-bto-probe-progress-and-mos2-no-extrap-clos.md|1 refinement：55086仍待其余谱；2 supersession：733625排队取消，本机无外推配对完成。|原报告支持同环境本机差分，并保留跨机器/阈值边界。RUNS、KNOWLEDGE。整份保留BTO未完成部分。|

接受和整理

- PR8321最终head b361de08b9e94b71c498dce8deda6caa01911f89于11/20合入f9e358370689ebe1a6893ff40b5ac70880bfe56e，替换旧待审状态。[合并回执](../../../../../data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/hse-threshold-20261119/pr8321-merged.json)
- MoS₂ .06V/Å力验收数值0.000379114eV/Å、四条光学退出0。CSV独立复算16fs后窗1–8eV相对L2=0.000322386250221938，与JSON一致。新增C-114保留K8、展宽、固定晶胞和初猜/新构型范围。[原分析](../../../../../analysis/excitation-spectra/history/mos2-strong-bias-20261120/REPORT.md)
- 有限温修补仅接受独立分支和已列工程对照。运动连接后继长ramp有377端点，但电子J与电子极化导数RMS差仍4.985e9A/m²；续算733802及BTO20fs仍待后继验收。[原轨迹](../../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/mos2-finite-t-ey-ramp/moving-gauge-full/733798.mu01/README.md)
- 8个配置主表受影响段落已更新；RUNS新增23条运行/取消/诊断索引，引用既有输入和构建回执。教师包核到3文件完整，视觉复核沿用原作者记录。

仍缺的证据及触发

BTO55086余下配对光谱；55087同候选.005fs及55088同失效构型更密FFT；235三档20fs与续算接缝。两失败的证据键（作业号、原status路径、owner01a1ac3e）已在abacus-3及PLAN登记并接办，无重复派发。R04/GPU暂停沿用原决定。材料结果不从调度状态推断，本轮未查询live scheduler、未提交/重提/重跑/取消科学作业。

发布前检查为新增Markdown链接、TSV14列/ID、diff、代表检索及来源字节。仅daily11/19与按需规则两份完整覆盖输入可在发布及冻结字节复核后归档，其余保留。
