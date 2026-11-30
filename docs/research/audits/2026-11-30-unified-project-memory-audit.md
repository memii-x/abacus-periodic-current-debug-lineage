# 11月30日增量核证及待同步事项

[冻结清单](2026-11-30-input-manifest.json)对照[11/26基线](2026-11-26-input-manifest.json)，101份pending、810个SessionEnd；5份变化delta、16个变化marker，890个对象未变。无缺席输入。未变未决沿用[前次处置](2026-11-26-unified-project-memory-audit.md)。变化marker为{'可读': 4, '缺失': 1, '无路径': 11}，全部保留待独立完整覆盖。

本轮检查点指令明确要求不更新canonical ledgers，因此只发布本报告与机器冻结，将主表同步写入本任务pending。CURRENT/CLAIMS/RUNS/IDEAS/AUDIT_GAPS/KNOWLEDGE/VERSION_LINEAGE/TEST_FAMILIES尚未吸收本轮变化；本报告不表示同轮整理已完成。

|源文件|条目分类|证据、拟同步位置及处置|
|---|---|---|
|20261029-154627-alas-note-update-and-critical-audit.md|153 refinement：正文线性来源及Nb差；154 refinement：三阶模型；155–158 supersession：v2→minimal→r2→r3最终交付。|数值Nb差0.00888707e独立算术核对；r3 ZIP八项CRC通过。原生全量重算及渲染沿作者报告，本轮未独立复编/渲染。待同步CURRENT/E03、KNOWLEDGE；整份保留。|
|20261117-163624-bto-biased-relaxed-structure-package-review.md|41 new：中场四谱交付；42 supersession：55212初态修复验证和强场谱条件授权；43 refinement/new：原始强场谱及55227；44 new：50fs依赖提交；45 conflict：20fs接缝失败、734693删除和强场局部净力；46 supersession：强场坐标表示修正接缝通过、734859替代及低中场诊断。|中场完整metrics从归档原生时序独立复算一致；其余读原PLAN和提交回执，远端seam-check全文本轮未重新取回。待同步CURRENT/AG-90/RUNS/TEST_FAMILIES/C-113后继。含运行未决，保留。|
|20261126-150545-daily-bto-retry-and-mos2-full-strong-field-relea.md|1 refinement：当时重跑/内存及谱进展；2 supersession：MoS₂强偏置两路完整。|E100 CSV2115点0–84.56fs已读；拟合仅约0.78周期，尚未独立重拟合。待同步RUNS/制备分析入口，避免把短于一周期的中心视为稳定平衡位置。保留。|
|20261127-113248-daily-bto-medium-spectrum-and-strong-field-refre.md|1 duplicate：中场谱及55212交付；2 refinement：55214完成与55227接办。|中场核证同上；原owner已实际续办，避免重复派发。目标AG-90/RUNS。保留历史阶段记录。|
|20261129-220316-daily-bto-restart-seam-failures-and-strong-field.md|1 conflict→supersession：三档主传播完成但接缝失败，随后由原owner完成强场诊断；2 conflict：55227流程退出0但没有合格弛豫构型，55412后继。|核abacus-3去重键、原PLAN最新回填及734858/859回执；无需重复通知已接办故障。主传播、保存包、接缝和50fs须分别登记。整份保留。|

核证结果

- 55204_0–3四条中场固定离子轨迹正常退出，各4101点；已有verify_spectra.py检查归档哈希、提交及终态，并从实际电流/场在系统临时目录重算。全部metrics与原JSON相同，16/18/20fs两展宽的3–10eV差3.02–3.51%。主峰移未分辨。[唯一结果](../../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/medium-bias-55204/REPORT.md)
- 734333/4/5主轨迹20fs与各2744WFC按原owner回执已齐；原接缝失败不等于主传播失败。坐标读入换周期像为已诊断原因，734858强场原门接缝通过后734859替代依赖删除的734693。低中场734860/1仍待接缝核证；50fs仍待原生时钟/保存包。[PLAN](../../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md) · [强场新续算提交](../../../../../submissions/bto-bias-probe-20261029/mobile-direct-three-bias-20261123/ilp64-retry-20261125/extend-E100-50fs-20261129/submission-receipt.json)
- 55227没有独立验力合格候选，55412小位移零场检查是后继触发，原0.001eV/Å门保留。MoS₂0.1V/Å直接/Born释放两条已交付，约0.78周期拟合及更新构型超门跳过释放的限制保留。
- 教师正文最后交付r3代替早期包，ZIP CRC核对通过；Nb数值差直接相减为0.00888707e，三阶模型限制沿原审查。[正文审查](../../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/main-text-benchmark-audit-20261126.md) · [r3包](../../../../../analysis/systematic-rt-manuscript-20261021/benchmark-revised/v2-red-update-20261126-minimal-r3.zip)

未完成事项为中央八入口同步、完整独立会话覆盖及上述原任务后继验收。已核原失败键由owner01a1ac3e接办并有后继作业，无重复派发。没有科学提交/重提/重跑/取消，也未恢复暂停任务。五份输入部分覆盖或未决，均保留，SessionEnd不清。
