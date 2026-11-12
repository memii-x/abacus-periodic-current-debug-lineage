---
schema_version: 2
id: 20261105-230633-bto-finite-pulse-handoff-continuation
project: abacus-periodic-current-debug
created_at: '2026-11-05T23:06:33+08:00'
base_ledger_commit: c6f80af776f8d838ac96320ab3b6e6421906d15e
status: merged
source_session: 01a1ac3e-4e91-7173-9505-75a0bdb52746
title: BTO finite pulse handoff continuation
topic: abacus-periodic-current-debug
---

- [handoff] @current 用户明确将BTO有限脉冲试算完整转交01a1ac3e-4e91-7173-9505-75a0bdb52746，原聊天回归选题；复用R07/question-excitation-spectra与原canonical，原范围、并发和同类故障最多2次边界不变。已有bto heartbeat核实target为本聊天，未新建。Updates: E:/CodexData/project-memory-state/pending/abacus-periodic-current-debug/20261030-215733-bto-matched-k-point-and-field-symmetry-bias-dark.md。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md顶部接办节。
- [evidence] @current 2026-11-05 23:10完成54717的20fs派生视图远端独占发布，504 WFC逐份远端hash、q2000/MD40标记、结构hash和软链绑定核验通过；保留原生损坏结构。20fs未实际续算，14fs同类视图已有54717/54718实际运行证据，不新加20fs分支。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/pulse-progress-20261105/restart20-publication.json及restart-view-54717/binding.json。Next:等54699完整及54719–21实际启动/完整，统一六谱和幅值检查；零偏置不扣dark、偏置匹配54718，交付完删bto。

- [evidence] @current 54699终态exit0/FINISH/20.05fs，三档零偏置谱已齐，最大归一化Jz与Im epsilon相对L2差分别0.09817%及0.36858%。54719运行至28.51fs，54720/54721排队。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/zero-three-amplitude-20261106/REPORT.md。Next:只查54719–21，偏置完整后匹配54718并交付六谱。

- [evidence] @current 用户要求同窗对照。最弱探针零偏置54697/偏置54719扣54718，在脉冲后14.11fs内，3–10eV Im epsilon差3.52–4.16%，9eV附近偏置高6.7–8.9%；仅短窗单幅试算，继续完整窗及幅值检查。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-14p11fs-20261106/REPORT.md。

- [evidence] @current 14.11fs预览后处理复核：脉冲A与暗态对齐通过；4.19eV约1%差对起点不稳，6.82eV依赖窗和相位，9eV正差经短窗、收尾和首点压力测试保留。偏置与零偏置的续算/分块/外推差异仍限制归因。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-14p11fs-20261106/AUDIT.md。

- [evidence] @current 2026-11-06 16:44 54719正常终态exit0/FINISH/2101连续有限行已收集，最弱探针完整20fs后窗谱已交付3–20eV图，3–10eV差4.19%/3.52%，起点/外推分块限制保留。54720至21.04fs，54721排队，仅继续查两者。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-20fs-a1-20261106/REPORT.md。

- [evidence] @current 8–13eV同窗10/14/16/18/20fs检查，18→20fs差谱自身L2变化2.99%/.173%（Gamma .10/.20eV），完整差谱相对零偏置7.18%/6.91%。只支持展宽宽能区的已知尾段稳定性，20fs后尾段及传播协议混杂仍待排除。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-20fs-a1-20261106/REPORT.md时间窗检查。

- [evidence] @current 2026-11-07 13:58，54720正常终态和完整20fs谱已收集核验；偏置1e-4/1e-3归一化谱差0.01297%/.00470%，偏置差谱的幅值间差0.3063%/.1239%（Gamma .10/.20eV），协议归因限制保留。54721运行至21.19fs，今后仅查54721。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-two-amplitudes-20261107/REPORT.md。

- [evidence] @current 2026-11-08完整交付：54721正常终态及2101行核验收集，三幅值六谱齐；最强/最弱偏置谱差0.143%/0.052%，差谱变化3.32%/1.35%，协议和起点混杂仍保留。14fs实际复用、20fs已发布未续算；不新增控制作业，结束bto跟进。Evidence: analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-pulse-three-amplitudes-20261108/REPORT.md。
