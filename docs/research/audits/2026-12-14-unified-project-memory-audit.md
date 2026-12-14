# 12 月 14 日增量审计

[冻结清单](2026-12-14-input-manifest.json)按[上次处置](2026-12-10-unified-project-memory-audit.md)续审。146 份 pending、987 个 SessionEnd，其中 22 份正文 132 条变化、109 个标记变化，1002 项沿用。离队两份对应上次已发布归档。变化标记中 102 个无路径，7 个有文件但无独立全覆盖，均保留。

[当前状态](../CURRENT.md)撤销 BTO 100 fs 目标，更新 SnSe 弛豫态与 CoF₂ 实际种子、释放进度。[结论](../CLAIMS.md)补四组数据，[缺口](../AUDIT_GAPS.md)拆开跨分支、密网格和长轨验证。[版本](../VERSION_LINEAGE.md)与[测试条件](../TEST_FAMILIES.md)按原主题更新。RUNS 与 JOB_INDEX 各新增 94 条、修订 17 条，TASKS 更新 4 项、新增 3 项，中央分析索引补 3 个已有入口。

| 来源及条目 | 分类 | 证据处置 | 去向 |
|---|---|---|---|
| `20261117-163624-bto-biased-relaxed-structure-package-review.md` §56 | supersession | 用户停止与 75 fs 包已核，旧条目未结 | CURRENT、BTO-736237、AG-90 |
| `20261123-141805-rt-task-board-desktop-launcher-and-evidence-view.md` §4–5 / 6 / 7–14 | refinement / supersession / new | 持续唤醒取代早期限制。核现有采集、分步与磁矩入口，历史在线数字仅作观察 | KNOWLEDGE、看板 |
| `20261209-185832-snse-day-0-resources-and-field-interface.md` §11–15 / 16–20 / 21–23 / 24–28 | refinement / new / supersession / new | 原电荷、反场和真空对照支持。取消冒烟，转 D3(BJ)。核三点分支与谱，旧项保留 | SNSE、CLAIMS、IDEAS |
| `20261210-012702-shg-finite-field-magnetic-symmetry-implementatio.md` §13–15 / 16–18 / 19–20 | conflict / refinement / supersession | 固定原子漂移使 b1 无效，b2 两路核过。只采同支比。索引已补，选 B | TEST_FAMILIES、VERSION_LINEAGE、IDEAS |
| `20261210-012933-cof2-919097359-finite-field-relax-57638.md` §4 | supersession | 原生 134，第 54 次失败，已有后继 | COF2-58139 |
| `20261210-020520-shg-tight-tolerance-tail-convergence-queued-afte.md` §4–7 / 8 | refinement / duplicate | 核残差尾段、同机配对与默认分支决定，复用前列 | TEST_FAMILIES、IDEAS |
| `20261210-104115-abacus-daily-snse-berry-gate-and-cof2-70-fs.md` §1–4 / 5–6 | duplicate / refinement | SCF 假失败、70 fs 和两次历史进度由后继覆盖。原 Hub 版本读回未独立核 | RUNS、KNOWLEDGE |
| `20261210-104128-cof2-57638-147-70-fs-endpoint.md` §1–2 | new | 三步原生终态及各 768 WFC、4 H/S 记录核对，复算两窗均值 | COF2-57638.145/.147/.150、CLAIMS |
| `20261210-112703-cof2-58243-field-relax.md` §1 | new | 回执证实启动，sacct 6:0、原生 134，迭代 52 残差 3.65e−7 Ha | COF2-58243 |
| `20261210-120949-cof2-imaginary-time-residual-floor-diagnosis.md` §1–2 | refinement | 18 点固定符号差分支持局部诊断，缺 768 点同态分解 | KNOWLEDGE |
| `20261210-123748-cof2-58260-orbital-threshold-relax.md` §1 | new | 轨道门改为 1e−6 后启动，迭代 46 原生 134，残差 3.52e−6 Ha | COF2-58260 |
| `20261210-155035-cof2-58286-gga-grad-2-relax.md` §1–2 / 3–4 | supersession / refinement | 先迁移再取消，核 737045 原生 255 与旧种子。原主题反链仍待核 | RUNS、AUDIT_GAPS |
| `20261210-155403-personal-hub.md` §1 | supersession | 四节点与时段规则已承接，旧文档行数已变，跨项目部分未核 | KNOWLEDGE |
| `20261210-163506-shg-convergence-metrics-and-mother-scf-paired-be.md` §1–5 / 6–8 | new / refinement | 保留精确场重试与迁移，核截点、重叠矩阵及冷/热启。探索性配对限定体系 | RUNS、KNOWLEDGE |
| `20261211-001422-shg-pure-imaginary-time-and-relax.md` §1–9 / 10–14 / 15–23 / 24–27 | new / supersession / refinement / new | V1–3 探索。核新初猜、拒步、同支差分、跨胞与 .159 交接、四帧和分段工程验证。长轨与分支归因未结 | VERSION_LINEAGE、RUNS、AUDIT_GAPS |
| `20261211-103153-daily-snse-relaxation-and-pbs-exit-receipts.md` §1–2 / 3 / 4 | duplicate / refinement / supersession | 核 737066/67、737045 和 737161 范围。PBS 退出补读已回归。77.12 fs 为旧观察 | RUNS、KNOWLEDGE、BTO-736237 |
| `20261211-125337-cof2-737175-and-737176-dual-relax-comparison.md` §1–3 / 4–6 / 7–10 | new / supersession / refinement | 宽阈终态对照通过。严阈改从两终态重启，四次均触底。约 40 个绕数单位不定位各串，历史反链待核 | COF2-737175/176、737304/305、737313/314、AUDIT_GAPS |
| `20261212-122337-bto-zero-field-geometry-pyatb-delivery.md` §1 | new | 两个 SCF 及光学退出和 CSV 已核，737204 外层误报 | BTO-737204/205、C-113 |
| `20261212-122337-daily-cof2-controls-and-bto-authorized-stop.md` §1–3 / 4 / 5 | duplicate / refinement / duplicate | 方向、严阈失败和停止均核。外层假零已复核，SnSe 候选独立复算 | CLAIMS、AUDIT_GAPS、KNOWLEDGE |
| `20261212-123425-abacus-workflow-review-for-6-3-astra.md` §1 / 2–4 | new / supersession | 评审稿已采用并再精简。核项目规则、既有实测与当前入口，未外推节省比例 | KNOWLEDGE |
| `20261212-211753-cof2-mobile-seed-pump-57638-paired-dynamics.md` §1–2 / 3–7 / 8 | new / supersession / refinement | 核双轨运行与断点，737350 取消、零场完成。737388 交付在冻结后追加，原件保留 | RUNS、CURRENT、CLAIMS |
| `20261213-122632-daily-cof2-zero-control-and-mobile-handoff.md` §1 / 2 / 3–4 | duplicate / refinement / supersession | 零场原生终态与 768 份回执、双轨实际种子已核，SIGTERM 推翻外层假零，看板回归通过 | RUNS、CURRENT、KNOWLEDGE |

完整覆盖可归档的是 12/10 的 70 fs、58243、58260，12/11 日报，12/12 的零场谱、日报与工作流，12/13 日报。其余 14 份保留，含旧条目未结、历史证据受限、归因或交接未闭合及并发追加。归档与清理逐份重核。

**交接**　737388.mu01 · dense/application.out SHG_IMAG_FORCE_RY_BOHR atom5 · 01a23b3c。Hub 未识别归属，核原负责人后通知，本轮与每日窗口在记录同步前重复触达一次。已核[逐原子表](../../../../../data/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/dense/force-comparison.csv)与[回执](../../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533/force-grid144/dense/submission-receipt.json)，关闭该交付，不再派发。58243/58260 已有后继。下次核双轨断点及释放，密网格同支复算须另有授权。未操作科学作业。
