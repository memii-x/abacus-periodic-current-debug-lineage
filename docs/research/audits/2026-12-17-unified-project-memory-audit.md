# 12 月 17 日增量审计

[03:33 冻结清单](2026-12-17-input-manifest.json)承接[12/14 处置](2026-12-14-unified-project-memory-audit.md)。145 份 pending、1045 个 SessionEnd。10 份正文 127 条变化，1113 项沿用，离队 8 份与前轮归档相符。变化标记 58 个无记录路径，9 个有路径但未独立覆盖，全部保留。

[当前进展](../CURRENT.md)已接入双轨 100 fs、外部构型验力、BTO 分解与加速对照。[结论](../CLAIMS.md)与[缺口](../AUDIT_GAPS.md)分列。RUNS、JOB_INDEX 各增 347 条、修订两条前驱，含工程步骤与失败记录。TASKS 新增两项、更新两项，ANALYSIS_INDEX 复用两个主题。P 系列沿 [TD10](../../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/TD10.md) 查各阶段报告。

| 来源及条目 | 分类 | 核证与处置 | 去向 |
|---|---|---|---|
| `20261117-163624-bto-biased-relaxed-structure-package-review.md` §57 | new | 58719 已核原生 0、4101 点与暗场。追加报告由电流重算，原件保留。 | C-113、R07 |
| `20261123-141805-rt-task-board-desktop-launcher-and-evidence-view.md` §15–16 | refinement | 共用读取与磁矩锚点见实现。保留旧待核项。 | KNOWLEDGE |
| 同上 §17 | new | 外观调整，留原处。 | Hub |
| 同上 §18–21 | refinement | 核前缀、分钟采样、外层暂停与步数口径，未采用刷新速度结论。 | KNOWLEDGE |
| `20261212-211753-cof2-mobile-seed-pump-57638-paired-dynamics.md` §9 | duplicate | 复用 737388。 | CLAIMS |
| 同上 §10–13 | supersession | 737430 无力，737579 同输入重试已核原生力，早窗磁差未采信。保留。 | R07、AUDIT_GAPS |
| `20261214-134924-daily-cof2-dense-grid-forces-and-paired-checkpoi.md` §1–3 | refinement | 复用密网格结论，补核归属与轨迹后继。 | R07、KNOWLEDGE |
| `20261214-171051-cof2-rt-cpu-gpu-acceleration-research-handoff.md` §1 | new | 两线负责人及首轮交付一致。 | E02、IDEAS |
| `20261214-172428-cof2-mobile-rt-gpu-path-and-offline-endpoint-stu.md` §1 | new | 复核离线矩阵与两条 CPU 时钟，首 20 fs 均值 69.88/75.57 秒每步，未上 GPU。 | IDEAS |
| `20261214-172543-cof2-mobile-cpu-timing-and-endpoint-contraction-.md` §1–5 | new | 计时、回放与量子核教学分开。 | KNOWLEDGE |
| 同上 §6–13 | refinement | 实验室五步配对 402.75→323.18 s，P1–3a 仅原型。 | VERSION_LINEAGE |
| 同上 §14–24 | refinement | P3b–e 收发与续算，保留失败，DMR 限回放。 | TF-TD10、P3 |
| 同上 §25–35 | refinement | P4 电流、网格和力按原例，参数提议未采用。 | P4、RUNS |
| 同上 §36–46 | refinement | 预测、FFT、ILP64 与断点短测，未外推。 | P4、RUNS |
| 同上 §47–52 | new | 58727–34 核 20 fs 用时，保留收集失败。 | CLAIMS、AUDIT_GAPS |
| 同上 §53–57 | supersession | 核 30 fs 回放与释放。58742 取消，58735 外层暂停。 | RUNS、P4 |
| 同上 §58–64 | supersession | P5b 停止留档，P5c 仅预检。生产授权另核 40 fs 切换。 | R07、RUNS |
| 同上 §65–70 | refinement | P6 自旋短测，三对关闭预测计时复核，70 fs 由终点覆盖。 | CLAIMS、P6 |
| 同上 §71–80 | supersession | 原会话 7131e5f6 独立原型接办，保留旧 U、单 k 恢复与 90 fs。 | IDEAS、AUDIT_GAPS |
| 同上 §81–88 | refinement | 终点与存档已核。BTO 固定帧、代表点及 Si16 短窗限原例。 | TF-COF2-RT、TD10 |
| 同上 §89–94 | refinement | P8–11 跨材料，AlN 初态和运动基组仍待核。 | AUDIT_GAPS、P8 |
| 同上 §95–100 | refinement | P12–17 核末组配对及力差，早期筛选和额外轮数保留。已追加，整份留队。 | P17、AUDIT_GAPS |
| `20261214-185802-retire-obsolete-skill-gates-and-keep-project-mem.md` §1–3 | supersession | 核七个旧入口移除、规则和两条提示变更。排期、窗口与状态沿用。 | KNOWLEDGE |
| `20261215-160528-daily-cof2-peer-force-failure-and-ion-release.md` §1–3 | refinement | 事故、释放和两线交付已核。Hub 11 项分类缺逐项依据，保留。 | R07、E02 |
| `20261216-103237-daily-cof2-mobile-40-fs-and-20-fs-prototype-timi.md` §1–3 | supersession | 40 fs 与 20 fs 计时已核，排队由终态覆盖，原负责人已跟进。 | R07、CLAIMS |

`58719 / run.exit=0 + current_tot:4101 / 01a1ac3e` 完成后缺分析，向原窗口交接一次。已核报告、原始对照及路径差，后续仅复用。`737430 / rank5 SIGBUS / 01a23b3c` 已由原负责人处理，737579 用完唯一重试。CPU 试验由 01a273d1 接续。未操作科学作业，暂停不变。

按首次出现顺序，仅第 4、5、6、8、10 份满足整份覆盖，发布后按清单逐份核对字节。另五份存在未决、追加或看板分类缺证。批次回执的作业步嵌在 jobs 列表，单号检索可能提示未匹配。按 JOB_INDEX 的步号、目录和原始终态复核。
