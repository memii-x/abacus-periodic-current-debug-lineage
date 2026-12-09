# 12 月 10 日项目记忆审计

[冻结清单](2026-12-10-input-manifest.json) 记录 132 份待审与 884 个 SessionEnd，较上次冻结有 16 份 delta 和 38 个标记变化，962 项复用处置，1 份已归档的 HSE delta 离开待审。12 月 9 日[定向同步](2026-12-09-incremental-ledger-sync.md)的已核内容按原处置引用。

| 源文件与条目 | 分类与证据处置 | 目标 |
|---|---|---|
| 20261117-163624-bto-biased-relaxed-structure-package-review.md §§53–55 | duplicate / supersession。58096 终态覆盖 18 fs 预览；从两份谱 CSV 复算 3–10 eV 相对 L2，0.10/0.20 eV 展宽分别 28.762%/23.997%。原负责人已交付的 1 条 CURRENT 和 2 条 RUNS 保留字节直接入账。 | CURRENT、RUNS、CLAIMS、AG-90、JOB_INDEX、TASKS |
| 20261203-174448-cof2-day-2-fixed-ion-dark-trajectories.md §§24–27 | duplicate。强暗终态和两泵以及停止/后继均已在 12/9 覆盖。这里的早期读回参照下两行，仍保留该工作流的源 delta。 | 12/9 同步、RUNS、CLAIMS |
| 20261207-103638-daily-cof2-dark-transport-early-check.md §1 | supersession。12/7 10:34 .142 至 39.57 fs，早两窗 x/y 各约 ±1.25e−4 e，20 fs 保存包 459 项通过、接缝未验；后以正式 30–40/40–50 fs 判断，载流子投影未验。原读回在 Day 2 回执，原完整日报可归档。 | 12/9 同步、CLAIMS、AUDIT_GAPS |
| 20261208-103225-daily-cof2-dark-final-and-bto-native-saves.md §§1–2 | refinement / supersession。12/8 10:29 强暗 50 fs 双退出 0、5001 行，两末窗超门。弱暗 18.53 fs、11 fs 包未验接缝，双泵 40.53/44.14 fs 为历史观察；后续已在 12/9 同步。736237 当时约 62.67 fs，55/60 fs 各 2744 WFC、MD/TD 与结构配对，100 fs 打包未到，现已核 65 fs。原完整日报可归档。 | 12/9 同步、CURRENT、RUNS、AG-90 |
| 20261209-140235-daily-cof2-pump-archive-and-bto-65-fs-save.md §§1–2 | duplicate。双泵频率、全 k 减约化 k 暗态的口径、未决验证、65 fs 包及 58096 运行观察原处置沿用。58096 终态见首行。 | 12/9 同步、CURRENT、CLAIMS |
| 20261209-171457-shg-imaginary-time-blueprint-and-gate-1.md §§1–23 | new / refinement / supersession。模型、同能量真实体系力差分、输出种子纠正、Si₂ 冷启动和慢升场平台失配、NaCl 原生能量修补与 J/Berry 缺口沿用 [Gate 原报告](../../../../../worktrees/shg-imag-time-solver/docs/developers_guide/specifications/sHG_Imaginary_Time_Gate_1.md)。早期构建、诊断和未过的条件保留，后继静态及原生短接缝按专责交付。 | CURRENT、VERSION_LINEAGE、TEST_FAMILIES、AUDIT_GAPS |
| 20261209-173807-checkpoint.md §§1–2 | refinement。沿用已有看板维护说明及 17:37 的一次历史读回；当时近 14 天 153 条，未见分析 2→2，不把本轮索引更新冒作实时看板结果。 | KNOWLEDGE |
| 20261209-185832-snse-day-0-resources-and-field-interface.md §§1–10 | new / supersession。Day 0 语法门、Day 1 12 点及两轮取消批次分列。匹配 12 条进展与 24 rank 亲和力实测，所有点跨过原停滞，尚缺 SCF/Berry 结果。保留逐点新旧关系及诊断试探。 | CURRENT、RUNS、JOB_INDEX、TASKS、AUDIT_GAPS、KNOWLEDGE、TEST_FAMILIES |
| 20261209-190032-ab-snse-day-0.md §§1–2 | refinement。复用 R07、作者结构归档和接口核查；Day 1 已推进，带静场/偶极的原生重启限制仍有效。 | TEST_FAMILIES、AUDIT_GAPS |
| 20261209-214133-shg-parallel-solver-and-relax-seed-regression.md §§1–6 | refinement。旧版 [并行交付](../../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/REPORT.md) 保留同资源正场和 1e−9 旧参照失败；本轮验收不用异资源加速比。 | VERSION_LINEAGE、CLAIMS、TEST_FAMILIES |
| 20261209-231933-shg-bto-blind-force-test-then-lean-optimization.md §§1–3 | new / refinement。核同设置 NaCl 负场 3.19 倍及紧阈值差异、真实 Si₂ 短接缝和 BTO 8³ 最大 Fz 超门。保持 NaCl 紧阈值正场积分次数增多的反例。 | CLAIMS、AG-90、VERSION_LINEAGE |
| 20261210-011353-personal-hub.md §1 | new。既有产品负责窗口已接手，保留其原派发与回执，日常产品维护不纳入科学账本。 | 每日维护入口 |
| 20261210-012702-shg-finite-field-magnetic-symmetry-implementatio.md §§1–12 | new / supersession / conflict。远端模型单测、原生接线首轮 NaCl/Si₂ 失败及源修复分开。核 913d66a3 完整远端与第一轮退出数据，真实配对待重核，保留独立实验室与 125 编译历史。 | CURRENT、VERSION_LINEAGE、TEST_FAMILIES、AUDIT_GAPS |
| 20261210-012933-cof2-919097359-finite-field-relax-57638.md §§1–3 | new / supersession。58113 退出 134（24 次选支拒绝），58139.0 已进入首个离子步。构建 58112/58138 见各原回执；当前未过原失败点、力门或 RT 种子。 | CURRENT、RUNS、JOB_INDEX、TASKS、AUDIT_GAPS |
| 20261210-020520-shg-tight-tolerance-tail-convergence-queued-afte.md §§1–3 | new / open。尾段方法已排在对称性真实验收之后，当前对照与精度门保存，待验证。 | IDEAS、CURRENT |
| 20261210-022034-shg-automatic-default-wilson-branch-fix-08.md §§1–2 | new / supersession。48967b46 默认 Wilson 分支修复及单测引用原送达记录，CoF₂ 以 58139 的原生迭代过门为待核。 | VERSION_LINEAGE、RUNS、AUDIT_GAPS |

复用原报告和分析位置。TSV 保留旧列，补 12 个 SnSe 当前点、两份取消批次范围及 2 个 CoF₂ 作业，修正 58096 看板入口。38 个标记中 33 个缺 transcript 路径，5 个有路径但独立会话覆盖未建立，全部保留。完整覆盖的 12/7 和 12/8 两份日报在发布及原字节复核后归档。

本轮无重复派发。SnSe 58126–58137 + deep-stack.txt、58181–58192 + pin-affinity-pilot.json 已由 01a25a6f 处置，下一触发为 58206–58217 收敛/层谱。sHG 38cf994f + first-probes.json 由 01a25aff 修复，等待 913d66a3 的材料对照。CoF₂ 58113 + exit134 + 01a23b3c 已重试，等越过迭代 12、力收敛与种子。R04 与 GPU 保持原暂停。本审计未执行科学作业动作。
