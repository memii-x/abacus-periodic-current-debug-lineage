# 12 月 21 日增量审计

[03:31 冻结清单](2026-12-21-input-manifest.json)对照[12/17 处置](2026-12-17-unified-project-memory-audit.md)。144 份 pending、1158 个 SessionEnd，8 份正文共 120 个条目变化，1174 项沿用，离队 5 份与上轮归档吻合。120 个变化标记均核身份，112 个无记录路径、8 个缺独立全覆盖，均保留。

[当前状态](../CURRENT.md)更新 CoF₂ 自旋与轨道矩、TD10 组内版与预览。[结论](../CLAIMS.md)区分 64 和 1331 个 k 点。[缺口](../AUDIT_GAPS.md)区分线程故障与场时序。RUNS 和 JOB_INDEX 各补 2072 个可定位步骤（含诊断、失败与构建）和 1 条预留记录，修订 57638 及轨迹入口。TASKS 和 ANALYSIS_INDEX 各更新两项。批次原始输入与版本见对应回执，检索提示未匹配时按数字步、目录与结果表核对。P 序号沿 [TD10 原目录](../../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/TD10.md) 检索。

| 来源及条目 | 分类 | 核证及处置 | 去向 |
|---|---|---|---|
| `20261117-163624-bto-biased-relaxed-structure-package-review.md` §58 | duplicate | 58719 与上轮电流复算一致，旧未决保留。 | C-113 |
| `20261123-141805-rt-task-board-desktop-launcher-and-evidence-view.md` §22 | refinement | 核默认 WSL 运行列表与停机缓存逻辑，时延不作保证。 | KNOWLEDGE |
| `20261212-211753-cof2-mobile-seed-pump-57638-paired-dynamics.md` §14 | refinement | 复算双轨 100 fs，末窗接近。 | R07、CLAIMS |
| 同上 §15 | new | 零场轨道矩标定未过，保留原件。 | AUDIT_GAPS |
| `20261214-172543-cof2-mobile-cpu-timing-and-endpoint-contraction-.md` §101–109 | refinement | P18–26 相位、切块、预测。沿用力差限制。 | TF-TD10 |
| 同上 §110–118 | supersession | P27–35 两次失败有后继。跨步响应、缓存和分片回退留原报告。 | RUNS、缺口 |
| 同上 §119–132 | refinement | P36–49 MoS₂ 短测改进，势刷新、补零和近似网格有负结果。 | P43–49 |
| 同上 §133–145 | refinement | P50–62 核两步统计与旧阈值。写出、初态和推进分列。 | TEST_FAMILIES |
| 同上 §146–156 | new | P63–72 预测触发、移动基组、全构建，.1037→.1039。57638 已释放。 | RUNS、CURRENT |
| 同上 §157–165 | refinement | P73–81 首帧、局部复用、逐 k 回读及共线接续，自动布局仍有退化。 | VERSION_LINEAGE |
| 同上 §166–175 | conflict | P82–91 异机试验仅限样本。跨步反例及 AlAs 初态退出 0 但未收敛。 | IDEAS、RUNS |
| 同上 §176–180 | supersession | P92–96 改用标量电荷初猜。核密网格短窗，未外推。 | CLAIMS |
| 同上 §181–188 | new | v0.1–0.3 试用与固定帧。另核 AlAs 64 k 原始日志、输出和同版开关。 | CLAIMS、版本 |
| 同上 §189–192 | supersession | 前计划停止，后续独立扫描完成。重算 23 组，讨论不计实跑。 | KNOWLEDGE |
| 同上 §193–197 | conflict | 首轮排除异常样本。线程故障已有修订，续算与速度各自验收。 | AUDIT_GAPS |
| 同上 §198 | refinement | 含 23 条续记。v0.4.4–7、Si16 分项及失败、v0.5.0/1 三对计时按配置区分。 | RUNS、测试族 |
| 同上 §199–202 | supersession | 平均力、占据重启、25 fs 时序试验分开。两操作合用才复现旧峰值。 | 缺口、版本 |
| 同上 §203–204 | supersession | 短测与 500 步分开，.3403 用户停止，三项未启。 | RUNS |
| 同上 §205–208 | new | v0.5.4 与预览分支已核。原始日志复算，接入开发共识。未覆盖全部中间构建，整份保留。 | E02、CLAIMS |
| `20261217-103325-daily-cof2-100-fs-handoff-and-completed-controls.md` §1–3 | duplicate | 交付替代在办。737579、58719 沿用上轮实核。 | R07 |
| `20261218-125206-daily-cof2-spin-delivery-and-allocation-decision.md` §1–2 | refinement | 双轨时序与释放记录已核。 | R07、RUNS |
| `20261219-103304-daily-orbital-calibration-and-td10-scaling-closu.md` §1–2 | refinement | 核零场标定、规模表及 Hub 338 个批次分类与入口。 | 缺口、KNOWLEDGE |
| `20261220-103437-daily-td10-engineering-review-and-retry-closure.md` §1 | supersession | 核 .2986→.2988 和 Hub 642 个批次分类与入口。 | RUNS、缺口 |

12/17–20 四份每日记录整份覆盖，待发布核对后归档。其余四份保留旧缺口或未核完整的阶段记录。58735.2986 / 编译失败 / 01a273d1 已由 .2988 接续，.3044 采样版已弃用，.3086 为预期故障。CoF₂ / 初态投影 / 01a23b3c 待定义对齐。无新派发，未操作科学作业。
