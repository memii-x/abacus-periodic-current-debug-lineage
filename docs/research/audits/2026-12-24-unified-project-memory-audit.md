# 12 月 24 日增量审计

[13:37 冻结清单](2026-12-24-input-manifest.json)承接[12/21 处置](2026-12-21-unified-project-memory-audit.md)。170 份 pending、1294 个 SessionEnd。32 份正文 69 条变化，1292 项沿用。离队 4 份与上轮归档吻合。140 个变化标记身份一致，其中 134 个无记录路径，6 个未独立覆盖，全部保留。

[进展](../CURRENT.md)区分暂停、候选和返工交接。[结论](../CLAIMS.md)更新 AlN 电流、布局与光学对照，[缺口](../AUDIT_GAPS.md)保留故障和适用范围。RUNS 和 JOB_INDEX 各增 1493 个可定位步骤，含构建、停测和负例，更新 58735。TASKS 新增 4 项并修订原 CPU 状态，复用 2 个分析索引。批次回执的嵌套步号按实际数字步、目录及原表检索。

| 来源及条目 | 分类 | 证据处置 | 去向 |
|---|---|---|---|
| `20261123-141805-rt-task-board-desktop-launcher-and-evidence-view.md` §23 | refinement | 核 125/235 选例及计步，13 项本地测试通过。 | KNOWLEDGE |
| `20261214-172543-cof2-mobile-cpu-timing-and-endpoint-contraction-.md` §209 | supersession | v0.6 暂停，末段另存，核 .4675 终态。 | E02、RUNS |
| `20261221-103338-daily-td10-wakeup-conflicts-and-engineering-grou.md` §1–2 | duplicate | 五次唤醒均撞已有写者，原生 0。核 904 项分类、94 个入口，.4506 构建完成。 | RUNS |
| `20261221-214848-td10-aln.md` §1–4 | new | 核中点支撑、故障注入、异布局恢复与迁移。短窗不推长期。 | 测试族 |
| `20261221-222244-td10.md` §1–4 | refinement | 电流可选，保留 U、网格及实空间历史，排除启动错误。 | 版本、RUNS |
| `20261221-230653-td10.md` §1–4 | refinement | 试算与接受态分离。局域场回退与力误差分列。 | 缺口 |
| `20261221-232604-td10.md` §1–3 | supersession | 不再测原 AlN 例。Si 预测和 q15→20 读回已核。 | 测试族 |
| `20261222-154627-daily-td10-pause-and-reviewed-handoff.md` §1–2 | supersession | .4506 和重构后继已核。仅讨论由后续授权取代。 | IDEAS |
| `20261222-183932-td10-v1-0.md` §1–3 | new | 按需读出、存档周期与 .4778 拒绝证据一致。 | 测试族 |
| `20261222-194931-td10-v1-0.md` §1–2 | refinement | 核 d5dda298 短窗与严格参照。限内部候选。 | 版本、缺口 |
| `20261222-195057-aln.md` §1–5 | conflict | 旧构建负谱，保留早期对照及失败，撤回材料影响量。 | CLAIMS |
| 同上 §6–9 | supersession | 球贝塞尔原测失败，修复后 10 项通过。复算读出差。 | CLAIMS |
| 同上 §10–13 | new | 三组同初态同轨迹。核两份远端原始结果及 201/11 帧。 | TF-ALN-VELOCITY |
| `20261222-213951-td10-gemm.md` §1 | new | 重算四像、八像实网格计时，均慢于原核。 | IDEAS |
| `20261222-225555-td10-k.md` §1–2 | refinement | 核布局分组、.4902 修复和后继负例，保留 816d9881。 | CLAIMS |
| `20261222-232237-td10-32.md` §1 | refinement | 32 核 AlN 补测独立，AlAs 探针不采用。 | CLAIMS、IDEAS |
| `td10-aln-handoff-01a273d1-20261222.md` §1 | supersession | 核原负责人已完成周期对照。 | TASKS |
| `td10-app-review-01a273d1-d4aa869c2.md` §1 | refinement | 核外部报告取材范围与输出周期反例。 | KNOWLEDGE |
| `td10-architecture-01a273d1-d4aa869c2.md` §1 | new | 三方调研只作设计，SCF 输出与离子节奏分开。 | IDEAS |
| `td10-b01-01a273d1-20261223.md` §1 | new | b01 源码及四个实测样本在案，未发布。 | 版本 |
| `td10-b02-01a273d1-20261223.md` §1 | supersession | b02 八例完成，另读远端 serial_x.log，.5017–20 均 rc=0。 | RUNS |
| `td10-b04-01a273d1-20261223.md` §1 | supersession | b04 七步、测试夹具修正与交还记录一致，暂缓发布。 | CURRENT |
| `td10-boost-ab-01a273d1-20261222.md` §1 | new | 核氮模型四组及匀速读数，限单中心。 | KNOWLEDGE |
| `td10-fp-01a273d1-20261222.md` §1–2 | new | 独立设计与互审存档，仅候选。 | IDEAS |
| `td10-gem2-01a273d1-d4aa869c2.md` §1–2 | refinement | 核两条标量重试与 EXX 静态路径，未计实跑故障。 | 缺口 |
| `td10-joint-independent-01a273d1-20261222.md` §1–4 | refinement | 核包、六组总时间、手动布局反例、32 核对照与后继波动。 | CLAIMS |
| `td10-nao-01a273d1-20261222.md` §1 | supersession | 保留 NAO 混合规范，停止跨 k 压缩方案，未提 PR。 | IDEAS |
| `td10-optics-01a273d1-20261222.md` §1–2 | supersession | 核 .4934 原生 0。新授权仅覆盖独立夜测。 | RUNS |
| `td10-optics-readback-01a273d1-20261223.md` §1 | new | 28 项完整，按净推进复算。保留 AlAs 开场限制。 | CLAIMS |
| `td10-phase-linear-01a273d1-20261222.md` §1 | new | 两种空间块近似仅离线比较。 | KNOWLEDGE |
| `td10-v1-integrated-review-01a273d1-20261222.md` §1–2 | refinement | 核候选打包、编译修正和十个力帧的两种参照。 | 缺口 |
| `td10-v1-review-01a273d1-20261222.md` §1–2 | refinement | 核首批只读交接、未收敛端点与续算。 | 测试族 |
| `td10-v1design-01a273d1-d4aa869c2.md` §1 | supersession | 互审先于实施，设计与实测分别引用。 | IDEAS |
| `td10-velocity-phase-01a273d1-20261222.md` §1 | refinement | 核来源索引和连接项记录，限方法。 | KNOWLEDGE |

两份跨期记录保留上轮未决，其余 30 份完整覆盖，发布核验后逐份按冻结字节归档。58735.4902 / 线程指针 / 01a29874 已修复，.5040 / 测试夹具 / 01a273d1 由 .5044 验证。无新派发。与每日维护并发，冻结后新增记录留下一轮。科学作业只读。
