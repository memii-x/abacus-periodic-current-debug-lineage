# 2026-09-28 跨任务项目记忆统一审计

状态：安全增量已部分合并，外部队列 fail-closed 保留。固定账本 `work/research-ledger`，分支 `docs/research-dialogue-ledger-20260805`，审计起点完整 SHA `36acddcf24dcf931f021928f6340919467a6d0dc`；开始时工作树 clean，GitHub 远端分支指向同一 SHA。

本次只读核验本地产物、输入与输出哈希、Git身份和host 125的`sacct/squeue`终态；未提交、重提、重跑、取消或改变任何科学作业，也未修改源码工作树。

## 冻结输入与分类

输入清单于2026-09-28 13:08（Asia/Shanghai）冻结：22份Markdown delta共470条结构化条目，外加3份Berry source-identity JSON，总计473条；完整路径、大小、SHA-256与marker/transcript状态见[输入manifest](2026-09-28-input-manifest.json)。22份Markdown delta全部通过`project_memory.py validate`。

此前255条分类沿用[9月24日分类表](2026-09-24-item-classification.md)及[9月21日补充表](2026-09-21-followup-item-classification.md)。新增218条逐条分类见[本次分类表](2026-09-28-item-classification.md)。473条分类合计：`new=260`、`refinement=142`、`duplicate=4`、`conflict=19`、`supersession=48`。分类表示条目与账本的关系；new/provisional不等于科学验收。

## SessionEnd audit queue

44个marker均为`pending-review`。此前39个分类沿用9月24日记录；新增/变化的5个marker为`01a0d277-474e-7a50-af15-bfcf4b3fd374`、`01a0d7af-5d2d-7a40-a3ad-2b833d82aa05`、`01a0dcf0-2efc-7ff0-925a-18d686fc4a02`、`01a0e223-9992-7153-b4c0-ede200de4997`（transcript为空），以及`01a0e64a-ab5a-7381-a1db-19915b7e95db`（transcript路径失效）。全队列有11个transcript可读、9个路径失效、24个为空；5个新增/变化marker都列为证据缺口冲突/未决。没有marker或delta被清除。

## 有证据支持的账本增量

- **HfO₂ Dojo dt/field-zero：** `53532/53569`（0.02 fs）与`53587/53588`（0.01 fs）均经`sacct`核为`COMPLETED 0:0`；0.01 fs pair的输入、KPT、STRU、binary身份和本地raw目录核对通过，每条轨迹有501个current/Berry样点及51个力帧。两点`ΔPz(.02)/ΔPz(.01)=4.000596`，有效场段逐点比值中位数`4.000039`，$h^2$外推RMS为`1.6979e-12 C/m²`。field/zero的raw `Pz` SD约`1.9437e-8 C/m²`，相减后`3.3785e-13 C/m²`。新增C-079仅登记为强烈离散误差指示；两个dt各自独立初始化SCF，不能称为收敛阶证明或已识别非零`χ_zx`。指标SHA-256为`dc255026795cdc56f2485e55b4e6eecf319d93e31b445bc94ed50afbcf6ad8d9`。
- **PBEsol+Dojo线性矩阵及AlP正号交叉筛选：** analysis报告核对21个作业`53603–53620,53630–53632`均为`COMPLETED 0:0`，166个远端/本地文件hash匹配。AlP `(+y,+z)` E/2E/3E三点的正号`Px/(EyEz)`约变化0.55%，through-origin斜率`-9.365473e-22 C/V²`。新增C-080只登记单符号幅值代理；缺同窗零场和四符号组合，不是`T_xyz/χ²`验收。报告SHA-256为`d8682ea18253a211d5489352e207746a4a54f892f5d87f4e64d040e63f2606fd`。
- **AlP/AlAs K16交叉批次：** 53702–53704 AlP为`COMPLETED 0:0`且远端`current_tot.txt`、`MD_dump`、`running_md.log`存在；53705–53707 AlAs为`FAILED 127:0`，partial files存在，日志有MPI signal 9和应用退出标记255。按失败前本地hash匹配的轨迹，31个共同上升沿点（20.64–21.24 fs）上的AlAs `q=ΔPx/(EyEz)`中位数为`-1.54306e-21`、`-1.54998e-21`、`-1.56429e-21 C/V²`；约98.4%场幅仍早于24.18244 fs选定平台窗，缺匹配零场及符号反转。新增C-081是partial-window筛选，不是平台响应或最终`χ_xyz`。signal-9根因未确认，不能称为已证OOM。处理器、partial TSV和raw-copy hashes见[只读snapshot](2026-09-28-scheduler-snapshot.txt)。
- **LiNbO₃线性与order-2作业：** 53727–53730虽报`COMPLETED 0:0`，但53730实际输入是W/S PBE+SG15 cell-relax，整批无效。修正作业53740–53743的远端INPUT/KPT/STRU与回执匹配，截至13:15仍为PENDING。Berry order-2作业53756–53758也仍PENDING；INPUT/STRU匹配，但order-2尚无运行态确认。
- **Berry q-cache候选：** clean分支`codex/berry-order2-qcache-candidate-20260927`提交`7692afe4c286608b0fac9bf01ea40f9a9dbb859e`经GitHub fresh `ls-remote`核对。候选局部600项矩阵等价PASS，小案例layout计时有改善；同布局cache/no-cache端到端及可分辨P/J门仍缺，不能称净加速或生产精度。
- **准静态补偿：** pending多占据delta中较早测试有探索性结果；同一脏树后续提出的系数表达与既有账本不一致。AG-49仍open，未采纳任何一侧为最终公式。用户暂停时最后的schema/identity改动尚未重新编译/测试，源码worktree保留dirty状态（AG-54）。未据此生成材料结论。

## 持久学习与canonical更新

稳定学习写入`docs/learning/2026-09-28-nonorthogonal-scalar-shift.md`、`docs/learning/2026-09-28-field-units-and-timestep-diagnostics.md`、`docs/learning/2026-09-28-rt-accepted-state-boundary.md`。canonical同步更新`CURRENT.md`、`CLAIMS.md`（C-079–081）、`RUNS.tsv`（新增15条带身份/运行状态的记录）、`IDEAS.md`（I-051）、`AUDIT_GAPS.md`（刷新AG-50/51，追加AG-52–54）、`VERSION_LINEAGE.md`、`TEST_FAMILIES.md`和`KNOWLEDGE.md`。AG-49保留准静态公式冲突为open。

## 队列保留决定

19条冲突、旧Berry identity JSON与当前源码谱系不一致、9个transcript路径失效及24个空transcript、仍排队的LiNbO₃/order-2作业、AlAs partial failure，以及用户暂停的dirty准静态工作树，均阻止安全宣告各delta/marker已完整覆盖。依项目规则，25个pending输入（22份Markdown delta、3份identity JSON）和44个SessionEnd marker全部保留；没有将原文移至`docs/research/inbox`，没有改外部status或删除marker。此为明确未决边界，不表示本轮没有合并安全增量。

## 验证

格式与身份校验通过：22/22 delta validate；`RUNS.tsv`为178条数据行、每行14列且run ID唯一；CLAIMS/IDEAS/TEST_FAMILIES分别81/51/45个唯一ID；本次分类补表218条；18个新增内部Markdown链接可达；修改文本无控制字符；`git diff --check`通过。冻结清单内25个pending输入及44个SessionEnd marker的SHA/status复核一致，全部保留。13:15只读`sacct/squeue`复查显示7个LiNbO₃/order-2作业仍为PENDING，原因与13:00快照一致。没有运行源码build或科学测试；只读调度查询及账本格式/身份检查不改变作业。账本同步随后提交并推送到指定分支；完整SHA与远端核对在本次handoff中给出。正式源码工作树`work/abacus-periodic-current-debug-lineage`保持审计前dirty HEAD `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e`，本轮未修改。
