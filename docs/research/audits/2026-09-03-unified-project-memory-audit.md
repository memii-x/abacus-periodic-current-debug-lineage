# 2026-09-03 项目记忆统一审计

状态：部分合并，未闭合输入保留队列。本轮未提交、重提、取消或重跑任何科学作业，也未修改科学源码工作树。

并发边界（11:48复查）：`20260902-193933-field-symmetry-review-baseline`在冻结快照后被原任务追加，新增恢复工作/只测保守子群、fractional-versus-Cartesian调用修正及新测试记录。它本来就保留pending，本轮不清除、不覆盖；下文185项仅指冻结输入。新增dirty binary `D648E0...`和`results/shg_static_subgroup_20260903/`不属于本次复算/科学验证范围。原“暂停”是冻结时的历史状态，不是对原任务当前状态的断言。

## 输入与处置

固定账本分支为`docs/research-dialogue-ledger-20260805`，起点`12ce3571c7e69c764e619f621ea846d09b4d56bf`，起始工作树clean。11份delta的base均为该提交。输入共185项，分类为new 49、refinement 85、duplicate 1、supersession 44、conflict 6；分类不是科学证据等级。

- [输入原文、SHA及marker索引](2026-09-03-input-manifest.json)
- [185项逐条分类与处置](2026-09-03-item-classification.md)
- [252份本地资产身份及复算指标](2026-09-03-artifact-evidence.json)
- [只读调度与远端文件身份](2026-09-03-remote-evidence.txt)
- [GitHub完整refs](2026-09-03-git-evidence.txt)、[不可变源码检查](2026-09-03-source-evidence.txt)、[测试记录](2026-09-03-test-evidence.txt)

工具输出归档仅去除行末空白以通过Git检查，不修改数值。远端复合命令末条warning查询因CRLF路径失败，随后同路径独立查询成功，两次记录均保留；此前的sacct与hash行正常返回。

原始delta只把status改为merged归档进inbox；除非其所有条目已有采纳、条件性保留或明确排除，不清除外部文件。以下5份已覆盖：

| delta | 处置范围 |
|---|---|
| 20260831-134245-quasistatic-dc-excitation-acceptance | 研究目标、动态极化边界、老师审阅先行、校准方案；I-026及learning |
| 20260831-144857-pull-active-mask-pre-excitation-version | Git/ref、ZIP、专项测试核验；治理警告保留，不放行科学运行 |
| 20260831-150954-erf | 教程/共享定义及原分享hash；G_h^S约束，FOH诊断；历史重放不冒充本轮重放 |
| 20260831-210817-hse-common-frame-density-and-missing-left-exx-au | source-only缺项、固定离子设计与frame学习；没有提升运行误差量级/性能结论 |
| 20260901-224851-ws2-49028-partial-run-cancellation | 历史取消终态、最终文件与警告；未补跑 |

以下6份仍pending，已有安全部分写入账本，但不作完整合并：

| delta | 阻塞或剩余验证 |
|---|---|
| 20260831-234201-rt-tddft-four-dialogue-knowledge | D19百分比推阶与另报数字不一致，原始指标口径缺；附件未核 |
| 20260901-132025-td-hse-moving-ion-frame-audit | 复杂旧模板/构建flags/smoke及验证链未全闭合；49283仍运行，无完整科学验收 |
| 20260901-142738-mos2-kpoint-ramp-result-checkpoint | 终态/INPUT核验，但本轮未独立重算全部F/J/P指标与投影校准 |
| 20260901-180951-mos2-projection-coherence-diagnostic | WFC重算、WSL独立构建及全部运行身份、反对称力归因未闭合；现存汇总不替代原始复算 |
| 20260902-003659-rt-k-point-field-symmetry-development-ownership | 接口与执行支持范围多次演进，完整保场群/EDMK/force仍open；保留开发上下文 |
| 20260902-193933-field-symmetry-review-baseline | 缩群原始数组通过，但源码未提交、结果README落后、完整目标未验证；不能安全当正式版本合并 |

## 关键结果和更正

1. **HSE缺项及新验证Run。** 不可变439aaccc中，TD EXX的k层添加与HR/SR缓存分离；b925a3b引入重折cache且为d862祖先，支持C-036的源码结论。d742共同P0/history与left-EXX修复、db1 fallback均与GitHub完整SHA匹配。49171的`sacct COMPLETED 0:0`对应仅2秒初始化后报HSE不识别；不能当TD通过。49283在11:28快照为RUNNING，INPUT与binary实测一致。Run registry旧pending保持原样，审计没有反写backend。
2. **模板身份纠正。** 冻结8×8 patched INPUT hash为`91d3bd29d5978d19914cb91aa7e62f1206990f30f1524e19e9822826966a9f53`，本轮实测与历史报告一致；47393/47394为容纳手工srun子案例的allocation，正式Job后来均取消。RUNS不再把allocation终态和手工子案例终态混写。
3. **WS₂取消后文件与快照。** 49028取消前的2299行是历史快照，当前最终`current_tot.txt`有2302行、末索引2302；不足25 fs。本文不在未再次校准输出索引的情况下把2302直接解释成精确物理终点。六条Memory Allocation Warning和约`neg=-1.8769e-4, ima=3.2642e-9`起始电荷警告已核；未见fatal/abort/OOM/NaN匹配，不能据此归因慢速或泄漏。SG15/论文NAO是后续候选，论文资源数字未在本轮核原文，不写成已验证结论。
4. **MoS₂数据边界。** 49118–49120及49188/49191终态和INPUT已更新，49172也完成；被替代扫描49173–49182、49189、build 49190均0秒取消。保存的coherence与三角门控汇总已哈希，9项后处理unit tests通过；本轮未重算全WFC，因此只记录未分辨小场excess与待验证解释，不新增物理相干归因。y场曾误绘z分量的解释明确撤回；历史混源/混cadence dt点排除严格Richardson用途。
5. **对称性scope。** corrected operator sewing与full-BZ自身DMK检验属于不同门槛。早期minus-A/fractional scalar归因已撤回；完整8操作群的有限场失配不能被缩到4操作后的成功抹除。本轮直接复算14线程现存8→5 k点数据：DMK相对Frobenius误差`2.8484817447695117e-14`，三分量电流最大差`6.455670940547834e-18/3.696788150214325e-18/1.6020781164367837e-17`。这只是未提交树的Si静态-sewing子群证据，EDMK/力、Berry、HSE、多MPI和移动离子不放行；源码原任务已暂停，本轮未改它。
6. **场与学习。** 当前约束谱为端点平均stage $G_h^S$；FOH仅诊断。新开发amp=F与旧amp*(1-c)分版本。共同连续场、追加步长advisory政策、有限时间动态Berry、条件性Richardson以及先报老师完整方案均进入[学习笔记](../../learning/rt-field-frame-and-validation-boundaries.md)。旧对话高阶余项写法不作为ABACUS定理采纳。

## SessionEnd覆盖

共14个marker。只对先前已审历史之后的增量做候选索引；提取同时识别`channel=final`及`phase=final_answer`，避免误把没有旧channel字段当没有回复。对未证明旧历史覆盖的会话不以“本轮无增量”直接清理。

| session ID | 分类/处置 | 理由 |
|---|---|---|
| 019fe233-ef48-7112-8825-a31527d5ce8f | refinement，保留 | 49028取消delta已覆盖，但新SG15/论文轨道讨论及未证明已覆盖的旧历史仍在 |
| 019ff511-371e-70f2-ad60-16132d6d96b2 | refinement/open，保留 | 本轮截点后无新final，不等于整个旧会话已审 |
| 01a004fc-81fc-7e43-83e5-e6e208d0326c | refinement，覆盖后可清 | 旧历史8月31已审；两条新增最终解释的条件性窗口/误差系数结论进入learning，未采纳未经证明的局部高阶余项 |
| 01a00afd-22b5-70c0-99f6-174950ea3086 | refinement/supersession，覆盖后可清 | 旧历史已审；新增8个final对应教程、默认顺序与四谱口径，D03覆盖 |
| 01a01f8d-c5c0-7891-bcd3-6e9bf2487c68 | conflict/refinement，保留 | 复杂MoS₂数据与版本链仍pending；不按终态成功清整会话 |
| 01a04816-a786-77a0-b389-ee13fc2327df | duplicate，覆盖后可清 | 先前统一审计及人工处置已写固定账本/automation memory；此次无新增用户或final候选，不重复历史扫描 |
| 01a055cd-8725-7593-abbe-0a58a19d5790 | refinement/conflict，保留 | active-mask与计划已覆盖，但四对话D19口径仍open |
| 01a057c0-814b-7131-850c-89db98603ad5 | new/open，保留 | marker指向的transcript文件不存在；定向目录检查未找到 |
| 01a057c6-b197-7db3-822d-1ccef5dab545 | new/open，保留 | marker指向的transcript文件不存在；定向目录检查未找到 |
| 01a057c8-c22c-7e50-8ab0-7cd7e11799a9 | refinement/conflict，保留 | 静态source delta已覆盖；HSE Run/构建/科学验证delta未闭合 |
| 01a05855-bea9-71a0-b70e-09f6585b74fe | new/open，保留 | transcript_path=null，未找到定向同ID文件 |
| 01a05d80-957b-7040-a782-64f5202e01d0 | new/open，保留 | transcript_path=null，对应日期目录亦缺，不能假定内容无价值 |
| 01a05dd1-bb50-7840-884d-79c8bf737f88 | supersession/conflict，保留 | 最新解释补充static子群只是临时范围；未提交实现和完整科学门槛继续open |
| 01a062ab-e485-7f41-a014-9811f1ce6a6f | new/open，保留 | transcript_path=null，定向目录检查未找到同ID文件 |

8月31日用户放弃的是不同三个ID，授权不扩展到本轮缺记录marker。当前不要求重复整段旧历史，后续按本清单的具体缺口补审。

## 验证、Git与清理契约

- 本轮重跑现存active-mask测试二进制：norm 11/11、upsi 4/4；没有重建或科学执行。原LastTest.log在目录改名前生成，路径不同本身不作为失败或新的构建身份。
- projection Python测试9/9，field selector 4/4，四对话48轮/10来源hash、链接及纯算术验证通过；两个ZIP实测hash匹配，分别7492条目和20文件。
- 通过[只读脚本](2026-09-03-verify-evidence.py)重算Si数组并登记252资产；这是数据复算，不是科学重跑。本轮没有进行新的电流/极化加载绘图流水线，也没有宣称独立重算所有MoS₂J/P指标。
- RUNS共121行，每行14字段。提交前检查UTF-8、Markdown结构/表格/链接、重复ID、delta正文与输入hash、git diff；详细机器验证见本目录validation记录。
- GitHub SSH22失败后443核验refs；不改SSH全局配置。仅提交固定账本分支；源码c760工作树的用户修改保持不动。
- 只有commit/push及远端完整SHA相等后，才按原始hash重检并清5个外部delta和3个覆盖marker。若输入变化则保留，禁止清新内容。原文可从已提交input manifest/inbox恢复。剩余应为6份delta、11个marker，新增输入另计。
- 推送失败或不可安全覆盖的项目保持队列；完整交付SHA及实际清理数量写本轮automation memory，避免提交自引用。
