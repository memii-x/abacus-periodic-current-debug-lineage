# 2026-10-08 统一审计与主题整理

本轮按 checkpoint-project-memory 的 merge-protocol / delta-schema 冻结输入，审计后立即整理受影响主题。正式账本为 work/research-ledger，分支 docs/research-dialogue-ledger-20260805，开始完整 SHA 为20d0211a39c5782905985ff0c7f24c3d332d6341。科学作业仅只读查询，无提交、重提、重跑、取消、编译或新测试。

## 冻结输入和增量

冻结于2026-10-08T11:25:59+08:00：[完整路径/hash/marker ID清单](2026-10-08-input-manifest.json)。32个pending输入（29 Markdown、3 Berry JSON），55个SessionEnd marker。相对10/5：28个delta unchanged，1个旧delta变化、3个新增；50个marker unchanged，5个新增，1个前次覆盖marker已不在队列。缺席由前次回执解释，不当作本轮清理。

分类汇总：conflict=9, new=34, refinement=50, supersession=31。

732条typed记录中，608条按正文hash沿用[10/5报告](2026-10-05-unified-project-memory-audit.md)及其分类链；本轮114条static-cn新增（#1–6、#148–255）和10条新delta，共124条逐项分类。static-cn当前#7–147精确对应旧#1–141。正文未批量改写。[逐条分类/目标覆盖](2026-10-08-item-classification.md)、[机器清单](2026-10-08-item-classification.json)分别记录关系分类、证据支持、原文证据链接和去向。

## 核对结果与边界

- main完整SHA78b23de9a094ed51452ffdfe8eb376f93bf59d05、develop-symmetry完整SHAc899c7919e6f1a4e4c47250ed220ee72aef8db5e均clean并与GitHub完整ref匹配。main包含96a/f617后继；未修改这些source分支。
- main的TD Berry caller显式传A_state_ha，overlap使用translation×lat0场相位；96a原缺项是已取代的阶段事实，非零A算符协变/物理P/J门仍open。源代码presence不替代测试或材料验收。
- Dojo53980–54049共70个unique job，manifest和最终本地INPUT/KPT/STRU逐例hash匹配。源码2693557cc789028e89132a2824ccab817d790194，binary68628e3ee19b547299fdaa0a10885b303ba5269b23a33200c663634edb025526，dt.05/.10各32例，.02六例。LiNbO3新K12不与旧K10/SG15混成baseline。
- 用batch_status按125合并只读查询76个Dojo/HSE作业，SSH22超时，全部current-unverified。70-job PENDING是10/7提交快照；53971/72当前结果未核。53965/66历史PENDING取消、53968/69的32029取消按本地回执记录，非本轮取消。
- 新增20条local运行身份，逐个核INPUT hash与run-identity；每个保留source/binary/运行目录。f617 .04 field/zero完成，.01场/零无正常退出；DZP failed/pathfix interrupted/detached completed保留retry；main78b replay exit0而指标未分析。初始Gaussian subgroup在strict gate失败，不混入fixed23成功证据。
- 49120已有唯一RUNS行，旧orbital原始hash缺失；51937缺独立行且case metadata/提交回执有歧义，不倒填新replay source。短子群full/subgroup/重复/零场、HSE build均保留工程限制。未独立重算原报告数值，不把模型/局部测试升级为材料精度。

## 实际整理与目标覆盖

| 目标 | 本轮变更与ID |
|---|---|
| CURRENT | main/develop当前摘要、Dojo/HSE只读下一步、I-054导航 |
| RUNS | 201→297条，14列不变；70 Dojo、6 HSE、20 local；旧记录不变 |
| CLAIMS / history | C-087/088更新发布/cadence边界；旧条目转既有RT-candidate历史页，保留ID与原文 |
| AUDIT_GAPS | 更新AG-57/58，增加AG-59–62；旧AG-49/54冲突和driver门继续open |
| KNOWLEDGE | material→case→INPUT/source/job/dir入口和共享12CPU政策；原6CPU/2任务默认被取代；resource helper未测试 |
| IDEAS | I-052发布边界刷新；I-054用户选择单课题，EFISH参数/材料/预算未批准 |
| VERSION_LINEAGE | main78b/developc899、Berry endpoint-A后继、源码/运行接受边界；细节引用已有原报告 |
| TEST_FAMILIES | Dojo dt、MoS2 sHG metric、unitary short、DZP replay；失败/重试及科学门 |
| PROJECT_MEMORY_PROTOCOL | v2 topic/单route提示不代表接受；无版本号/v1兼容与canonical去向 |

正文继续保持原主题/学习/回执位置，其余索引链接引用；没有全库迁移或改源码/根规则。旧CURRENT科学线未因新工程记录而扩大接受范围。

## 队列处置与阻塞

仅20261007-151044-checkpoint.md两条完整覆盖：用户选择与未批准示例均有设计文档对应，原文归档至inbox，仅frontmatter status变为merged。科学未批准是明确下一步，无证据冲突。

另三份本轮涉及delta不标merged：static-cn含旧公式/driver/科学判断与身份未决；case-policy含49120/51937和resource helper验证缺口；Dojo含当前运行状态/输出无法核实。28份未变输入按前审保持pending，3 Berry JSON的AG-47冲突不变。安全部分入账不清理整份。

五个新增marker：01a10b1e有transcript，原SHA8d07f243923e78345595bd84955c9d8e0716c666d8d3331871be43f18f3fd4c7，核对11条user消息及final；前审报告和策略增量支持已读内容，但本轮相关input仍open，保守保留。01a10f4c、01a114b5为null路径；01a11526、01a11548声明文件不存在，均保留。50个旧marker沿既有覆盖处置。本轮不清理任何marker。[原marker对象与证据hash](2026-10-08-artifact-evidence.json)。

## 验证、发布和清理门

[验证记录](2026-10-08-validation.json)检查Markdown/TSV列、重复ID、链接、124条及旧hash映射、归档原文、git diff和检索。发布通过且远端完整SHA匹配、清理对象冻结hash不变后，只删除上述设计delta；其他全部保留。实际SHA、清理对象与复查结果见[发布回执](2026-10-08-publication-receipt.json)。

## Pending文件清单

| 文件 | 条目/类型 | 处置 |
|---|---|---|
| 20260918-010454-berry-precision-stable-phase-20260918.md | 57 | retain pending |
| 20260918-181217-berry-phase-current-hse-smoke-boundary.md | 47 | retain pending |
| 20260920-001205-berry-current-source-hse-third-order-validation.md | 13 | retain pending |
| 20260921-124652-occupation-threshold-and-hfo2-k1-validation-2026.md | 48 | retain pending |
| 20260921-201654-linbo3-active-mask-rerun-package.md | 5 | retain pending |
| 20260922-164034-prepare-dojo-input-bundle-for-systematic-rt-exam.md | 24 | retain pending |
| 20260922-225434-alas-linear-tensor-raw-plots-and-preliminary-fit.md | 7 | retain pending |
| 20260923-002702-submit-linbo3-pbesol-dojo-relax-scf-pyatb-workfl.md | 4 | retain pending |
| 20260923-010354-prepare-alp-cross-second-order-multi-field-revie.md | 7 | retain pending |
| 20260923-124500-hfo2-final-dojo-direction-follow-up.md | 6 | retain pending |
| 20260923-162818-consolidate-rt-system-test-analysis-catalog.md | 28 | retain pending |
| 20260923-191512-berry-phase2-matched-build-and-r3-reference.md | 41 | retain pending |
| 20260924-000555-linbo3-k12-xyz-submission.md | 1 | retain pending |
| 20260924-002817-quasistatic-compensation-validation-20260924.md | 58 | retain pending |
| 20260924-182502-scalar-energy-shift-covariance-test.md | 4 | retain pending |
| 20260924-184023-submit-alp-alas-k16-cross-field-rt.md | 3 | retain pending |
| 20260924-211508-alp-yz-vector-observable-figure-set.md | 1 | retain pending |
| 20260924-213354-multi-occupied-static-cn-test.md | 255 | retain pending |
| 20260925-133057-alp-alas-k16-occupation-threshold-failure.md | 17 | retain pending |
| 20260926-132605-linbo3-pbesol-dojo-linear-rt-submission.md | 16 | retain pending |
| 20260927-154437-linbo3-polar-axis-order2-candidate-source-and-fi.md | 7 | retain pending |
| 20260928-161034-memory-audit-organization-and-lightweight-run-re.md | 11 | retain pending |
| 20260928-163245-rt-studio-monitor-extraction-phase-one.md | 15 | retain pending |
| 20260928-190327-abacus-rt-agent-skill-routing-and-authorization.md | 13 | retain pending |
| 20260928-rt-analysis-skill-upgrade.md | 7 | retain pending |
| 20260929-132432-dojo-atlas-response-extraction-preview.md | 27 | retain pending |
| 20261006-230420-material-case-retrieval-and-test-resource-policy.md | 7 | retain pending |
| 20261007-011040-dojo-linear-dt005-dt010-and-linbo3-k12-submissio.md | 1 | retain pending |
| 20261007-151044-checkpoint.md | 2 | full coverage; archive merged |
| berry-precision-order2-ao-reference-source-identity-20260918.json | JSON | retain pending |
| berry-precision-order2-source-identity-20260918.json | JSON | retain pending |
| berry-precision-stable-phase-source-identity-20260918.json | JSON | retain pending |

审计期间并发新增：冻结hash复查发现static-cn已由255条增至256条，audit-diff仅定位新#256。该项在冻结范围之外，本轮不覆盖、不标merged、不清理；原1–255正文hash仍不变。此前86个其他输入/marker保持冻结hash。下轮先审核#256及相关开放依赖。

实际发布/清理：内容提交`a3c6a758391c1a8bdcb3329ac08cc7e0b1d7537b`通过GitHub SSH22发布，ls-remote完整SHA一致；HTTPS443连接失败。再次核对设计delta冻结hash及归档body后，仅删除该外部delta。保留31个pending输入、55个marker；并发#256留待下轮。固定账本格式/diff通过，所有科学作业与源码分支保持原状态。完整回执见publication-receipt。

学习正文同步：03-occupied-subspace.md 的旧候选every2改为当前main默认1/sHG仅1，加入Gram/density/Berry determinant phase分别验证条件；来源为冻结static #164/176/178和当前parser，旧数值/阶段仍在历史审计。
