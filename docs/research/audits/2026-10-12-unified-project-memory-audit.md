# 统一审计与立即主题整理

按 checkpoint-project-memory 的 merge-protocol / delta-schema 执行。固定账本为 `work/research-ledger`，分支 `docs/research-dialogue-ledger-20260805`，开始SHA `1f717b247e113c52d466db53b857582de1d3fe2a`，开始clean；根仓库已有其他任务的dirty/untracked内容保留。此任务不提交、重提、重跑、取消科学作业，不编译或重跑科学/源码测试，也未发送网页消息。

## 冻结和逐项分类

冻结于 2026-10-12T11:18:13+08:00：[34个pending输入路径/哈希、109个marker ID/哈希](2026-10-12-input-manifest.json)。31份Markdown共1029条typed记录，另3份旧Berry identity JSON。相对10/8有6份新增/变更delta；299条新/变更正文逐项分类：new118、refinement82、duplicate0、conflict20、supersession79。重复方法已通过索引指向一处正文，duplicate数量不代替证据核验。

730条不变正文按hash映射到前次位置，沿用既有分类/支持/目标，无接受升级：[映射](2026-10-12-reused-classification-map.json)、[前次分类链](2026-10-08-unified-project-memory-audit.md)。不是重新扫描历史聊天。旧Berry JSON/旧科学冲突沿AG47/49/54及前审保持open。

[逐条分类表](2026-10-12-item-classification.md)及[完整原文/证据/去向JSON](2026-10-12-item-classification.json)覆盖299项；支持等级独立于分类。commit存在仅支持source事实，缺独立测试/运行核验的数值仍provisional/open，不因附上canonical路径被接受。

## 核验与实际整理

- GitHub SSH22本轮完整ref确认main06e679f与完整子群develop3f99；checkout分别clean和tracked clean（旧data/tmp untracked原位）。补偿HEAD36741仅本地，没有同名remote ref；四文件Hartree probe dirty不覆盖、不提交。83个引用commit在指定隔离树可解析；其余引用包含非commit hash/不同支线/缩写，未当作身份认证。
- [58个定向证据入口](2026-10-12-artifact-evidence.json)中56个存在；两条猜测的直接summary/lowrank回执路径不存在，报告保持缺项，正文继续引用作者的确切子目录。不遍历全历史。导航同步8份文档的历史hash8/8匹配；修复学习03的U+0007 arg排版，其他作者正文不改。
- Si17个canonical目录（16exit0、一份PP-link setup exit1）的INPUT/STRU/KPT均匹配原run-hashes；源3f99、binary6a7ec实查匹配。failed原目录和ready重试分别保留。新增RUNS17条local/no-scheduler，以及54053/54054两个提交身份，共297→316条，14列不变，旧297行逐字不改。
- 两组Si45/48原始current/Berry/force/audit数据只读复算，共六项full/reduced与full-grid比较，完全复现现有metrics。分开初始raw P、Delta-P、same-grid symmetry error、full-grid error和logged净力/移除后的MD_dump；不用短窗判长期漂移。[复算证据](2026-10-12-numeric-verification.json)。AlP/AlAs36个源文件hash匹配；Li/氧/Nb与阴离子平移残差仍provisional，不接受配对/物种平均为收敛系数。
- 可读的native29+1skip与MPI29 non-death/rank旧日志、H诊断binaryba36实查匹配；未重跑。连续assembled-H差分、mixed-update和post-convergence updateHk不能认证unmixed output-density H残差。新accepted-history/jet/L2/X/nullable-midpoint工程链与旧747补偿科学门分开；没有production compensation caller或独立误差/响应界。
- 125只读合并查询54053/54054、53971/72及53980/54049超时，六项current-unverified；未查询其余68条Dojo状态，不外推。旧PENDING仅提交时间事实，本次新增HfO2行以current-unverified记录；未重复给AG60堆相同状态。

| 目标 | 实际变更/覆盖 |
|---|---|
| CURRENT | main06e、独立完整子群/补偿当前状态及按主题下一步，旧源码身份保持历史 |
| CLAIMS | C-090–094：发布/工程、Si网格、H闭合、Li位点及FCC原子残差的条件边界 |
| RUNS | +17local（含failed/retry）与54053/54054；source/binary/INPUT/dir有原回执，不补猜输出 |
| AUDIT_GAPS | AG63–67；旧AG49/54、身份、Berry/material问题不关闭 |
| KNOWLEDGE/learning | 一份 [学习正文](../../learning/sewing-grid-and-scf-closure.md)，索引复用existing脚本；bridge正文只在global skill，个人安装不是项目发布 |
| VERSION_LINEAGE | main06e/完整子群3f99已核remote；补偿36741未发布，binary98b2阶段不归因给dirty probe |
| TEST_FAMILIES/IDEAS | 五个新测试族、I055/056；模型/局部接口/完整运行/科学门分开 |
| memory协议 | 现有v2已一致，补冻结正文hash和独立会话覆盖门；旧无route/v1输入不重写 |
| 受影响主题入口 | clean且9月后未修改的根studies/shg-kpoint-symmetry/README已刷新；原保守阶段全文转 [history](../history/shg-kpoint-symmetry-through-2026-10-08.md)，相对链接重算，旧版数值/来源/负结果保留 |

根CURRENT/规则/其他dirty与untracked主题页不覆盖。上述root主题页属于外层仓库，只是本地整理，未被纳入固定账本commit；historial副本在账本发布。旧理论/补偿正文仍原位，新的可维护说明由索引链接；不全库迁移，不移动原始结果。

## 队列与未决项

仅 `20261008-164408-shared-theory-navigation-and-implementation-boun.md` 三条完全覆盖：8文档hash、已有ledger发布、排版缺项已检查；原AG49/54明确仍open不是覆盖缺失。inbox原文仅frontmatter status→merged，正文/其余字节完全相同。只有本次发布与remote完整SHA通过、外部冻结hash仍相同后删除这一external delta。

其他33输入保持pending：科学/identity/driver/运行证据未解决；个人bridge历史测试数/Pro补发范围尚有限制，不把整个input标merged。static-cn前插和后续142条新增按hash对应730旧项，不因为新工程进展清理混合大delta。当前记录全已入逐项覆盖表，但provisional/open不是完整安全合并。

109 marker相对前审55变更/新增、54不变。93缺可读transcript，16存在仅检查路径/大小，本次未全读；关联delta、旧审计会话重现或文件存在均不足以独立完整覆盖。所有marker对象/路径/可读性和冻结hash在artifact证据，全部保留，不默认扫描109个聊天。已不存在的前审设计delta由前次发布清理回执解释。

## 验证与发布

[验证记录](2026-10-12-validation.json)包含31delta schema、316行14列/旧行、稳定ID、受影响Markdown链接/围栏/表格、原文byte-equivalence、299分类+730映射、143个冻结对象hash、检索路径与git diff。旧history引用失效如有，区分原先已失效和本次引入；不虚报整个库链接都通过。

[发布/清理回执](2026-10-12-publication-receipt.json)将保存实际commit/push/remote SHA和唯一可清理对象。发布失败或hash漂移时外部输入和marker保留。未接受的科学内容仍是明确下一步，不自动补算。

## 实际发布、清理与并发追加

内容commit `fd6f7b12cf20a01251165d9ee8221ae9f8cad71c` 已通过GitHub SSH22推送；ls-remote完整SHA同本地。清理前重查143个冻结对象：142不变，完整子群delta追加136–138（前135正文hash不变），另有新增marker `01a1198b-07c0-73b3-9c0e-d751e1c2056c`。新内容不在冻结范围，原位保留，不补猜分类。共享导航delta自身hash仍为冻结值且归档byte-equivalence通过，仅删除该external文件；所有marker保留。最终队列33输入、110marker；没有把其他对象的漂移豁免为可清理。发布回执记录content SHA和本次清理门，随后提交该回执并再次核对远端。
