# 2026-10-05 项目记忆统一审计与整理

固定账本：`work/research-ledger`，仓库 `memii-x/abacus-periodic-current-debug-lineage`，分支 `docs/research-dialogue-ledger-20260805`，开始HEAD `3824e8576dafe60df723fcb9ced4bea7054eb831`，初始工作树clean。按安装版checkpoint-project-memory及其merge-protocol/delta-schema执行；沿根include定位固定账本。只读现有源码、产物、输入、日志和相关会话，不构建、不重跑测试，不提交、重提、重跑、取消或修改科学作业。

## 冻结输入与复用范围

先用skill脚本列pending/audit-queue，再运行audit-diff。冻结的时间、绝对路径根、文件名、完整SHA-256、每条正文哈希、marker ID/status/hash见[输入manifest](2026-10-05-input-manifest.json)。本轮29个pending输入为26份Markdown delta（608个typed item）与3份Berry身份JSON；SessionEnd为51个pending-review marker。

相对[10/1冻结清单](2026-10-01-input-manifest.json)，73个文件不变，7个变化/新增：一个delta、两个变动marker、四个新marker。上次已完整归档和清理的四个delta不再pending，其缺席有10/1已发布回执，未将一般缺失自动解释为merged。

唯一变动delta `20260924-213354-multi-occupied-static-cn-test.md` 现141条：前插4条、末尾追加60条。用正文哈希核对，旧77条保持不变，旧#1–77对应当前#5–81。它的base_ledger_commit为36acddcf24dcf931f021928f6340919467a6d0dc；与当前HEAD不同仅是审查信号。64条新增为当前#1–4、#82–141，逐条关系、证据处置、目标ID在[分类表](2026-10-05-item-classification.md)。分类合计new=33、refinement=15、duplicate=0、conflict=1、supersession=15；分类与支持等级分开。

其余25份Markdown和3份Berry JSON的路径、hash及条目按manifest逐一冻结，分类引用[10/1审计链](2026-10-01-unified-project-memory-audit.md)及其引用的9/28、9/24分类，不重读/重写稳定输入。旧77条引用9/28同delta #1–77；旧公式/身份等开放依赖未发生足以关闭的变化，继续沿原ID和原证据保持open。完整覆盖映射为544条既有正文哈希沿旧分类链、64条本轮逐条分类，合计608；3份Berry JSON沿AG-47未决处置。

## 证据核对与接受条件

逐文件source/INPUT/output/binary哈希、Git状态/提交链/远端ref、CTest原日志、marker原对象及相关transcript哈希在[artifact evidence](2026-10-05-artifact-evidence.json)。本轮接受的是下述局部事实，科学精度和算法放行仍遵守各claim条件。

- official-first候选确以固定official `ebc79913134f314888b44c78e27edcac4555b5b4`为祖先，27个本地提交至`ca5f80908b05fcd681ebf44d73d58a96f4b36f1c`。候选当前有24个tracked dirty文件。成功的GitHub ls-remote显示同名候选ref不存在、main为`70f5df450f2ad2620ebc8689d22c1526264de870`，固定账本ref与开始HEAD匹配。本审计不推送候选、不修改main。旧31分支/20工作树等数量与官方PR/release快照保留为当时的记录，不声称已刷新今天upstream。
- 当前候选source包含weighted polar、严格正权重集合、global-electronic-step cadence=2、默认关闭TSV诊断和BLACS-grid reductions；MPI selected Gram/transform用PZHEEVD/PZGESVD保持block-cyclic，不再root gather。adapter source SHA-256为`89774f7c90fac0356264dbe3db46747fd81944d1e435068a6b59120f47d7c418`。basic/HSE现binary分别为`d42348ce7750e72d813bec1ccbc902f7bf318eadd61108a9d2f3ee87c816e8d9` / `889aca5e785b33a80dad9ed5f20e943d9c73c529f0ca12436a103f401a6921ba`。10/5 01:15保留的LastTest.log各有4个Test Passed、0失败，内部6+2+4+4个GTest；历史multi-rank运行范围按源guide记录，最新CTest本身不证明其所有np4/np2命令。无新材料diagnostic或净速度结论。
- 检查21个canonical本地smoke目录、INPUT符号链接、console/running_md/current/field/A哈希。20例有有限的5或9点current和对应5或9次真实SCF收敛；np2 LAPACK失败例无SCF/current，日志明确exit1，保留与仅改scalapack_gvx的重试关联。最初两例np1有FINISH日志但无显式ABACUS_RUN_EXIT，RUNS不补造exit0。其余成功例具run-local exit0。
- 71f与f466四对current各自哈希相等，限于这些短工程用例；on/off和endpoint输入通过现有身份回执查询，不认证一般物理等价。crossing-working-001两例虽exit0且坐标wrap但无sewing，分类为受支持负结果/覆盖冲突；002两例及双k HSE在console实际报告accepted_step4（nks1/2）。只支持调用路径，不能提升为全轨迹换像F/P/物理能量不变性。
- 补偿维护工作树当前binary为`50c9ed30bd69515ea2ca1efed8cb6b070b54d254ffffc1a7abed57292e64ed36`；四个源hash与维护guide、LastTest.log SHA`0843a81376212c18285c8332820565f8e4bc47fa3504f3337d3f7f0f89378c4d`一致，2个Test Passed，6个GTest。可替代AG-54未构建状态，但fresh-driver schema/identity/DMK输出仍未验收。AG-49的科学系数判断和材料稳定性不因维护构建关闭。
- 加权正交化学习只接受在SPD S、满列秩C、固定正F条件下的Procrustes推导及当前实现；不将不等占据旋转当保持密度的规范变换。10/4一次性stdin NumPy/MKL数字和时延没有当前可定位的独立原命令/产物，当前01a004fc marker仅指10/3短续段；#140/#141保持provisional/open。外部论文算法归属与PR最新状态不另加未经核证结论。

此次变更没有新增远程scheduler事实，因此没有SSH scheduler查询。既有53763/53764及其他未变运行状态继续带原观测日期；没有把其终态当科学验收。

## 实际整理变更与正文归属

| 位置/ID | 已应用变更 | 当前/历史边界 |
|---|---|---|
| [CURRENT](../CURRENT.md) | 刷新official-first候选、dirty追加及补偿维护状态，指向本轮报告 | 精简入口，旧科学主线与未决项保持条件 |
| [CLAIMS C-087–089](../CLAIMS.md) | local integration、最新weighted/distributed kernel、补偿维护三种局部证据 | 不声明材料、时间阶、完整restart、GPU或正式发布通过 |
| [RUNS](../RUNS.tsv)、[TF-RT-OFFICIAL-BASELINE](../TEST_FAMILIES.md) | 新增21条本地运行索引及测试族，明确none-local scheduler、目的、关键参数、目录、原binary/INPUT身份 | 保留失败np2/重试和crossing001/002差别，14列不变；不把新binary重绑旧运行 |
| [I-052/053](../IDEAS.md)、[AG-49/54/57/58](../AUDIT_GAPS.md) | official-first决策、weighted方法的下一门、维护已构建边界和仍缺材料/driver证据 | early stable-first、no-caller、live handles、clean snapshots不再作为当前状态 |
| [KNOWLEDGE](../KNOWLEDGE.md)、[occupied-subspace学习](../../learning/03-occupied-subspace.md) | 方法索引统一到一个weighted推导及source/test入口；明确wg、SCF链、cadence/diagnostic适用条件 | 不重复全文到启动页；NumPy微基准不升级为ABACUS性能 |
| [VERSION_LINEAGE](../VERSION_LINEAGE.md) | 按子线连接27提交、latest dirty和旧维护树，链接唯一source合同和运行回执 | 阶段历史与当前分开；完整commit与binary哈希可查证据JSON |
| [被取代边界](../history/RT-candidate-before-2026-10-05.md) | 保存审计前AG-49/54原文、ID、条件、来源HEAD及当前链接 | 只转存本次被替代叙述，不搬研究资产、不做全库迁移 |
| 项目studies/rt-code-maintenance两页 | 加10/5当前入口，标阶段记录为历史，更新维护导航 | 完整设计/合同继续在候选源码guide，根工作树既有改动不纳入账本提交 |
| 记忆规范与格式 | PROJECT_MEMORY_PROTOCOL及studies/project-memory-schema已与现行skill一致；修正C-078/TF-BERRY-LINK-ORDER中两处既有未转义表内竖线 | 规范无需重写；兼容legacy delta，格式修复不改变科学内容 |

未修改正式源码、候选源码、原始输出或提交INPUT。未移动文档/数据；新增历史摘录使用既有history位置并链接当前项。中央报告和方法页保持唯一正文，其余为摘要与链接。

## 队列覆盖与未决项

没有delta满足整份清理条件：旧Berry source/binary/inventory冲突、AG-49科学判断、atlas的off-diagonal解释/资源证据以及会话/临时数字定位缺口仍在对应输入。新增64条已经逐项表示或明确保留provisional，不据此把混合141条delta标为merged。26份Markdown和3份JSON均保留外部原文，不创建“部分merged”归档件。

6个变动/新增marker逐ID分类见分类表：两份续段/混合session仍未独立完整覆盖；三份新marker transcript_path=null。其余45个hash未变的marker沿旧coverage-open处置。唯一可清理为上次审计自身session `01a0f3cc-4317-7350-9767-afc3bdc0a49d`：核对own ID、规则+自动化两user消息、一次task与一次final；对应报告/四份merged归档/发布及cleanup已入账，final之后仅token、complete和settings事件。原marker对象、transcript SHA及事件覆盖摘要均保存在证据JSON。只有账本本轮发布和完整远端SHA核对、冻结hash复核通过后才执行该marker清理，其他marker保留。

## 检查、发布与清理回执

本节的实际结构、链接、ID、队列hash和检索结果由[validation](2026-10-05-validation.json)记录；发布/清理完成后的完整SHA与状态记录在[publication receipt](2026-10-05-publication-receipt.json)。本报告不以自身内容SHA作为自引用身份。

检索必须覆盖新本地run key、weighted polar/fractional occupations、旧curvature/helper关键词、旧词的历史fallback及被替代no-caller阶段的后继。运行索引不改schema、不重复ID；Markdown与diff检查后只提交固定账本分支并正常推送GitHub，核对远端完整SHA。清理严格按独立覆盖及冻结hash执行；失败则保留对应外部输入。

本轮检查已通过：26/26 delta结构有效；608条typed正文覆盖链完整，旧77条哈希和次序精确匹配；RUNS为201条数据×14字段且180条旧记录逐字段不变；C/I/TF为89/53/46个唯一ID，inbox90个ID无重复。13个涉及Markdown、81条相对/本地链接、22个表格、公式/代码围栏和文本控制检查通过。7个真实lookup查询包括53756同时命中canonical/pending、weighted方法、curvature helper、Cholesky method历史fallback及official-first的当前/待审关系；只确认检索路径，不推断跨聊天节省或自主复用率。diff检查通过，只有RUNS既有LF/CRLF转换提示。

项目根的两份维护主题页已在本地同步，但根工作树还有大量既存改动，本轮没有把根仓库或候选源码纳入固定账本提交。完整source合同和运行回执仍在既有路径，证据清单保存此次核对的来源hash；固定账本发布范围以本报告所列中央文件为准。

实际发布/清理：内容提交 `39fd34d9885febe95494967c99f69d897f1a84be` 已经HTTPS推送，ls-remote返回相同完整SHA。清理前audit-diff显示80项unchanged、无changes/absent，逐文件冻结hash与唯一可清理会话transcript再次匹配；随后仅删除01a0f3cc上次审计自身marker。29个pending输入保留（26 Markdown+3 JSON），其余50 marker保留。没有delta被归档或标merged。完整清理原对象及回执见publication receipt。
