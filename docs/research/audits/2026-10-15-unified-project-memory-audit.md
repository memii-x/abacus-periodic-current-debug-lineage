# 统一审计与同次主题整理

固定账本：`work/research-ledger`；分支 `docs/research-dialogue-ledger-20260805`；起始SHA `436fcbc0428de70e8b4b1065fe13c774e49b1595`，工作树clean。按已读取的checkpoint-project-memory / merge-protocol / delta-schema执行。根工作区和HSE/补偿/源码其他作者改动原位保留，没有覆盖或提交它们。本任务不提交、重提、重跑、取消科学作业，不编译或重新运行源码/材料测试，不发送网页消息。

## 冻结输入和逐条覆盖

冻结于2026-10-15T11:41:48+08:00：[37输入（34Markdown/1156条、3旧Berry JSON）与164个SessionEnd marker的绝对路径、哈希及ID](2026-10-15-input-manifest.json)。先使用skill pending/audit-queue列清单，再以10/12 manifest调用audit-diff。8份delta变化或新增；不存在的共享导航delta由前次发布/清理回执解释，不重复合并。

1026条相同正文沿[逐条哈希位置映射](2026-10-15-reused-classification-map.json)引用[前审](2026-10-12-unified-project-memory-audit.md)的分类和条件，不升格接受。130条变化逐项分类：new46 / refinement46 / duplicate0 / conflict8 / supersession30，详见[表](2026-10-15-item-classification.md)与[原文/哈希/目标/ID](2026-10-15-item-classification.json)。8个conflict是旧零场/代表数、分支/错误归因、空行覆盖、WS2趋势/续跑、Berry guard及文献定义等冲突；分类和证据独立。6项为本审支持的限定工程/产物事实；124项保留reported/provisional/open，包含未独立全复算的numerical oracle与科学归因，不把进入账本当验收。

旧3个Berry JSON沿AG-47保持身份冲突，未改变且不重复添加同样记忆。v2 topic/@route仅提示，旧无route输入不改写。所有inputs的当前覆盖为完整merged一份、其余有历史hash映射/明确open；不存在整份partial却标merged。

## 本地产物、版本与只读运行核验

- [artifact核验](2026-10-15-artifact-evidence.json)逐项记录1977个文件检查，全部匹配：648图、96NPZ、288原始图集输入、288raw、38WS2源、210Dojo raw输入+210提交输入、12计时输入、168PR suite输入、17定向文档及2份HSE回执。没有默认遍历聊天或全部历史。
- Dojo70目录均有本地exit_code=0、完成记录、电流及匹配INPUT/KPT/STRU。当前图集72组/648图、96run、分支调整0；旧HfO2包的模板fallback明确保留，不补造远端历史身份。图集/外推是诊断资产，不等于力或响应收敛。
- MoS2四次干净native WALL_SECONDS复算229.40/229.40与193.90/193.44s，ratio1.184489079、耗时减少15.575414%；每例exit0、17端点、input hashes匹配。只支持c546/2MPI1OMP/K18/0–.16fs，不混入旧诊断on布局计时。
- MPI1/2/4旧日志各rank均9tests passed；source明确nrow/ncol=0断言。早期MPI4只空列的错误已保留并由9c8f后继取代。SCC/actual overlap复杂数值回放本审只核原报告/source身份，未独立全重算，total-force/长期/DMR/all-cache仍open。
- private main06e679f、完整子群9c8f7a、fieldgen65d85b和upstream PR8145的11ee6f远端完整ref均本轮匹配；17个40位Git引用均可解析，[对象证据](2026-10-15-git-object-evidence.json)。main和PR checkout clean；完整子群tracked clean（既有data/tmp保留）；HSE staged与补偿Hartree四文件dirty未触碰。运行binary SHA引用原run receipts，本审未live重新hash WSL/远端binary。
- PR8145两份local CPU日志exit0、115项通过，两布局28例INPUT/STRU/KPT共168hash匹配。旧abaf CPU/CUDA/RTD通过与abacuslite初始SCF失败按head保留；本机gh不可用且网页API不可达，[11ee最新head CI未核](2026-10-15-pr8145.json)，不声称全绿。upstream HSE staged candidate与private f617/d92f服务器链不同。
- 按作业lookup后合并只读查询27job，125:22服务关闭，[scheduler回执](2026-10-15-scheduler.json)全部current-unverified，不用历史running/PENDING填今天状态。HSE54115/54117只有作者提交事实与精确dir/参数，本地输入回执未定位，明确pending-author-only。未发起任何科学操作。

## 实际按主题整理

| 目标 | 实际变更和唯一正文 |
|---|---|
| CURRENT / CLAIMS | 刷新版本和下一步，C-095–103区分raw资产/短窗timing/force closure/长窗负结果/有符号响应/WS2/PR/HfO2/HSE |
| RUNS | 316→408行，14列不变；新增92行（远端作业40、其余local/no-scheduler）；更新74条已索引Dojo/HSE/HfO2的产物状态，不改旧source/binary/input identity。逐行目录/用途/参数/receipt和retry-of保留；缺身份写unverified。见[运行组织](2026-10-15-run-organization.json) |
| KNOWLEDGE / docs/learning | [接受态与干净计时](../../learning/accepted-state-force-and-clean-timing.md)、[raw/signed](../../learning/raw-atlas-and-signed-response.md)、[WS2/restart](../../learning/ws2-signed-current-and-restart.md)三个按需正文；existing项目报告/脚本保持原位，索引链接，不复制详细方法 |
| AUDIT_GAPS / IDEAS | AG60/63/67更新为真实后继；AG68–73与I057/058保留共同z振荡/续跑/CI与谱系/SCF/AlAs替换/chi定义。AG49/54/64及旧身份门不关闭 |
| VERSION_LINEAGE / TEST_FAMILIES | c546 app与9c8f test-only、65d与旧guard分开，5新测试族；intermediate待审原文保留分类JSON，不将旧running当当前 |
| 历史与协议 | 被取代两段CURRENT转[既有history目录](../history/2026-10-12-superseded-operational-pointers.md)，不移动原始产物；协议补实际状态/继承限制与独立session覆盖，与v2契约兼容 |

根主题页均dirty/untracked或正在使用，未覆盖；中央索引直接链接其canonical详细产物。未对全库/旧pending作schema迁移，未移动科学raw或删除worktree。AlP/AlAs仅八例先行范围；未批准矩阵保留为proposal，PR/HSE hold/defer不被automation解释成发布许可。

## 队列和清理门

唯一完全覆盖delta：`20261007-011040-dojo-linear-dt005-dt010-and-linbo3-k12-submissio.md`，4条均覆盖：原submission身份/70输出、raw图集改进、AlAs逐原子诊断及适用边界。原文[配置inbox归档](../inbox/20261007-011040-dojo-linear-dt005-dt010-and-linbo3-k12-submissio.md)仅status pending→merged，其余逐byte相等。只有发布/remote SHA与该文件冻结hash再次通过才清外部这份；其他36输入不标merged、不清理。

164marker中152无可读transcript、12可读，[marker清单](2026-10-15-marker-review.json)逐项保留。只定向读取上一轮统一审计会话01a12e1d-97be-7861-99bc-f8b8e80aa1bf：两条用户输入（规则+同一审计请求）和最终结果与已发布436fcbc报告一致，无其他科学工作；[独立会话覆盖与transcript冻结hash](2026-10-15-session-coverage.json)。该marker可在发布后独立重查marker+transcript hash清理，其余163全部保留。未默认扫描其他163聊天。

需要科学判断、旧Berry身份、输入/轨道缺失、复杂numerical oracle未独立核实、未采样矩阵永久缺失、其余session覆盖及SSH/current CI问题继续阻塞对应输入；安全部分记账不意味着可清理整个队列。

## 验证、发布和实际清理

格式/Markdown/TSV/duplicate ID/链接/coverage/hash、lookup检索、archive byte-equivalence和git diff见[验证](2026-10-15-validation.json)。原文附录是来源层，方法正文维护一处。发布使用固定账本分支，不推源码/其他工作区；失败保留外部全部输入。实际commit/push/remote SHA与冻结hash重查和清理结果将在[publication receipt](2026-10-15-publication-receipt.json)记录，随后单独提交回执并再次核远端tip。

## 实际发布与清理结果

内容发布tip `5bfad89cc47ee2836096fae7488f77cbed09f36c` 已通过SSH22推送并与GitHub完整ref匹配；随后清理前201个冻结队列对象hash全部相同，独立审计transcript hash与archive byte-equivalence也通过。只删除上述1份external Dojo delta及1个前审marker；其原文、marker对象/会话覆盖证据已随内容提交。实际剩余 **36个pending输入、163个SessionEnd marker**。未解决项均保留，没有科学数据/作业/源码清理。此回执另提交并再次核远端最终tip；不通过改写科学记录消除冲突。
