# 2026-10-01 项目记忆统一审计与整理

范围：根 .project-memory.yaml 指向的固定账本 work/research-ledger；branch docs/research-dialogue-ledger-20260805。仅按主题、ID、已有证据链接审阅；未扫描全部聊天/历史。未提交、重提、重跑、取消或修改科学作业。

## 冻结输入与差异

冻结时间 2026-10-01 03:32:16 +08。pending root 为 E:\CodexData\project-memory-state\pending\abacus-periodic-current-debug，audit root 为 E:\CodexData\project-memory-state\audit。完整路径、SHA-256、delta逐条哈希、marker ID/hash 均在[冻结清单](2026-10-01-input-manifest.json)中（manifest SHA-256 EF7EAD9C06C9C70080D375E1DC454C24E44BC0087E9ABE019C4287314E39A540）。冻结队列为33个pending输入：30份Markdown delta（564条）和3份Berry身份JSON；SessionEnd queue为47个pending-review marker。

相对 9/29 retrieval manifest，本次发现5份delta文件变化，共38条新增/变化的typed bullet：9/26的PBEsol Dojo delta仅第10–17条变化，第1–9条沿用[9/28逐条分类](2026-09-28-item-classification.md)；另有4份新delta。五份文件及冻结SHA：

| 文件 | 条数 | 冻结 SHA-256 |
|---|---:|---|
| 20260926-134954-pbesol-dojo-field-zero-plot-paused-after-staging.md | 17（新增/变化8） | 7bb62d4068adb4b1e88a8de47124ac4363a84beb94cd0a61537b0106ffbe3671 |
| 20260929-120819-systematic-rt-group-meeting-briefing-20260929.md | 1 | 9fdb1cfef46a74dd50389b9a5e296ab380328138f09e80736b69441ef4df07af |
| 20260929-131506-rt-analysis-plot-styles-and-response-extraction-.md | 1 | 38f1a0f2e688775a57d4b2cb8b6856f19b393cc202f1069476e2f111485ba71f |
| 20260929-132432-dojo-atlas-response-extraction-preview.md | 27 | cc973cb7f5839b134f51a60016e30c7d23f2d67d28c10b434a054bd77035ce03 |
| 20260929-133305-linbo3-even-response-e2-e4-exploratory-ramp-fit.md | 1 | b8de623017f4311374cf1b7719c124198f232f2add3f74eec5b6d972cb873626 |

未变化的Berry身份JSON为 berry-precision-order2-ao-reference-source-identity-20260918.json（59a05de0389880b3ed41c64907ac5297098c2f642906608c43fe1f2133eb7fe3）、berry-precision-order2-source-identity-20260918.json（96f698bf6e83ca028dccd20354279cf1d9e6f0aaa0f74a4071ab24a2d9187385）和 berry-precision-stable-phase-source-identity-20260918.json（7871be96e6bc30279cd25bd91d9377f6e9abe102ce5883d030275bc1e76dd0d9）；其中旧source/binary lineage、inventory/hash冲突未解。其余25份Markdown delta未变，按旧审计链复用分类，不批量重读或改写。历史计数存在一项账本缺口：2026-09-29-input-manifest.json记录29份输入共527条，而同日retrieval manifest对同一29份文件记录526条；本轮用含逐条hash的retrieval manifest作变更基线，未猜测或回写历史计数。

marker有1项变化和1项新增：01a0e648-54f8-7ba3-a90e-38dafb95e851 marker SHA-256 69c7c723e682cbdf4232b9478681b317a8737f21d14ebdce758dbe33dc856f44，现有transcript路径 E:\CodexData\.codex\sessions\2026\09\28\rollout-2026-09-28T19-12-36-01a0e648-54f8-7ba3-a90e-38dafb95e851_01a0e7b7-7c75-7370-bfc7-177c7f7d02fd.jsonl、SHA-256 9a687677e4ab2754294797dbc53c9faef675f71ca01e5a72cfd76daf4ffc9d84；01a0ecee-303c-7d53-9751-14ffc360c13d marker SHA-256 fdac16f866cb70196449ee349295427da41daf9a29c50627d5e6645d18bc0f0e且无transcript。marker 01a0c837-5a57-7823-901d-d453fdfb587f未变（SHA-256 040768e2f14e08bab51f0eac54d768387017d622cac288c3e13a100b7ec4fbfc）且有transcript。读取相关delta和会话元数据不等于覆盖整个session，因此三个marker及其余44个均保留。

## 分类和证据

五份文件共47条当前记录：new=20、refinement=17、duplicate=0、conflict=1、supersession=9。其中38条本轮新/变化正文分类为new=13、refinement=15、duplicate=0、conflict=1、supersession=9。证据支持级别逐条见[分类表](2026-10-01-item-classification.md)；分类是相对账本的关系，不代表科学接受。既有输入的未决冲突继续保留。

证据边界：

- 只读Slurm批查 host 125 的时间为2026-10-01 03:37 CST：53756–53758 COMPLETED 0:0；53763 FAILED 127:0；53764 COMPLETED 0:0。监测器没有读取53763/53764的ABACUS日志或输出。
- LiNbO₃ 53756/53757/53758 的本地 RUN_IDENTITY.txt、INPUT SHA、binary SHA 3f9469c9d51d3edfc9e50188d174195d1a1a302119e5c654c874ab37ce2543a0、source commit 7692afe4c286608b0fac9bf01ea40f9a9dbb859e、ABACUS_RUN_EXIT=0、raw输出hash、436个current样本、88个force帧和三份 running_md.log 的 BERRY_LINK_ORDER active=2 均匹配。可以更新运行完成与order-2激活，不据此认证算法精度。
- LiNbO₃单幅值 +/-0.1 V/Å的J/P/F奇偶投影以及E²/E⁴ ramp拟合有本地脚本和输出。拟合窗口敏感；平台设计矩阵条件数379，10–99%残差lag-1相关0.999。只接受为计算结果的provisional记录，不称静态susceptibility或实验修正。
- AlAs 53705–53707 MD_dump 的逐文件SHA与 9/30 collection manifest一致；新增六帧力值限于20.7–21.2 fs上升沿。没有匹配zero/sign/platform。53763失败原因未知；53764仍未读取输出。
- 安装版 abacus-rt-analysis 的 forces-and-response.md、batch_atlas.py 和 response_diagnostics.py 本地文件已核对；reference SHA-256分别为 2f1a4347aee3d8078929e130485f6fae4fa637f4d28009786ca18c9fb6b03f2b、7996d27015e9f3213b23dc09847726dbe053fd97ebb08d77b1bd104c07c64c21、46789581a191305fdca20f9a0999095aab250c1758d8799a6b56824aae868b0b。它规定颜色、线宽和数组估计报告约定；通用图集仍无tensor-fit集成或运行时基准。
- JCP 158, 064707 (2023) 的作者/机构存档[论文PDF](https://pure.unamur.be/ws/portalfiles/portal/75391416/J._Chem._Phys._158_064707_2023_.pdf) Table II报告PBEsol、1064 nm LiNbO₃ SHG的χ(2) = −67.0 pm/V（χ(2)=2d）。它是上下文参照，不与当前单幅值RT ramp构成matched benchmark。PRL表I定义差异、HfO₂有限差分设置和部分资源头信息仍按分类表标为open。

## 已应用整理

| 位置 | 实际变更 |
|---|---|
| [CURRENT](../CURRENT.md) | 更新至10/1；补LiNbO₃运行结果、AlAs/AlP零场边界和只读下一步。 |
| [CLAIMS C-082–086](../CLAIMS.md) | 新增LiNbO₃运行/奇偶输出、AlAs短窗力筛选、E²/E⁴ ramp provisional fit、Dojo field-zero图集与HfO₂图集记录，均保留限制。 |
| [RUNS.tsv](../RUNS.tsv) | 更新53756–53758为exit0/active order-2/output核实；53763为FAILED 127:0但原因未核；53764为COMPLETED 0:0但输出未核。保留14列、已存在身份hash和运行目录。 |
| [AUDIT_GAPS](../AUDIT_GAPS.md)、[TEST_FAMILIES](../TEST_FAMILIES.md)、[VERSION_LINEAGE](../VERSION_LINEAGE.md) | 更正scheduler/runtime叙述；新增LiNbO₃系数病态和历史PBE/SG15无同家族零场缺口；不改变科学接受级别。 |
| [KNOWLEDGE](../KNOWLEDGE.md) | 合并数组响应提取和案例适配器边界；记录gdir仅为provenance、计算家族不可混比。 |
| 项目主题页 | 更新systematic-rt-validation当前入口、rt-analysis-skill提取约定，并在9/29组会页标出旧状态快照。 |
| 规范 | PROJECT_MEMORY_PROTOCOL.md和studies/project-memory-schema/README.md已符合现行merge-protocol/delta-schema：v2路由是提示、兼容旧版、逐条分开分类与证据、同次审计并整理、发布/哈希后再清理；无需改写旧规范或历史delta。 |

9/29组会提纲已由完整分析页取代为历史入口；各材料原始矩阵、图和报告保持原位置。未搬移、覆盖或删除研究产物。五材料PBEsol/Dojo图集是13对、117个J/P/F复合图；其306项分量估计是案例窗口/估计器下的描述值，不是独立误差条或普适tensor拟合。

## 未决项、归档及marker边界

- 五材料图集delta整体保留pending：off-diagonal Born统计与“简化显示”之间的解释冲突未转成物理可忽略结论；Hf/O资源头信息本次SSH核验失败；HfO₂有限差分没有完整设置/RT原子映射；PRL定义不匹配；LiNbO₃系数分离、AlAs力控制均未闭合。相关内容已按provisional/open定位，但不足以将混合delta整份标为merged。
- 其余旧pending delta、3份Berry身份JSON和47个SessionEnd marker均不清理。01a0e648 transcript虽可读但未独立证明整会话覆盖，01a0ecee transcript缺失；早期marker状态沿用既有审计，不因delta处理而清除。
- 完全覆盖的四份delta（9/26 PBEsol Dojo、9/29 meeting handoff、plot-style note、LiNbO₃ E²/E⁴ fit）已逐份归档至 docs/research/inbox/，归档件标记 merged、正文与外部原文一致。固定账本首个内容提交推送并核对远端完整SHA后，audit-diff显示冻结队列80项全不变、无新增/缺失；再次核对四个外部文件SHA均匹配冻结值后删除了这四个外部pending文件。最终剩26份Markdown delta和3份Berry身份JSON；47个SessionEnd marker全部保留。四份delta不包含其source session marker的独立完整覆盖授权。
- 历史manifest 527/526条计数差、scheduler未读日志和Berry身份冲突均留在本报告/对应open项，不猜测补齐。

## 检查与发布

检查结果：本轮全部30份pending Markdown delta及4份拟归档副本均通过skill结构校验（34/34）；RUNS.tsv为180条数据行、14列、无重复run_key；CLAIMS/IDEAS/TEST_FAMILIES为86/51/45个唯一ID；逐条分类表47行、列分隔一致；本轮涉及的15份Markdown页内/相对链接均可解析；三份项目主题页无新增行尾空格。git diff --check无空白错误，Git仅提示7个既有CRLF文件在下次写入时会做LF→CRLF转换。未添加或运行科学测试。

固定账本branch docs/research-dialogue-ledger-20260805 的内容提交 63ced9da711a48c3f23c96db88453763ed5cf8df 已推送至 origin HTTPS；首次推送后的 git ls-remote 返回相同完整SHA。删除外部pending前，冻结清单复核为80项unchanged、changes=[]、absent_from_pending=[]，四个待清理delta逐文件hash与冻结值一致。随后只删除这四份已覆盖且已发布delta；没有清理marker或其余输入。清理回执已随report commit b56ba908b12a43b14ee08113f94ab2cbea486f10发布，推送后git ls-remote也返回相同完整SHA。

项目根工作树另有既存用户改动；本轮只改所列主题入口，不将项目根改动并入固定账本提交。
