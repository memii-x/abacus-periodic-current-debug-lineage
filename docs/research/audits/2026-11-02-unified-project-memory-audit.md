# 跨任务项目记忆审计与受影响主题整理

## 范围与冻结

冻结时间2026-11-02T13:06:21+08:00，基线为固定账本分支`docs/research-dialogue-ledger-20260805`、HEAD `a6e2d1d94188560b6f6b3c158e42e5a0568bf666`。按根配置include定位本仓库，读取现行skill、merge-protocol及delta-schema；通过共享`research-ledger`认领取得写范围，初始账本clean。根/源码/活跃主题的其他写者改动未覆盖。

- [输入清单](2026-11-02-input-manifest.json)：73份pending（70 Markdown/2515个typed正文、3 Berry JSON）与335个SessionEnd marker，路径/完整SHA/marker ID全部冻结。
- skill脚本`pending`和`audit-queue`均非空；`audit-diff`对比[10/29清单](2026-10-29-input-manifest.json)，358个文件对象未变。2280个未变正文沿既有分类链引用，不因hash相等推断接受或可清理。
- 10份Markdown有235个新/变化正文。补偿delta作者已规范化非标准kind，旧hash变化按实际正文复核；本审不改写外部输入。上轮已清理PBE delta通过原inbox/出版回执恢复身份，不当作本次未处理丢失。
- [逐条JSON](2026-11-02-item-classification.json)保留235条原文、正文hash、分类、证据处置、主目标路径/ID及条件；[可读分类表](2026-11-02-item-classification.md)。new14/refinement85/duplicate0/conflict18/supersession118。分类不等于证据支持，未完整独立核实的历史测试、文献、拟合和实时状态明确provisional/open。

## 核验与阻塞复核

[169项产物身份/日志/源码blob核验及复算](2026-11-02-artifact-evidence.json)无预期hash不匹配，无缺失选定产物。身份核验不替代完整物理验证；未执行ABACUS、编译、工程测试或原分析writer。

| 受影响内容 | 实际核验及本次处置 | 仍缺什么 / 解除者 |
|---|---|---|
| AlAs六轨迹与周期力 | collection及series/summary、ASR三材料源身份核对；8组给定频率最小二乘常数/方差/周期独立复算差0。C-112保留有符号χ²、raw力及Note采用的逐阶ASR。 | 频率来自全窗，平移窗不是交叉验证；双步长h²/零场/四符号仍由科学负责人验，不补猜。 |
| 补偿/PT | 当前65b03 clean只读复核；General实际producer原native/MPI日志、42源blob及相关阶段回执核对；22/24阶数分辨、Strict拒绝和旧材料增长负结果保留。 | 用户10/31暂停有效，不恢复。最终源码发布/同SHA完整构建、真实False/True caller、Nonlocal/KS材料门由原负责窗口在恢复授权后处理。 |
| BTO网格/子群 | 8³full/12³full/12³subgroup和13³完整1501行快照，连续步号、INPUT/STRU/KPT、runtime binary记录及程序收尾核对，8.4–10fs统计复算一致。C-113限定同网格实现一致性和网格敏感性。 | 13³残余变号，尚无最终k收敛；14³最新本审只核程序完成，完整平台/尾窗及谱网格决定由原负责人沿PLAN和原脚本完成。 |
| BTO/MoS2谱 | 读取共同4fs结果与原BTO报告；保留不同剩余窗、half-probe、原dark与paired response的区别。BTO probe/half日志SIGTERM与shell exit0分开。 | 旧BTO完整谱窗/zero_probe、k收敛未验；不把有限分辨率下小差异称普遍无效应或直接电子机制。 |
| HSE RI A/B | 私有source/build回执、本审远端clean完整HEAD、INPUT/STRU/KPT/binary hash核对；A54626构建后check-input Bus error，scheduler FAILED7:0；B54627正常收尾。 | 缺A有效同窗轨迹和完整配对产物比较，不能认证B改善或总力。原负责人排障；本审明确不重提。 |
| main集成 | main06e、候选cf44远端完整ref匹配，main固定checkout clean；读取既有构建/工程/PR回执。 | Draft PR4云matrix曾因账户支付/额度未启动；未独立重查最新GitHub CI，不把旧云失败当编译失败，也不自动改账户或合并main。 |
| 本机资源/网络 | 轻量复算设OMP/BLAS/MKL=1，不受他人科学CPU预留满阻塞，未清资源登记。125首次no_saved_server后检查仅panabit-service运行，Hidden启动已确认mobile_client，ensure证实连接/SSH恢复并继续查询。 | 已解除本轮125连接阻塞，无凭据/验证码需求。未改线路/未知网络、未盲目断连。235当前PBS状态未本审查询，保留unverified。 |

只读[scheduler](2026-11-02-scheduler.json)、[应用终态](2026-11-02-remote-terminal.txt)、[远端输入/二进制](2026-11-02-remote-identities.txt)、[远端源码HEAD/clean](2026-11-02-remote-source-identity.txt)各自分开。首次远端`git -C`因旧Git不支持而未取得HEAD，错误原文保留；随后改`cd source`的只读查询成功。没有从scheduler COMPLETED推断科学接受。终态TXT仅去行尾空格以通过diff检查，未处理原捕获文本见[原捕获JSON](2026-11-02-remote-terminal-capture.json)。

GitHub HTTPS连接失败，SSH22成功且443 publickey拒绝，见[连通性记录](2026-11-02-github-connectivity.json)；出版使用已验证SSH22，不修改永久remote或凭据。接受版Gu/Tangney本地PDF只核原hash，不重新裁决全文新颖性、VoR或SI。

## 实际整理与目标覆盖

| 主归属 | 实际修改 | 保留边界 |
|---|---|---|
| CURRENT | 原文存[既有history位置](../history/CURRENT-before-2026-11-02.md)，替换旧bc76/F2未分析/125不可达等当前描述，导航本次结果。 | 不重复添加日期状态总汇，未改变其他研究方向结论。 |
| CLAIMS | C-112接AlAs交付和Note ASR采用；C-113接BTO匹配电流/网格快照。 | 旧C-111/旧无ASR原始表保留；科学收敛与表示规则分开。 |
| AUDIT_GAPS | 更新AG-83、AG-86、AG-89；AG-90集中偏置谱/网格缺项。 | Strict负门、用户暂停、F1根因、旧Berry/FD/HSE/WS2/PYATB门不自动关闭。 |
| IDEAS | I-062从“无运行预研”更新为已有固定离子pilot及仍open机制。 | 固定光子能与carrier+energy匹配不同；模式力不是电子通道的直接证明。 |
| RUNS | [16条新增回执行](2026-11-02-run-coverage.json)，459行×14列；旧443行逐字段不变。作业号/目的/参数/目录和receipt明确，729738→729739、729748→730025保留。 | 未无证补齐其他array/旧PBS作业身份，它们逐条原文仍在分类表；新行的历史报告状态不当当前调度事实。 |
| KNOWLEDGE / learning | 新[紧凑方法导航](../../learning/bias-probe-and-coefficient-boundaries.md)，链接原AlAs/BTO脚本、ASR记录和research-ops。 | 结果正文继续只在原分析维护，不建立新分析目录，不移动他人文件。 |
| VERSION_LINEAGE / TEST_FAMILIES | 更新65b暂停与旧binary分离、cf44候选、HSE A/B；补三类测试门。 | 不发布源码、不删除分支、不重写科学history。 |
| 旧记忆规范 | PROJECT_MEMORY_PROTOCOL补现行轻量后处理、后台恢复、日常/无人值守区别及01:00–10:00窗口。 | 本审科学作业禁令优先；根/用户skill正文已符合契约，未为整齐批改其他旧文。 |

受保护或正在他处维护的主题README未覆盖；通过中央入口指向其实际产物。没有安全必要的文件迁移，故不移动原数据/脚本/主题文档。旧关键词、ID和原路径保留可查；检索检查见[retrieval](2026-11-02-retrieval.json)。

## SessionEnd与清理门

[335条marker逐项清单](2026-11-02-marker-review.json)：null286、missing31、可读9、另有压缩可读9。只按marker路径检查存在性，不扫描全部历史。null/missing与其余未完整覆盖会话仍open；压缩文件存在也不等于审计完成。

仅10/29审计自己的会话`01a185ea-b217-78a3-831b-d84745d1b1e5`定向解析全文件：单一own-session身份、两项用户输入（规则环境+审计任务）、一个完整task_complete，出版报告/回执/最终SHA相符；transcript SHA和完整marker对象保留在本轮清单。关联科学delta不作为其他会话清理理由。

只归档一份完整覆盖的周期力诊断delta `20261029-174444-alas-periodic-force-diagnostic-and-estimator-sen.md`至[配置inbox](../inbox/20261029-174444-alas-periodic-force-diagnostic-and-estimator-sen.md)，除status外原文不变，body逐字节相等；它仅接受有条件描述性复算，不升级科学系数。本轮其他混合输入只合并安全部分，不标整份merged。

提交、推送和完整远端SHA核对通过后，才再次比较候选外部delta、marker、独立transcript与支撑产物hash并清理这两个对象；实际结果见[出版/清理回执](2026-11-02-publication-receipt.json)。[漂移复核](2026-11-02-drift-review.json)：BTO delta在审计中追加，冻结33条前缀hash不变，后继追加排除本轮、整份保留；其他并发新输入及任何未解决对象同样保留。

## 验证与出版

[验证结果](2026-11-02-validation.json)涵盖235条完整变化覆盖、70份delta schema、459×14 RUNS及旧行不变、inbox/claim/idea/gap唯一ID、Markdown表/链接/围栏、原文归档、冻结hash和git diff。继承的历史表格管道差异只允许旧行原样保留。独立marker核验与投稿/运行状态分离。

仅固定账本分支提交和推送；最终本地/远端完整SHA及清理数量以[回执](2026-11-02-publication-receipt.json)为准。无scientific submit/resubmit/rerun/cancel，无源码修改、构建、科学测试重跑、消息派发、自动化新增或唤醒全部历史任务。

完成清理：内容提交`69ef2770dce6d00db636840201b8726b7a6c80d5`已先发布并核对；候选delta/marker/transcript及169项产物hash通过后，清理1份delta和1个独立覆盖marker。剩余72份pending、334个冻结marker另加1个本轮冻结后新marker（实际队列335），全部保留；BTO追加仍排除本轮。最终回执提交继续沿同分支发布，最终tip在自动化记忆与交付中记录。
