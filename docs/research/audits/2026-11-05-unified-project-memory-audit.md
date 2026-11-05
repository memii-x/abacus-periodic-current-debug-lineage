# 跨任务审计与受影响主题整理

冻结于2026-11-05 12:07:37 +08:00；账本基线f73c6619ecd289260459d87971e7708d7e97eead，分支docs/research-dialogue-ledger-20260805。已读取根/账本规则、checkpoint skill、merge-protocol和delta-schema，独占research-ledger认领，初始账本clean。未改其他写者源码、分析或原始结果。

## 输入与逐条覆盖

- [冻结清单](2026-11-05-input-manifest.json)：74份pending、349个SessionEnd marker；路径由pending_root/name及audit_queue_root/marker_file确定，完整hash和ID保留。pending/audit-queue已由skill脚本列出。
- audit-diff以11/02为基线，395个文件对象未变。按正文hash复用既有分类链，7份变化Markdown中140条变化正文逐条审阅：new15、refinement71、duplicate0、conflict19、supersession35。见[完整原文及分类](2026-11-05-item-classification.json)与[可读表](2026-11-05-item-classification.md)。另显式审阅1条字面量反引号n前缀遮住的三轮观察授权；它包含于原条目5，不因parser未识别忽略。
- 分类与证据支持分开；历史中间状态、所有未独立验证的测试/文献/旧调度事实仍provisional。对应关系和原文保存在分类表，不通过简短摘要宣称整份已接受。
- [marker逐项处置](2026-11-05-marker-review.json)：301无transcript路径、39所指文件当前不可读、9可读；可读不代表完整会话覆盖。未默认扫描历史聊天，所有marker保留。缺失路径解除者为对应会话归档/提供者，不凭delta合并清marker。

## 核验及实际整理

[102项选定产物/引用hash核对](2026-11-05-artifact-evidence.json)无缺失选定文件、无hash不匹配，包括HSE旧配对37份raw。嵌入的WSL build flags路径未在Windows逐个解析，未冒称44flags再次核实；aa13 frozen binary另在WSL重哈为f0ec885fe891e1ecafb774892c8a6c4a7e8562934b59e8230918e21e7acf6acf。没有重跑原分析writer、ABACUS或编译。

| 主题 | 实际整理及主目标 | 验收边界/下一触发 |
|---|---|---|
| HSE/RI | AG-83关闭旧54626缺配对状态，54628/B54627已交付；54637结构优化被用户撤回；RUNS保留重试1/1及各版本 | 共同J−dP/dt残差、EXX力和新进程restart8280不关闭；731199新超时未交付 |
| PT补偿 | CURRENT从65b旧暂停快照更新到用户恢复后aa13短窗结果及再次暂停；AG-86集中新负结果，VERSION保留修复链 | MoS2 1.12fs不是全材料验收；Si.68fs后Hermitian拒绝、闭环预测与成本仍open，不唤醒暂停任务 |
| BTO | AG-90区分保持阶跃谱交付与有限脉冲未完成；更新无场dark偏好、first-order和母态派生view入口 | 原始电流保留，14³尾窗不证明k收敛，scheduler完成不证明20fs谱或restart接点通过 |
| Spin/SOC | AG-91链接原自旋及SOC分析，源码/短Si边界分开 | nspin2交换缺陷不外推nspin4，SOC短控不证明绝对电流完整 |
| Note/选题 | KNOWLEDGE链接选用图B及benchmark限定；I-062集中A/B/TPA当前选择与原全文综合稿 | 不重写Note/图、不独立宣称全文新颖性通过 |
| 方法与规则 | PROJECT_MEMORY_PROTOCOL同步两队列、三轮专项和不主动加服务器时限；方法正文指向原研究入口 | 不全库迁移，不批改历史pending，不复制原脚本 |

CURRENT原文保存到[既有history位置](../history/CURRENT-before-2026-11-05.md)。其他旧ID与历史叙述原位保留，新“现行覆盖”明确取代旧进展。没有搬动原始数据或他人分析，因此无不安全路径迁移。CLAIMS旧科学数值未重写；本轮范围及限制由相应AG和方法入口引用。

RUNS保持14列，原459行逐字段不变，增加34条回执支持记录（含同job不同variant），共493行；[覆盖](2026-11-05-run-coverage.json)。本地PT完整运行身份仍引用原frontier/每例回执，不从混合历史文本猜造新的调度号。

## 阻塞复核与原负责人续办

只读[Slurm](2026-11-05-scheduler.json)：54628/37、54631–36、54695、54697/98/54717调度完成；54696取消；54699/54718运行；54719–21排队。无应用日志的完成项仍unverified。125/235本轮可直连，无需VPN重连。GitHub SSH22成功，443 publickey拒绝，使用22并设置有界连接/保活，不修改永久remote。

235 PBS731199已被清出qstat，但[job.err](2026-11-05-pbs-terminal.txt)明确walltime86445超过86400；application.out止于电子125/GV2，缺application-exit.txt，binary13f834d77e8e9590dffd3a718c9f857a1b15483be53899ea83d5b3a949f355c9绑定96a1。已核原负责人01a1392d当前在处理PR冲突，向其发送新超时证据、影响、输出/时限/重试门的具体下一步；未重复派发已闭环54628旧问题。接办本身不算交付；下一触发为原负责人的截断产物核验及明确重试上限/方案，若授权不足由用户决定。

用户本轮明确纠正服务器时限。搜索当前根AGENTS与相关入口未找到显式禁止walltime条款，故在root-entrypoints独占认领下仅插入一条：不主动加--time/walltime，站点强制或用户指定例外，核默认限制；工程预计≤24h不等于服务器调度时限。保存原文件hash与字节回退等价断言，其他100行既有改动不动。证据在项目tmp/writer-claims/history/root-entrypoints-abacus-audit-20261105-walltime/。未擅改既有科学脚本或重提。

## 三轮专项：第1/3轮

最多三个实例：资源预留结束释放、真实WSL独立运行、731199时限截断。唯一紧凑对照表在自动化memory.md。

1. 原ff0f7b06六核预留已不在表；同负责人新82bd/f721共4核仍在且无对应worker，是同类收尾遗漏再次出现。核最新turn interrupted后发送新证据；原负责人保持用户暂停，核实退出后释放。资源表实查0，原入口已写candidate普通路径exit1/HSE二进制缺失及未验接缝；不以run.exit0掩盖缺产物。资源闭环已确认，但防复发效果未验证。
2. 实际aa13 MoS2 r7：独立监督/WSL进程创建身份、outside-job回执、原生run.exit0及完整1.12fs结果相符，资源不在表。作为真实运行实例支持该启动流程；不将OS夹具当独立科学实例。
3. 731199主动24h时限导致截断；本轮用户纠正1次，根规则已修、原负责人收到具体事实。改后新提交实例尚无，效果未验证。无泛化趋势结论。

本轮可评价样本3，首次落实1（WSL），另1经本轮负责人补救落实（资源），1仍待处理（超时）；同类重复遗漏1（预留释放），需用户纠正/催办1。专项推进1/3，第二轮用新真实实例验证，不能重复读取这三例充数。

## 发布与清理门

本轮安全部分已整理，7份变化输入仍混合未独立验证内容或当前open项，未将整份标merged；所有349个marker缺独立完整覆盖。因此不归档为merged、不清任何冻结队列对象。新并发追加及本审自己的规则delta留下一轮，不借冻结前缀覆盖整份。

验证包括分类完整性、Markdown本轮链接/围栏、TSV14列/旧行不变/唯一run_key、ID与diff、workflow validate、检索入口和冻结漂移。固定账本分支提交推送后核完整SHA；结果见validation/publication回执。审计没有submit/resubmit/rerun/cancel科学作业，没有恢复暂停任务。

发布核对：内容提交`ace1086459ca6b085dc33b0f20d54bc8ad5f9957`已通过SSH22推送且远端完整SHA一致。默认origin push使用HTTPS超时后改显式SSH URL成功，永久配置未动。后续重复235日志捕获35秒超时，不推翻先前成功只读事实；转录范围见[应用观察](2026-11-05-pbs-application.json)。[发布回执](2026-11-05-publication-receipt.json)记录零清理。
