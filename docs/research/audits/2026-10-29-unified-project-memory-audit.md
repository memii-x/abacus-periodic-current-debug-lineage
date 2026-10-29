# ABACUS 项目记忆统一审计与整理

冻结于2026-10-29T12:29:06+08:00；固定分支`docs/research-dialogue-ledger-20260805`，初始HEAD `56aa9cb294e7b4c21b36e78b0bd39b87250ff200`。研究路由E03，复用project-memory-schema及既有中央账本，不新建分析问题。原写者research-ledger独占认领已取得；其他主题、root、源码、输入与原分析均未改写。

## 输入与覆盖

- [冻结清单](2026-10-29-input-manifest.json)：69 inputs（66 Markdown、3旧Berry身份JSON）、304 SessionEnd markers；2283 typed正文块。与10/26相比340整文件对象不变；2112正文hash复用旧分类及其既有审计链，未决证据不因hash相等升级。
- [逐条JSON](2026-10-29-item-classification.json)及[可读表](2026-10-29-item-classification.md)：171新增/改写块，new14/refinement83/duplicate0/conflict9/supersession65；每条记录原文、hash、五类、证据处置及主目标。完整科学断言未独立复算的仍为provisional/open。旧3个Berry JSON沿AG-47/50及既有审计链保留，没有批量改写。
- 补偿delta的新段前插造成原条目移位，按正文hash复用而非按行号假定相同。最后标准条目中还含一条非标准`[run/open]`材料启动尾段；已定向读入、纳入AG-86，手工标为new/provisional-open；schema校验拒绝该文件，绝不据标准块数量认定整份完成。
- [marker审查](2026-10-29-marker-review.json)保存304原对象与hash：256 null、38 missing、10现存transcript。只对变化且可读文件取得最多64KiB导航尾部hash，没有宣称全文覆盖；先前审计会话后来还包含续办工作，不能凭旧审计覆盖清理。全部markers保留。

## 核查和实际接受范围

[read-only verifier](2026-10-29-verify.py)与[证据快照](2026-10-29-artifact-evidence.json)：212项文件身份记录/核对，所有有expected hash项匹配。包括AlP collection、Li provenance、当前Note五交付、F3六交付、PYATB输入/脚本、闭环反馈红门七日志。没有重新运行SCF、RT、编译或测试；没有独立全量重拟合AlP/Li张量。

SG15/PBE/TZDP MoS2强场377 raw端点独立复算：峰差−0.1003724718%、RMS0.4314814540%、积分差−0.0544433410%。native时钟与J端点计数一致，无缩放、拟合、平滑或移时。弱场721点也独立复算为峰−6.11517%、RMS9.96521%、积分−1.32889%，旧候选zeta日志确认DZP。当前英文及双语正文和相关六文件hash确认示例替换已应用，超越旧“已发送消息”状态；不扩展为材料普遍精度。

AlP六条完整平台的源hash与已有summary、Li18签名轨迹provenance一致；C-111只接受可追溯的派生产物存在及条件估计，保留两步长/三幅值/正号场和模型截断限制。PYATB同矩阵10/40eV差异与Note产物存在已核；更高频率上限和旧原参照身份仍open。文献、新颖性、科学结论沿原任务的条件报告保留，本审未重新联网全文核文献。

[scheduler](2026-10-29-scheduler.json)：6项125只读查询均因SSH连接关闭unverified；没有更新为当前completed/running。235 PBS仅引用历史回执，未用Slurm工具误查。工具首次误用不支持的`--output`后改为stdout保存，失败调用不作为状态证据。

[GitHub完整ref](2026-10-29-remote-refs.txt)经现有HTTPS访问：main `06e679f01ca1727939663c2da08d580c960c60b4`，对应checkout clean；compensation develop远端`9f6ea6828f96c7c5f900c093ca53cdfc829eeba4`。本地clean `bc76f80644fc8c6d7086f1cd988e1d6ba59dac1d`领先远端，不推广为正式版本。SSH443尝试publickey拒绝，HTTPS可用，无须改Git配置。

## 同次立即整理的实际变化

- CURRENT旧入口转入[历史快照](../history/CURRENT-before-2026-10-29.md)，修正快照相对链接；当前仅保留一处各主题进展。R04不再停留在97fd未接线，R07不再默认InSe优先；旧科学门和负结果仍可追溯。
- CLAIMS新增C-110严格J/P/交付与C-111匹配分析边界；C-109原文保留为历史采用。AG-86–89集中承接补偿失稳、PYATB截断、TZDP短窗、F2/会话缺口；IDEAS只更新I-062受影响行。
- KNOWLEDGE与[单一方法导航](../../learning/matched-response-and-causal-history-boundaries.md)链接原有脚本/报告，不复制分析原始值或另开研究目录；VERSION_LINEAGE与TEST_FAMILIES同步实际阶段。补偿失败r1/r2/r3、模型红门、adaptive候选不混为科学接受。
- RUNS保留原14列及433行逐字段原样，新增10条匹配SCF/PYATB回执记录，突出purpose/parameters/run directory；729059→60→61重试关系保留，状态明确recorded-unassessed/current-unverified。其他运行事件完整条件仍在逐条覆盖及原回执，未猜缺失身份。
- 中央PROJECT_MEMORY_PROTOCOL同步当前续办去重、旧task-card/日常index build与非标准尾段的兼容边界。root及studies旧规范有其他任务diff/认领，原位保留，现行根规则已覆盖；不借统一审计覆盖他人文件。

## 验证、清理候选与未决项

[schema检查](2026-10-29-schema-validation.json)：65/66通过，补偿文件unknown kind run/open为明确待原写者修正项；不批量重写原文。RUNS字段/旧行、ID、Markdown/本地链接、archive body、检索、workflow、冻结hash和git diff检查见[validation](2026-10-29-validation.json)。检索入口保留旧51895、causal-history和InSe关键词，不以格式检查宣称跨聊天复用或科学通过。

仅`20261026-155914-mos2-pbe-sg15-tzdp-stronger-field-strict-closure.md`两条完整覆盖并原文body归档inbox/status merged；第二条交付完成由独立正文及hash支持。其他68输入及全部304 markers保留。冻结后任何漂移一律取消对应cleanup。发布前不删除外部对象；实际commit、远端完整SHA与清理动作由[publication receipt](2026-10-29-publication-receipt.json)记录。

主要缺口：补偿跨步稳定与未发布后继、PYATB上限/原参照身份、AlAs全轨迹分析与采样接缝影响、旧Berry/FD/HSE/WS2等原有科学门、会话覆盖不足。无新依赖的旧open不重复扩写；本审不提交、重提、重跑、取消科学作业，不改watchdog或其他自动化。

## 冻结后的并发追加

AlAs F2 handoff delta在审计中由原任务追加。冻结两条的正文hash前缀保持相同，后续条目不纳入本轮冻结覆盖；原文件完整保留，不从本次旧快照推断原负责人没有继续工作。它不影响唯一PBE清理候选。

## 实际发布与清理

内容commit `02a963b81c5111734d50c7f9cca048ccd15ab338`已推送并独立核对GitHub完整SHA一致。212产物hash再核无漂移、唯一候选冻结hash和已发布归档body一致后，仅删除该外部PBE delta；没有删除marker。当前外部队列68输入、304markers。未覆盖科学门、非标准尾段和并发追加均保留。最终回执commit承载此发布事实，完整分支tip由ls-remote核对。
