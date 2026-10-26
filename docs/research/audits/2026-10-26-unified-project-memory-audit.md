# ABACUS项目记忆统一审计与整理

冻结：2026-10-26T13:49:40+08:00；固定账本分支`docs/research-dialogue-ledger-20260805`，初始HEAD`891029ed604df8e2323250376cbcba151a3dfdfe`。基线10/19，按checkpoint-project-memory的merge-protocol/delta-schema先审计、立即整理受影响主题。

## 输入与逐条覆盖

- [冻结输入清单](2026-10-26-input-manifest.json)：65 pending输入=62Markdown/2114正文+3旧Berry身份JSON；287 markers。258对象整文件hash不变，1565条正文按hash映射复用；变化24个Markdown/549条。元数据和旧open依赖没有因hash不变而提升。
- [逐条分类JSON](2026-10-26-item-classification.json) / [可读表](2026-10-26-item-classification.md)：{'refinement': 257, 'conflict': 5, 'supersession': 96, 'duplicate': 7, 'new': 184}。每条有原文hash、分类理由、证据处置、主题和实际目标；未独立证实的原文按provisional/open明确覆盖，不表示接受整段科学断言。
- [marker审查](2026-10-26-marker-review.json)：70新增/变化；全部287按路径/ID/hash/可读性冻结，transcript {'missing': 33, 'exists': 12, 'null': 242}。本审未全扫聊天；12个现存transcript中11个属本轮变化，仅读各最多1MiB尾部并保存tail hash/末条final摘录；不扫描全会话，其中10/15审计自身marker随后定向完整核对，其余marker保留。
- 3个旧Berry JSON沿原身份冲突AG-47/50保留；不批量改写历史输入。全文事件与重试关系归[主题运行事件](../history/rt-response-run-events-20261026.md)，未验证事件不作当前状态。

## 核对与接受范围

[本地证据](2026-10-26-artifact-evidence.json)含210文件hash检查，全部匹配；Dojo196原始文件、七material execution/十四branch/cleanup、10F+10P计数、ASR/epsilon代数核对通过。未全量重跑张量估计，不宣称half-path=实测平台、两点=阶数或FD/PYATB同设置。

51895 raw615点独立复算峰差+0.03398949%、积分+0.01787033%、RMS0.03523759%；728467 raw721点为−3.08783459%、−5.11969629%、4.38007149%。源hash及原生时钟核对；不绘图覆盖、无拟合/缩放/平滑。材料ZIP63entries/CRC/62checksums通过；force交付18原子仅AlP/LiNbO3实际dt.01，无AlAs或外推值。

[只读scheduler](2026-10-26-scheduler.json)14项：10 COMPLETED0:0但无本轮远端终态日志，2 COMPLETING、2 RUNNING。当前查询不冒认应用完成/科学验收。235 PBS未用Slurm工具查询；旧PBS状态只按原有本地回执/输出解释。无提交、重提、重跑、取消、source改动、编译或测试重跑。

[GitHub完整ref](2026-10-26-remote-refs.txt)：main/BEC/native continuation/Li sweep/covariance/recovery/固定账本均核对；本地compensation97fd74c无远端该ref，不标正式。别的root/source dirty改动与活跃HSE/Li/补偿认领均未改。

## 立即整理的实际变更

- CURRENT用主题现状/下一步替换旧10/19累计段；旧完整入口保存history/CURRENT-before-2026-10-26.md，仍可追溯。
- CLAIMS C-104只缩定旧时点范围，增加C-107严格闭合、C-108本地输出/估计边界、C-109交付选择；AG-80–85集中承接工程/FD/约简/HSE/WS2/补偿未决项，I-062保留InSe条件设计而非作业授权。
- KNOWLEDGE只导航唯一维护正文，新learning统一半程/ASR/strictJ-P/奇偶及非线性定义；VERSION_LINEAGE分开native/controller和未发布候选。既有分析、图、源码、原始数据不移动。
- RUNS保持14列，408旧行逐字段不变，新增25行，突出purpose/parameters/dir，保留重试和观测时间；未核INPUT/binary按链接/未核标注，不造hash。旧运行事件的完整条件/负结果保留history，不写实时状态。
- 本次涉及的旧中央protocol补齐当前servermemory/build双向clean门及canonical复用，v2旧输入兼容规则保留。根/其他owner页面已有现行契约且dirty，不覆盖。

## 清理门与阻塞

仅2个单条delta已独立完整覆盖并原文归档merged：728265用户历史取消回执、51895严格raw闭合。归档body与冻结原文相等。其余63输入及286markers预定保留：未复现工程测试/旧身份、科学判断/参照设置或会话覆盖缺口没有被摘要替代。外部清理仅在发布成功、远端完整SHA核对及冻结hash再查不变后执行；任何漂移则保留对应原件。

最终格式/TSV/ID/链接、schema、retrieval、workflow、diff、原文body和冻结检查记录于[validation](2026-10-26-validation.json)。发布与实际清理记录另见publication receipt，不能从本报告的候选清单推断已清理。

## 冻结后并发变化

稿件/atlas delta由原写者从99条追加到102条；冻结前99条正文hash前缀完全一致，新增3条不在本轮分类范围。该文件保持pending，当前已知恢复作业不由本审自动接续或清理。原210artifact hash复核仍一致；2个独立清理候选不受该文件追加影响，仍需分别核对原hash。

原始hash/数值复核入口：[只读verifier](2026-10-26-verify.py)；它不启动SCF/RT、不重写分析产品。

独立会话覆盖：marker01a13da6-4428-7db3-9e2a-47ddce94127c的1.75MB全文按自身ID定向核对（2user/1final，无其他研究任务），10/15报告/validation/publication及祖先commit4e648覆盖该审计会话。原marker对象和transcriptSHA保存在marker-review，列为唯一marker清理候选；不清除任何底层科学未决项。

## 实际发布与清理

内容commit `74f0b57f0c05a67f13413cc7847a6713a19c79dd` 已通过SSH22推送并独立ls-remote核对完整SHA一致。随后仅删除上述2个冻结delta及marker01a13da6，原文/marker对象可从已发布inbox/marker-review恢复。351/352冻结对象hash不变；并发追加的atlas原件保留。当前队列60 Markdown + 3 JSON、286 markers；科学/会话未决项不清理。详见[发布与清理回执](2026-10-26-publication-receipt.json)。
