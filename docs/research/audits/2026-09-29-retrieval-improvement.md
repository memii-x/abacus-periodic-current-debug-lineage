# 2026-09-29 共享记忆检索与复用改进

用户确认实施前次复核发现的缺口。账本起点 `2e764a4f5aecf0aaccefb24db553e11d38fc6f48`；本轮修改安装的 skill、项目入口和固定账本方法导航。未读取远端科学输出、提交或变更科学作业。

## 已落实

| 原问题 | 处理与使用方式 |
|---|---|
| Windows 查询中文路径、下标字符报错 | `project_memory.py` 的标准输出/错误统一 UTF-8；GBK 环境下的实际查询和回归检查通过 |
| 作业摘要混入大量身份哈希 | RUNS 返回已知作业号、目的、关键参数、目录，再附记录状态/日期与短结果；目的可取既有测试族定义，缺失值保持缺失；完整身份留在源行 |
| 旧 pending 与新状态混读 | 数字作业号按数字边界匹配；canonical 与 pending 明确标识，有限结果保留待审补充位置；文件创建时间和记录观测日期分开，显式 Updates/Supersedes 关系给出定位提示，不自动裁决 |
| 查方法还要自己筛脚本 | [KNOWLEDGE](../KNOWLEDGE.md)增加问题、脚本/函数、适用条件表，覆盖场零、力/Born、dt、图集、频谱 |
| 归档后旧知识查不到、链接失效 | 配置选定历史知识页，无命中或 `--include-history` 时回查；历史命中标记 historical。修复两份历史快照的13个相对链接，并加当前入口回链 |
| 专题仍说尚未同步/整理 | 项目根 `studies/project-memory-schema/README.md` 已给当前进度和本轮查询规则；中央协议同步；修正直接预检说明中的旧 `--format json` 为实际 `detail` |
| Agent 启动查询不够明确 | checkpoint、RT agent、RT analysis skill 和项目 AGENTS 明确准备前按相关作业/材料、方法查询既有事实及 pending，再选脚本 |
| 反复审相同输入 | `audit-diff --against <manifest>` 比较文件/marker 哈希，`--output <新manifest>` 可保存逐条正文哈希；相同正文复用既有分类，修改或缺旧哈希时复审对应文件；不自动接受、清理或关闭冲突 |

同步修正学习页的一处误述：有场/零场两条原始曲线共用纵轴；差值主图可用独立尺度。这与已确认图集布局一致，见 [阅读与诊断](../../learning/09-rt-analysis-workflow.md)。

## 实际验证

- 四项回归场景通过：GBK 下 Unicode/精确作业号/四项事实与日期；有界查询保留方法及 pending；历史回查；审计追加与既有正文修改的区分及拒绝覆盖快照。测试位于安装 skill 的 `scripts/test_project_memory.py`。
- 六个真实项目查询各在新进程运行：`53763`、`Born`、`场零`、`dt`、`Cholesky`、`吸收谱`。`--limit 3` 下全部定位预期作业/脚本/历史知识，单次约 82–91 ms、输出 605–2086 字节。实际记录及安装文件 SHA-256 见 [验证结果](2026-09-29-retrieval-validation.json)。字节数不等于 token 数，也不是任意查询的输出上限。
- 三个修改后的 skill 均通过结构校验。方法表中引用的项目和安装脚本存在，并在验证记录中保留哈希。原始科学处理器仅作导航，没有被执行。
- 本轮不是新聊天 Agent 端到端评估；已证明新进程的检索能力，尚未证明跨聊天的自主选用率、长期 token 节省或科学处理器的材料适用性。

## 输入覆盖与后续审计

本任务原有 delta `20260928-161034-memory-audit-organization-and-lightweight-run-re.md` 追加两项：#10 为 `refinement`（查询/增量审计/入口改进，方法与协议已同步）；#11 为 `new`（上述验证和边界）。旧内容沿用 [前次分类](2026-09-29-item-classification.md)。

与上次冻结清单比较，74 个输入/marker 哈希不变，只有该 delta 续写；均保持外部状态。新 [增量审计基线](2026-09-29-retrieval-input-manifest.json)给 29 份输入和46个marker记录文件哈希，并给 Markdown 条目记录正文哈希。它不包含科学接受裁决；旧冲突与会话覆盖仍由原审计跟踪，本轮不标 merged、不清队列。

中央方法页、协议和本报告随账本提交/推送；安装的 skill 和项目根主题修改在本地生效，安装文件身份见验证 JSON，回退参考 `E:/CodexData/skill-backups/project-memory-20260929/`。本轮不把本地安装代码说成已随科学源码发布。
