# 跨任务项目记忆协议

本协议把 Codex 对话视为工作区，把本仓库中的版本化记录视为跨任务共享状态。
目标是在不反复加载完整历史的前提下，保存会影响后续工作的证据、决策和可复现信息。

## 三层状态

1. `CURRENT.md` 是新任务的最小入口，只保存当前成立的结论、紧邻下一步和导航。
2. `.project-memory.yaml` 指向的 E 盘外部 `pending/*.md` 是单个任务拥有的稀疏增量；多个任务可以并行写不同文件且不污染 Git 工作树。
3. `RUNS.tsv`、`CLAIMS.md`、`VERSION_LINEAGE.md` 等是中央账本，只由统一同步任务串行修改。

历史 thread digest 和面向用户的学习文档不属于默认启动上下文，需要时再检索。

研究总账应检出在项目根目录下的固定 worktree `work/research-ledger/`。根
`.project-memory.yaml` 只 include 该固定入口；正式源码工作树可以自由切换科学
分支，不得再承担 Hook 配置或中央账本入口，否则分支切换会让记忆机制失效。

## 什么值得记录

只记录缺失后会让后续任务重复昂贵工作、使用错误版本、相信错误结论或丢失已确定下一步的内容：

- `evidence`：新测试、观测、结果或 provenance；
- `decision`：结论、假说、解释或方案的状态变化；
- `repro`：可复用版本、输入、运行、命令、脚本或流程；
- `handoff`：关键阻塞、未完成分支或下一步；
- `learning`：修正误解且与本项目直接相关、难以快速重建的知识；
- `conflict`：不同记录或任务之间需要审计的矛盾。

普通解释、重复事实、未变化的队列查询、纯展示调整、一次性中间推理和容易查回的通用知识不记录。

## 什么时候写 delta

- 正式版本/commit、二进制或 INPUT 身份、科学运行结果、结论翻转或冲突出现时立即写；
- 其他持久变化累计约三项后批量写；
- 任务准备结束、暂停、交接或用户明确要求时写；
- Hook 每四次用户发言做一次静默检查，上下文压缩后再做一次兜底检查；
- 检查后若没有持久变化，不创建文件，也不向用户报告提醒。

同一任务或连贯工作流尽量只维护一个 delta，每次只追加上次检查点之后的变化。

## Delta 格式

新文件还包含 `schema_version: 2` 和一次性的 `topic`；无版本号/v1/未标注历史条目继续兼容，不批量改写；v2 每条恰有一个归属提示。
其余身份字段为 `id`、`project`、`created_at`、`base_ledger_commit`、`status`、
`source_session` 和 `title`。正文只写实际存在的类型化条目及一个归属提示，例如：

```markdown
- [repro] @run job=123; purpose=k convergence; parameters=K16; dir=/runs/case-a. Evidence: receipt.json。
- [decision] @current C-017 从 provisional 变为 supported。Basis: Job 123。
- [handoff] @open 尚缺…… Next: 使用同一后处理窗口比较 Job 124。
```

归属可选 `@current`（当前状态）、`@run`（作业）、`@method`（方法）、`@open`
（未决）、`@history`（版本或被取代上下文）；topic 和 route 都是归属提示，不是接受依据。@current 归入 CURRENT/CLAIMS/IDEAS；@run 归 RUNS；@method 归 KNOWLEDGE/learning；@open 归 AUDIT_GAPS；@history 归 VERSION_LINEAGE/既有 history。
提交时作业只记 ID、目的、关键参数、运行目录，必要时链接既有回执。实际分析后
再补结果、问题和后续；不复制完整 provenance，也不要求后台扫描。
检索用 `project_memory.py lookup --start <项目根> --query <编号或关键词>`，
命中 pending 时仍需核对原文和证据。

准备运行或分析前按作业/材料、方法关键词各查所需内容。RUNS 查询返回已有目的、
参数和目录，状态保留记录日期；文件创建日期不当作观测日期。方法索引直接列
适用条件和脚本入口。无命中或指定 `--include-history` 时仅回查配置的历史知识页。
整理后用作业、方法与旧关键词做查找检查，并同步受影响专题页的进展说明。

## 统一同步

统一同步由用户明确要求或周期任务触发，只处理 pending delta 和待审计会话：

1. 比较 delta 的 `base_ledger_commit` 与当前账本 HEAD；
2. 按 claim、run/job、commit、hash、test family 等稳定标识查重；
3. 每条分类为 `new/refinement/duplicate/conflict/supersession`，证据是否支持另记为
   `supported/provisional/open/rejected`；
4. 先合并证据，再改变 claim 状态；保留 excluded 和 superseded 历史；
5. 稳定的解释性知识进入 `docs/learning/`，但不进入默认启动上下文；
6. 同一任务立即按主题整理接受内容，刷新精简的 `CURRENT.md` 与导航；
7. 报告列出冻结输入、逐条分类、去向/ID、未决项和组织位置；
8. 全部条目得到覆盖后才把原文归档到 `docs/research/inbox/` 并标 `merged`。
   未覆盖或冲突的外部 delta 与 SessionEnd marker 保留；
9. 检查格式、TSV、重复 ID、链接和 diff，提交并推送固定账本分支，核对远端完整 SHA。
   清理前再比对冻结哈希，防止审计期间输入变化。

后续审计先用 `project_memory.py audit-diff --against <前次输入清单>` 定位变化；
`--output <新清单>` 可记录逐条正文哈希。不变条目的分类沿用前次报告，开放证据
随依赖变化复核；只有文件级哈希的旧清单按变化文件复审。哈希不变不代表已解决。

科学身份无法核实、结论证据等级需要提升或记录之间存在语义冲突时，停止猜测并进入人工审计。

当前 Codex automation `abacus` 每周一、周四 03:30（项目本地时区）执行
统一审计。pending与SessionEnd两队列皆空时跳过合并；用户已授权的三轮规则观察独立执行，轮次和效果仅维护在自动化memory.md；只有执行失败或必须人工判断时才通知。用户仍可
随时显式要求提前同步。自动化只允许只读核对 scheduler，不得提交、重提或重跑
科学作业。

## Hook 边界

Hook 只计数、提醒和登记会话结束状态，不解析 transcript 生成科学结论，也不自动修改中央账本。运行状态和未审计 delta 保存在 `.project-memory.yaml` 配置的 `E:/CodexData/project-memory-state/`，不进入源码仓库。

## 字节冻结与会话覆盖

冻结manifest按路径/文件SHA/正文SHA和marker ID建立覆盖；前插或追加条目按正文hash映射，不按序号误判。旧版无route条目保持原文。会话marker必须独立确认完整覆盖，关联delta merged不足以清理；无transcript或仍有未覆盖内容保留。仅覆盖完整、发布成功、远端完整SHA相等及原字节hash不变的对象可清理，安全部分进展不能标整份merged。

历史运行与中间状态按实际观测日期和后继关系整理，不依delta条目顺序猜时间。正常exit但只有一个续跑样本仍记incomplete；后继发布/测试不得追认到旧binary。SessionEnd的独立覆盖须核该会话的请求与持久结果、报告及发布身份，不能仅凭相关delta已处理删除marker。


## 运行与资源记录的当前补充

旧版本记录按当时条件保留，不把历史controller内存上限写成今日服务器规范。当前根规则要求服务器不额外设controller/snapshot每rank/cgroup/ulimit/调度脚本memory上限；本地仍走共享CPU与内存预留。审计仅查证记录，不修改运行资源。正式build开始/结束都核对clean HEAD与已核实远端SHA；controller与native分属不同版本时分别记录。科研路由先检索原问题和canonical产物，根规则/claim约束不等同全局hook。

## 本次受影响的兼容说明

统一续办按原任务入口和负责窗口去重；“消息成功/负责人接回”分别不能等同产物已应用/科学交付。普通任务不运行index build重写中央索引；pending只记持久变化。v2 topic/@route为提示，不修写历史原文以迎合格式。非标准typed尾段仍显式审计并保留原件；不借parser漏项宣称全份覆盖。旧研究任务卡不作为每轮必填契约，现行根AGENTS的任务续办/交付范围优先。

## 现行续办与审计范围

跨项目习惯正文在用户级personal-workflow-learning，项目排障正文在research-ops，不复制点击/凭据/临时PID。日常非生产≤24h测试和已登记无人值守动作按根AGENTS身份/资源/重试门；>6CPU静默窗口现行Asia/Shanghai01:00–10:00，23:00–08:00仅历史。本记忆审计显式禁止科学submit/resubmit/rerun/cancel，不能套用一般自动化动作授权。

轻量单线程拟合/绘图可继续，不以他人预留满停止。网络失败核目标及客户端，已配置用途确认的iWAN可启动/后台连接，恢复后继续原任务，凭据/验证码才求助。用户暂停不随审计恢复。v1和未标注delta继续兼容；作者规范化kind改变hash时核body/后继关系，不为schema批改队列。目标归属不等于整份完成，SessionEnd独立核会话覆盖。


服务器提交脚本不主动加walltime/--time等时限；仅站点强制或用户明确指定例外，省略字段仍核默认限制。预计≤24h的工程授权边界不等于调度时限。具体用户纠正及原字节保护证据见本轮审计；根AGENTS为唯一项目规则源。
