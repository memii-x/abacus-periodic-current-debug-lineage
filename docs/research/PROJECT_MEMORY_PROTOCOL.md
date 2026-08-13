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

每个文件包含 `id`、`project`、`created_at`、`base_ledger_commit`、`status`、
`source_session` 和 `title`。正文只写实际存在的类型化条目，例如：

```markdown
- [evidence] Job 123 获得结果…… Evidence: registry/path/hash。
- [decision] C-017 从 provisional 变为 supported。Basis: Job 123。
- [handoff] 尚缺…… Next: 使用同一后处理窗口比较 Job 124。
```

## 统一同步

统一同步由用户明确要求或周期任务触发，只处理 pending delta 和待审计会话：

1. 比较 delta 的 `base_ledger_commit` 与当前账本 HEAD；
2. 按 claim、run/job、commit、hash、test family 等稳定标识查重；
3. 将条目标为新增、重复、细化、冲突或证据不足；
4. 先合并证据，再改变 claim 状态；保留 excluded 和 superseded 历史；
5. 稳定的解释性知识进入 `docs/learning/`，但不进入默认启动上下文；
6. 刷新精简的 `CURRENT.md`；
7. 全部条目得到处理后才把 delta 标为 `merged`，无法采纳时标 `rejected` 并写原因。
8. 已处理的 delta 可归档到 `docs/research/inbox/`，并与正式账本变更一起提交；未处理的 pending 不单独提交或推送。

科学身份无法核实、结论证据等级需要提升或记录之间存在语义冲突时，停止猜测并进入人工审计。

当前 Codex automation `abacus` 每周一、周四 03:30（项目本地时区）执行
统一审计。队列为空时静默退出；只有执行失败或必须人工判断时才通知。用户仍可
随时显式要求提前同步。自动化只允许只读核对 scheduler，不得提交、重提或重跑
科学作业。

## Hook 边界

Hook 只计数、提醒和登记会话结束状态，不解析 transcript 生成科学结论，也不自动修改中央账本。运行状态和未审计 delta 保存在 `.project-memory.yaml` 配置的 `E:/CodexData/project-memory-state/`，不进入源码仓库。
