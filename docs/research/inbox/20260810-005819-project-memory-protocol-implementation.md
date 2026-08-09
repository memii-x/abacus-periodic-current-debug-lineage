---
id: 20260810-005819-project-memory-protocol-implementation
project: abacus-periodic-current-debug
created_at: '2026-08-10T00:58:19+08:00'
base_ledger_commit: 2568a0682c99df27c02204c1a1e1342b35f108ba
status: merged
source_session: current-task
title: project-memory-protocol-implementation
---

- [decision] 采用“短 AGENTS 约束 + 用户级通用 Skill + 项目薄配置 + 单任务 delta + 串行统一合并”的跨任务记忆架构；Hook 只提醒和登记，不自动改科学账本。
- [repro] 用户级 Skill 位于 `C:/Users/15425/.codex/skills/checkpoint-project-memory/`；当前项目通过根 `.project-memory.yaml` include 到谱系仓库中的版本化配置。
- [evidence] 静态验证通过：Skill validator、Python `py_compile` 和 `hooks.json` 解析均成功；行为测试确认前三次用户发言静默、第四次提醒、压缩后提醒一次、会话结束只登记审计队列。
- [handoff] 新增或变更的非托管 Hook 需要用户在 Codex Hook 信任界面审核一次；未信任前脚本文件存在但不会由 Codex 生命周期自动执行。
