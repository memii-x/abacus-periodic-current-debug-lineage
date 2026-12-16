---
schema_version: 2
id: 20261214-185802-retire-obsolete-skill-gates-and-keep-project-mem
project: abacus-periodic-current-debug
created_at: '2026-12-14T18:58:02+08:00'
base_ledger_commit: a37ed64cf27e0d7211c8d334102cc6eadf733408
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Retire obsolete skill gates and keep project memory tools
topic: research-ops
---
- [decision] @method 12/14 19:00 用户级删除七个技能入口，含 personal-workflow-learning 和 checkpoint-project-memory。移除强制加载、四轮与压缩后提示。项目按需用原路径 project_memory.py，保留会话结束登记、审计和极化脚本兼容。三项目原生启用项 32→25，项目记忆与响应诊断各 14 项通过。Evidence: E:/CodexData/.codex/skill-governance/audits/20261214-astra/README.md
- [decision] @method 12/14 19:08 精简全局和项目 AGENTS.md，生产布局沿用四节点入口，授权内性能研究可比较不同实现和布局。保留科学授权、资源边界、写入认领及构建身份。CLAUDE.md 仅修正旧技能映射。Codex 项目内外指令加载、18 处链接和工作流校验通过。原件备份 agents-astra-20261214-1903。Evidence: AGENTS.md#历史算例与测试资源
- [decision] @method 12/14 19:12 只改 abacus-3、abacus 两条提示词，沿用项目记忆 CLI 与归档协议，移除旧技能调用。737388 曾并发交接，今后两任务同时在办时由每日派发、审计核证。已读回，两者启用及原排期、窗口、通知未变。Evidence: E:/CodexData/.codex/skill-governance/audits/prompts-20261214-1910/
