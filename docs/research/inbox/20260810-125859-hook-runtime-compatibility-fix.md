---
id: 20260810-125859-hook-runtime-compatibility-fix
project: abacus-periodic-current-debug
created_at: '2026-08-10T12:58:59+08:00'
base_ledger_commit: 8832e4d126a317f26f61bb14d4b585c6b15b478a
status: merged
source_session: 019fea08-e970-76e0-a70a-60fe1f53e6e2
title: hook-runtime-compatibility-fix
---

- [evidence] Codex CLI 0.144.4 的终端 `/hooks` 只加载三条需审核 Hook，且 Windows 中文工作目录使 Python 标准输入产生 surrogate，状态写入报 `UnicodeEncodeError`。Evidence: 修复时核对的临时 Hook 诊断日志（测试后已清理）。
- [repro] 已升级 Codex CLI 至 0.147.0；Hook 的 `commandWindows` 改用无空格正斜杠路径，脚本改为从 `sys.stdin.buffer` 显式 UTF-8 解码 JSON。
- [evidence] 真实 `codex exec` 会话 `019fea08-e970-76e0-a70a-60fe1f53e6e2` 验证通过：`UserPromptSubmit` 更新会话状态，正常退出触发 `SessionEnd` 并生成 `pending-review` 审计记录。
- [handoff] 桌面应用需重启以重新加载 Hook 配置；若桌面内核仍旧，只能等待/安装支持 `SessionEnd` 的应用更新，CLI 0.147.0 路径已验证可用。
