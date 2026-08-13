---
id: 20260810-131839-github-ssh-transport-setup
project: abacus-periodic-current-debug
created_at: '2026-08-10T13:18:39+08:00'
base_ledger_commit: 8832e4d126a317f26f61bb14d4b585c6b15b478a
status: merged
source_session: current-task
title: github-ssh-transport-setup
---

- [evidence] GitHub HTTPS 端口 443 的 TCP 探测可间歇成功，但 Git HTTP 请求仍出现 `Recv failure: Connection was reset` 或连接超时；环境中未发现 Git/HTTP 代理配置，故问题位于 VPN/线路/TLS 链路而非仓库权限。
- [repro] Windows 新建 GitHub 专用 Ed25519 密钥 `C:/Users/15425/.ssh/id_ed25519_github_codex`，指纹 `SHA256:kTDJI80mFyulyHqO2N3CQfYpOLeN9Zz5LqriIiNANKo`；`~/.ssh/config` 对 `github.com` 设置该 IdentityFile 与 `IdentitiesOnly yes`。
- [decision] 不复用 125/235/107 的服务器私钥；GitHub 专用密钥可在同一 GitHub 账户授权的多个仓库间复用，便于独立撤销和迁移。
- [evidence] 已删除全局反向重写 `url.https://github.com/.insteadOf git@github.com:`，仓库 `origin` 现为 `git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`；分支 `docs/research-dialogue-ledger-20260805` 通过 SSH 推送并核对远端 SHA 等于 `8832e4d126a317f26f61bb14d4b585c6b15b478a`。
- [decision] 未审计 pending delta 与 Hook 运行状态迁出 Git 工作树和 C 盘，统一保存到 `E:/CodexData/project-memory-state/`；仓库 `docs/research/inbox/` 只归档已处理的 merged/rejected delta。
- [evidence] 三个既有 pending delta 和一个既有会话状态已迁移；迁移后另一任务新建的 `20260810-133910-occupied-only-absorption-submission-gap.md` 自动落到 E 盘外部队列，证明并发任务已采用新配置。
