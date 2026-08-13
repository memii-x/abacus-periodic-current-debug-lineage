---
id: 20260811-232513-sessionend-hook-trusted-current-account
project: abacus-periodic-current-debug
created_at: '2026-08-11T23:25:13+08:00'
base_ledger_commit: 28ae01a680ba3cb04f19038a8d01c0ec7a781f3c
status: merged
source_session: 019fcd88-6701-72e3-91d5-6b9b528feb58
title: sessionend-hook-trusted-current-account
---

- [repro] In Codex CLI 0.147.0 under the currently logged-in account, the remaining `SessionEnd` command hook from `C:/Users/15425/.codex/hooks.json` was reviewed and trusted through `/hooks`; the hook browser then reported all four configured project-memory hooks as Active 1.
- [evidence] Closing the temporary verification session `019ff16b-f2c0-73d1-afea-214b54963a5a` executed `SessionEnd` and created an E-drive `pending-review` audit JSON. The verification-only audit marker was removed after confirmation so it will not enter the research audit queue.
