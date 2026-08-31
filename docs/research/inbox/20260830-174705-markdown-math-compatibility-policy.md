---
id: 20260830-174705-markdown-math-compatibility-policy
project: abacus-periodic-current-debug
created_at: '2026-08-30T17:47:05+08:00'
base_ledger_commit: 784324e61b63f3ddea450b9d12479df882e46310
status: merged
source_session: 01a04816-a786-77a0-b389-ee13fc2327df
title: markdown-math-compatibility-policy
---

- [repro] 项目自有 Markdown 的公式格式统一为行内 `$...$`、独立块 `$$...$$`；根 `AGENTS.md` 已禁止新写 `\\(...\\)` 和 `\\[...\\]`。非源码、非 worktree、非固定账本范围内 441 个独立 `\\[...\\]` 块和 1323 个行内 `\\(...\\)` 已机械转换；代码片段外残留旧分隔符为 0，所有文件的独立 `$$` 行计数均为偶数。
- [decision] 文档采用两状态结构：根目录只保留 `AGENTS.md` 和 `PROJECT_MAP.md`；当前主题分别以 `studies/field-design/README.md`、`studies/hse-current/README.md` 为入口；10 份被取代的计划、阶段总结、任务记录和研究备忘统一保留在 `archive/docs/`，不再细分。根 `AGENTS.md` 已压缩为 55 行；正式源码与固定账本工作树未修改且保持 clean。
- [learning] Codex App 26.825.5331.0 的 workspace Markdown 文件预览不渲染 `$...$`/`$$...$$`，会显示 LaTeX 源码；OpenAI 更新日志只明确承诺 Codex messages 和 plans 的 LaTeX 渲染。VS Code 内置 Preview 可以渲染，但从 Codex“打开”会启动外部 VS Code，仍需 `Ctrl+Shift+V`；曾添加的 `.vscode/settings.json` 对该调用路径无效，已删除。`AGENTS.md` 和 `PROJECT_MAP.md` 已修正此前“Codex 文件预览兼容”的错误表述。
- [repro] Windows 用户级 VS Code 已安装 `shd101wyy.markdown-preview-enhanced@0.8.30`，并把 `workbench.editorAssociations["*.md"]` 设为 `markdown-preview-enhanced`。该扩展默认同时接受 `$...$`、`$$...$$`、`\\(...\\)` 和 `\\[...\\]`，用于跨项目兼容历史/Codex 文档；Windows 或 `code <file>` 外部打开仍可能因 VS Code #192954 先进入文本编辑器，此时 `Ctrl+Shift+V` 调用增强预览。
- [repro] 根目录 19 个散落的非文档文件已无损归位：7 个 bundle/patch/tar 包移至 `packages/root-imports/`，INPUT/CSR 与 4 个服务器准备脚本移至 `submissions/root-loose/`（脚本在其 `scripts/` 子目录），日志/timing/CSV 移至 `results/root-loose/`。移动前确认无目标重名、当前入口无文件名引用、脚本仅使用服务器绝对路径；移动后逐文件大小一致，根目录只剩 `.project-memory.yaml`、`AGENTS.md`、`PROJECT_MAP.md`，两个正式 Git 工作树保持 clean。导航已写入 `PROJECT_MAP.md`。
- [decision] 根 `AGENTS.md` 新增简短的“文件下载与存放”规则：根目录禁放非入口文件；packages/submissions/results/figures 分别承接外部包、计算输入与脚本、结果数据和正式图片；一次性文件使用系统临时目录。仅对会复用或支撑正式结论的外部文件记录来源、用途和 SHA-256，不为普通临时文件增加登记负担。
- [decision] 公式分隔符政策由“禁止 `\\(...\\)`/`\\[...\\]`”放宽为“新文档优先 `$...$`/`$$...$$`，已有或外部文档无需改写”。依据：用户级 Markdown Preview Enhanced 0.8.30 已兼容两套分隔符；继续强制转换只会制造无价值的文档改动。根 `AGENTS.md` 已同步修正。
- [decision] 根 `AGENTS.md` 经逐句审核由 70 行精简为 48 行、22 条可执行规则；删除本地/Git/调度器可查看、预览器能力、格式化阅读方式等环境说明及重复理由。正式作业授权、GitHub 完整 SHA/不可改写要求、125/235 编译例外、固定账本、文件落点和必要 provenance 规则保留。
- [repro] 经 6 个历史任务只读认领后完成第一阶段根目录归位：25 个结果/输入/补丁/工具目录整体迁入 `results/`、`submissions/`、`packages/`、`analysis/field-response-utils/`，合计 789 文件、548374387 字节；旧源目录残留为 0。同步更新活动脚本、研究文档、审计索引和历史文档引用，相关 Python 脚本 `py_compile` 通过，正式源码与账本工作树保持 clean。`.cache-f086-*`、`.scratch`、`.tmp`、`tmp` 暂留：其中仍混有未进入正式远端的历史提交、唯一 bundle、原始数据与被引用资产，不能整目录删除。
