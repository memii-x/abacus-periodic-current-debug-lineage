# 2026-08-13 pending delta 统一审计

## 范围与方法

- 输入：13 个外部 pending delta、2 个 `SessionEnd` audit marker。
- 基准：账本 commit `28ae01a680ba3cb04f19038a8d01c0ec7a781f3c`；所有 delta 的 base 均不晚于该基准。
- 对关键数值读取本地 summary/TSV/JSON；对 Job 终态于 2026-08-13 只读查询 server-125 `sacct`；对源码身份核对本地 Git object 和既有 provenance。
- GitHub 标准 SSH 22 端口被 VPN fake-IP `198.18.0.12` 阻塞；改用 GitHub SSH 443 端口后认证成功，并实时核对远端账本分支基线为 `28ae01a680ba3cb04f19038a8d01c0ec7a781f3c`。

## Delta 分类

| Delta | 分类 | 合并结果 |
|---|---|---|
| `20260810-114447-alp-long-runs-reproduce-memory-failure` | new + refinement + internal supersession | 合并 OOM forensic、11M isolated replay负控、strict-unit J/P、restart与full-norm路线；同一 delta 内早期“5.2M已超过阈值”判断保留为 retracted。 |
| `20260810-125859-hook-runtime-compatibility-fix` | operational refinement | 记录 CLI 0.147.0、Windows UTF-8修复和Hook验证；“桌面仍可能不支持SessionEnd”被后续实测 supersede。 |
| `20260810-131839-github-ssh-transport-setup` | operational new | SSH专用密钥、E盘状态根和pending不入Git的边界合并到协议/审计；不把密钥本体纳入仓库。 |
| `20260810-133910-occupied-only-absorption-submission-gap` | superseded | “未提交”缺口由48278–48281正式提交与完成闭合；历史gap保留在归档delta。 |
| `20260810-134920-rt-backend-packet-blocking-diagnosis` | refinement + conflict | 资源索引、Run snapshot、clean-rerun生命周期缺陷进入 `AUDIT_GAPS.md`；不把绕过后台的Job冒充backend Run。 |
| `20260810-140401-occupied-only-absorption-runs-submitted` | new, later completed | 版本/二进制/INPUT/Job身份写入 `RUNS.tsv`；PENDING handoff由终态结果 supersede。 |
| `20260810-141714-ws2-shift-current-partial-positive-field-sweep` | refinement + partial supersession | 强场partial被完整25 fs结果替代；低场、单位审计、PyATB分支边界进入 claims/knowledge/gaps。 |
| `20260810-155727-root-artifact-script-reorganization` | operational duplicate/refinement | 目录与链接已完成，路径由根 `PROJECT_MAP.md` 持续维护；不形成科学claim。 |
| `20260811-214420-completed-absorption-and-strong-field-shift-post` | new | 吸收谱 A/B 升为 supported；强场“不可作微扰基准”升为 supported。 |
| `20260811-231528-ws2-dojo-frequency-scan-submission` | new + conflict | r1失败、Run持久化缺陷与r2 workaround均登记；实时状态更新为48330–32完成、48333–34运行。 |
| `20260811-232513-sessionend-hook-trusted-current-account` | operational new | 四个Hook active与SessionEnd实测保留；不形成科学claim。 |
| `20260811-233442-hook-gap-ws2-low-field-and-basis-audit-backfill` | new, provisional | PyATB eta控制、低场快照和基组边界合并；因终态统一后处理未完成，结论保持 provisional。 |
| `20260812-233118-rt-tddft-accuracy-performance-handoff` | new + bounded | 用户附件作为reference context而非一级证据；经本地指标/源码审计支持的时间阶、occupation、restart和优化顺序分别进入 claims/ideas/knowledge。 |

## SessionEnd 审计

- `019fcd88-6701-72e3-91d5-6b9b528feb58`：已有根目录整理、Hook信任、账本入口修复与本轮审计记录，无需重扫完整 transcript。
- `019fe233-ef48-7112-8825-a31527d5ce8f`：已有 backend诊断、occupied-only吸收、WS₂频率扫描等专属 delta，关键 Job 已由 Slurm 终态交叉核验，无未覆盖的持久主题。

两条 marker 在本次提交后可从外部 audit queue 清除。

## 后续自动审计

- 已创建 Codex automation `abacus`（“ABACUS 项目记忆统一审计”），每周一、周四 03:30 在项目本地环境运行。
- 空队列不产生文档和通知；只有失败、证据冲突或需要人工科学判断时才通知用户。
- 自动审计无权提交、重提或重跑科学作业，只能读取 scheduler 事实并维护研究账本。

## 人工关注点

本轮没有把以下内容提升为 confirmed scientific conclusion：WS₂运行中快照、k20/k24未分析结果、dual-restart长时收益、AlP OOM唯一根因、通用 `J/dPdt` 修正因子。它们均保留在 `AUDIT_GAPS.md`。
