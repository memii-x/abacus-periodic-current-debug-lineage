# 2026-08-25 跨任务项目记忆统一审计

## 输入清单

- 账本起始 commit：`49591bd65cb75dd80362bb69f5379fe1314db898`；起始工作树 clean。
- 外部 pending delta（5）：
  1. `20260813-174136-beta7-insulator-integration-plan`
  2. `20260813-220527-erf-dote-spectrum-k0p5-amp0p016`
  3. `20260815-144257-rt-born-effective-charge-sweep-plan`
  4. `20260815-161510-alp-dual-precision-restart-completed-analysis`
  5. `20260815-161517-ws2-frequency-scan-r2-final-processing`
- `SessionEnd` audit marker（8）：`019fcd88-6701-72e3-91d5-6b9b528feb58`、`019fe233-ef48-7112-8825-a31527d5ce8f`、`019fe263-f698-7432-b2ce-ea07f451d8e5`、`019ff511-371e-70f2-ad60-16132d6d96b2`、`019ff68e-9109-7303-8e8f-17588c987031`、`019ffa67-5285-7502-afdb-d6f707d8b833`、`01a00404-38ae-7533-bfb1-32e9ff233009`、`01a00414-9929-7df1-a13b-9a830a79ec1d`。
- 所有 delta 的 `base_ledger_commit` 均等于审计起始 commit；无旧 base 引起的额外语义冲突。

## 证据核验

- 本地产物：逐项读取 erf spectrum、MoS₂ dt screen、HfO₂ Born、AlP dual-restart 和 WS₂ frequency scan 的 JSON/TSV/报告。代表性 SHA-256：`summary.json`=`4D886D...423E5`，Born secant TSV=`D36627...E0A12`，dual metrics=`50AD01...FF78EC`，WS₂ summary TSV=`E97395...BEE79B`。
- Git：本地 object 核对 `da491848...`、四个 beta7 component commit、`d862dd866...`、`5c90d504...`、`439aaccc...`。标准 SSH 22 在 VPN fake-IP banner 阶段超时；显式 GitHub identity 的 SSH 443 成功。
- 远端：component、no-A control 与 dual-restart refs 均匹配 delta 中完整 SHA。`integration/beta7-insulator-stable-20260813` 当前 tip 为 `8c887b6f6e1185201b7d5c0e4eaab66683a6910b`，其直接父提交为实际运行基线 `d862dd86693234f7e3bbf51e2961cbaa44702fb3`；这是后续 refinement，不否定旧运行身份。
- scheduler：仅只读执行 `sacct`。48330–48334、48368、48371–48372、48419、48422–48423 均为 `COMPLETED 0:0`；48370 为零时长依赖占位且 `COMPLETED`；48420/48421 为用户布局决策后的 `CANCELLED`。本轮未提交、重提、取消或重跑任何科学作业。
- HSE frame：读取 `shg_same_time_frame_audit.md`、`beta7_hse_frame_ab.tsv` 和 mixing toy TSV；三步长缺陷比例、阶数与 negative control 均与 delta/SessionEnd 叙述匹配。
- RT Studio `anchor_time_fs`：源码确认它只参与 `solve_t0_at_ratio()`，INPUT 生成只输出 `td_error_k/amp/t0`。

## Delta 逐条分类

下表的 item 编号按归档 delta 正文 bullet 顺序。

### `20260813-174136-beta7-insulator-integration-plan`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | supersession | 四分支并行计划已由最终集成提交完成；只保留基线与 HSE 独立边界。 |
| 2 | refinement | `td_occupation_threshold=1e-3` 进入版本谱系与稳定知识。 |
| 3 | duplicate + refinement | communicator maxima 已有 I-020；补正式 component commit 与测试边界。 |
| 4 | supersession | “最终应清理诊断”已由 cleanup/integration commit 完成。 |
| 5 | new | 四个独立 component 远端完整 SHA 写入 `VERSION_LINEAGE.md`。 |
| 6 | supersession + refinement | 早期集成 `0f9b...` 被 `d862...` handoff 和当前远端子提交细化。 |
| 7 | new | build、CTest、4×8 regression 与本机 binary hash 保留在归档和谱系边界。 |
| 8 | refinement | hard-event cache 与 HSE 未合并边界进入 `AUDIT_GAPS/IDEAS`。 |
| 9 | new | `H_q^- / H_q^+` 双侧 cache 学习进入 `KNOWLEDGE` 与 learning。 |
| 10 | new | upstream sHG force endpoint-A 缺陷作为 scoped code evidence 保留；不升级为数值验收。 |
| 11 | refinement | `d862...` PBE force endpoint 接线边界并入版本/当前状态。 |
| 12 | new | RT-MD 力验收矩阵并入 `TF-RT-BORN` 和 gap。 |
| 13 | conflict + refinement | historical `source.zip` 同名 endpoint 不等价；保留 provenance 边界，不把附件路径升级为正式版本。 |

### `20260813-220527-erf-dote-spectrum-k0p5-amp0p016`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | erf `dE/dt` Gaussian bandwidth 数值进入 knowledge/learning。 |
| 2 | new | causal/window high-energy floor 作为 endpoint artifact 记录。 |
| 3 | new | 可复现脚本进入资产清单。 |
| 4 | conflict | `694027...` 未推送，只保留探索性身份，不称正式版本。 |
| 5 | supersession | `.20 fs` 早期 partial rerun 已被后续 completed result 覆盖。 |
| 6 | supersession | J/P 比较 handoff 已由 item 7 完成。 |
| 7 | new | `.20 fs` strict-unit J/P 指标进入 exploratory run 边界。 |
| 8 | duplicate + refinement | `d862...` 与 delta 1 重复；补 package/handoff provenance。 |
| 9 | duplicate + refinement | SSH 443机制已知；补 `d862...` 当时远端身份与当前 tip refinement。 |
| 10 | new | no-A control `5c90...` 与 binary hash 进入版本谱系。 |
| 11 | new | MoS₂ layout 等价/性能结果保留为可复现实验知识。 |
| 12 | refinement | legacy `k=.4` 与新 `k=.5` 不是 controlled dt family 的边界并入知识。 |
| 13 | supersession | in-progress controls 已由 item 14 完成。 |
| 14 | new | same-dt A/B timing correction与终态证据并入本地 run 记录。 |
| 15 | new + conflict | 近二阶结果进入 C-025；因 `.20 fs` 未推送 binary 保持 provisional/exploratory。 |

### `20260815-144257-rt-born-effective-charge-sweep-plan`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | supersession | 初始 Heaviside sweep 被用户后续取消；方法保留为未来 I-023。 |
| 2 | supersession | 建议配置未执行，不写成 Run 事实。 |
| 3 | new | Heaviside 关断语义与硬启动首点边界进入 learning。 |
| 4 | refinement | erf ramp 方法保留为后续可选 calibration，不宣称已执行。 |
| 5 | supersession | 用户改为现有 INPUT 单轨迹/布局测试，覆盖首轮 sweep。 |
| 6 | new | `d862...` 125 build、binary 与 bundle hash 进入谱系。 |
| 7 | new | INPUT/STRU/KPT/隔离目录 provenance 进入 run 记录边界。 |
| 8 | supersession | submitted/running 状态由只读 scheduler 终态覆盖。 |
| 9 | new | 48419完成布局选择；48420/21取消事实进入 `RUNS.tsv`。 |
| 10 | supersession | 错误 `q=1+2*MDSTEP` live analysis 不进入主账本。 |
| 11 | conflict + supersession | 源码证实一基日志标签导致 q+1误读；错误图保持 `superseded_wrong_qplus1_*`。 |
| 12 | new | 48419终态和正确 q/time 最终结果进入 run/claim。 |
| 13 | supersession | 极端小场早期斜率被 item 16 证据推翻，不作为零场 Born。 |
| 14 | supersession | 非用户要求的低谷窗口被最后5步定义覆盖。 |
| 15 | new | 用户指定最后5步割线进入 C-026 与资产。 |
| 16 | conflict + supersession | 早期高 `R²` 解释被信噪比审计否定；全程近线性结论取代。 |
| 17 | new + refinement | endpoint force 接线 code audit 支持无一步超前；仍不替代 force 数值验收。 |

### `20260815-161510-alp-dual-precision-restart-completed-analysis`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | 三作业终态与共同 restart seam 进入 run/claim。 |
| 2 | new | Jx无改善、Jy/Jz约2000倍降噪和输出精度边界进入 C-028。 |
| 3 | refinement | C-022 从“长 A/B 进行中”细化为“精度非主因、完整状态待恢复”。 |
| 4 | new | 分析资产、远端 commit 与 binary 身份写入 run/knowledge。 |
| 5 | new | full propagation state restart 进入 I-022。 |
| 6 | conflict + refinement | 旧 A 时间层限制结论范围；不把 high-precision A/B 外推到 corrected-A。 |
| 7 | refinement | fresh corrected-A restart 成为唯一有高判别力的下一步。 |

### `20260815-161517-ws2-frequency-scan-r2-final-processing`

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | 48330–34终态和501行完整性更新 `RUNS.tsv`。 |
| 2 | new | phase-balanced五频点结果进入资产与 C-027。 |
| 3 | refinement | C-023 细化为2.80–2.84 eV宽峰；正场 proxy 保持 provisional。 |
| 4 | supersession | 48423 initial `R` 被当前 `COMPLETED 0:0` 覆盖；科学分析仍待做。 |
| 5 | supersession | 48422 initial `R` 被当前 `COMPLETED 0:0` 覆盖；进入独立 Run 行。 |

## SessionEnd 分类

| session | 分类 | 覆盖/动作 |
|---|---|---|
| `019fcd88...` | duplicate | 2026-08-13账本/automation主题已在前次审计和协议覆盖；本轮提交后可清 marker。 |
| `019fe233...` | duplicate + refinement | WS₂ 48422/48423由本轮 delta 与当前 scheduler终态覆盖；可清 marker。 |
| `019fe263...` | duplicate | full-norm capture/replay、active-band语义与Job命名已由既有 I-014/RUNS/learning覆盖；可清 marker。 |
| `019ff511...` | new | `anchor_time_fs` 稳定解释经RT Studio源码复核，进入 learning；GUI打开本身不记录；可清 marker。 |
| `019ff68e...` | new + conflict | HSE同frame审计进入 C-024/I-021/TF-HFX-FRAME；naive reset保留negative control；可清 marker。 |
| `019ffa67...` | duplicate + refinement | beta7 stable、erf spectrum、Born force均由两个 delta 与本轮证据覆盖；可清 marker。 |
| `01a00404...` | conflict | marker与session state存在，但无 transcript path，sessions目录也找不到对应rollout；无法证明无持久内容，保留 pending-review。 |
| `01a00414...` | conflict | marker与session state存在，但无 transcript path，sessions目录也找不到对应rollout；无法证明无持久内容，保留 pending-review。 |

## 合并结果与人工阻塞

- 有证据支撑的内容已路由到 `CURRENT/CLAIMS/RUNS/IDEAS/AUDIT_GAPS/KNOWLEDGE/VERSION_LINEAGE/TEST_FAMILIES`，稳定用户学习进入 `docs/learning`。
- 5 个 delta 原文归档到 `docs/research/inbox/` 并标记 `merged`；旧错误和被替代计划只在归档/审计中保留其历史，不静默删除。
- 6 个有覆盖的 SessionEnd marker 可在远端提交核对后清除。
- `01a00404...` 与 `01a00414...` 因 transcript 缺失保持 `pending-review`。这是当前唯一自动审计阻塞；不需要科学判断，但需要恢复 transcript/会话元数据或由人工确认这两个单轮会话无持久内容。

## 提交前检查

- 5 个归档 delta 均通过 `project_memory.py validate`。
- `RUNS.tsv` 全部为 14 字段，run key 无重复；claim、idea、test-family 与归档 delta ID 无重复。
- canonical Markdown 表列数一致；本轮新增/修改文档的相对链接均存在。
- learning 公式通过 `$`/`\(`/`\)` delimiter 平衡检查，并经 Pandoc 实际渲染为 inline math（4/3/9 个公式）。
- `git diff --check` 通过；最终 commit/push/SHA 核对结果由本次任务交付报告给出。
