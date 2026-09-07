# 2026-09-07 ABACUS 项目记忆统一审计

## 结论

本轮冻结14份pending delta、16个SessionEnd marker和审计前账本HEAD `f6746c22cbfcfaa9a6b6d255c585963d911ba1c6`。共293个结构化条目逐条分类为：

- new 77；
- refinement 60；
- duplicate 123；
- conflict 6；
- supersession 27。

计11份delta在GitHub推送与远端完整SHA核对后合并/清理，3份保留pending：

1. `20260901-132025-td-hse-moving-ion-frame-audit`：49283终态与HSE/Nexc产物未能刷新。
2. `20260905-003555-ws2-sg15-orbital-cell-relax-review`：49451终态未能刷新。
3. `20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation`：外部TZDP的INPUT/KPT/J/P/E原始产物与哈希不在本地。

SessionEnd marker中，`01a01f8d-c5c0-7891-bcd3-6e9bf2487c68`与`01a0720c-80ea-7973-b662-e3078bf4febd`已由本轮合并内容覆盖，待推送核对后清理。其余14个保留：包括旧历史未闭合记录、null/缺失transcript、正在写入的长任务，以及与上述3份delta共享的session。

## 输入与可恢复性

- 完整原文、路径、字节数、SHA-256、marker/transcript可用性与处置见 [input manifest](2026-09-07-input-manifest.json)。
- 293条的单项分类、原文与理由见 [item classification](2026-09-07-item-classification.md)。
- 计划合并的delta原文已归档到`docs/research/inbox/`并将frontmatter标为`merged`；manifest仍保存清理前的`status: pending`原文。
- 清理脚本会在删除外部delta/marker前重新比对冻结SHA；任一输入漂移都fail closed。

## 证据核对

本轮未提交、重提、取消或重跑任何科学作业，也未修改正式源码工作树。

- 只读`sacct`查询49449/49451时，SSH 22端口在12秒后超时。因此不把旧PENDING快照升级为当前终态，也不删除相关delta/marker。
- MoS₂ T2/T1/shared三个receipt现存，分别记录完整source commit、binary SHA-256、INPUT/STRU/KPT哈希、并行布局、exit0与帧数。
- `final_analysis/summary.json`和`field_spectra_three_cases/summary.json`存在并重新哈希；升级的只是指定短程场尾证据与工程区间，不是收敛认证。
- HfO₂ force A/B与canonical performance A/B的comparison/receipt存在，并记录dirty source、指定binary与探索范围。账本不把它们写成正式发行或通用speedup。
- WS₂ `STRU_FINAL.cif`存在；PyATB coarse/fine `shift_current.dat`的SHA-256分别重新匹配`d2e7c874...acb36`和`bf34f114...04330`。
- EDMK share导出的raw Markdown SHA-256重新匹配`2f93f972...f6314a`；只作discovery source，源码call-chain审计已取代对话中早期错误的“sHG缺少EDMK力”诊断。
- 当前正式源码工作树HEAD为`747e9d26e4a3768180dc8b9a0ddb24c883d4f25e`，`git ls-remote` 已核对GitHub分支同SHA；工作树有7个用户未提交文件，本审计只读且保留它们。

## 入账路由

- `CLAIMS.md`：C-040–C-046，区分短程证据、工程区间、本地支持与探索性能。
- `RUNS.tsv`：新增MoS₂三个本地field-tail、HfO₂ force/performance A/B、WS₂ local relax与49451身份。
- `IDEAS.md`：更新field-symmetry状态，增加`c=1e-4`直接检验、49451终态与TZDP artifact交接。
- `AUDIT_GAPS.md`：保留两点外推、dirty source、49451和TZDP边界。
- `KNOWLEDGE.md`及`docs/learning/per-observable-field-tail-and-symmetry-boundaries.md`：写入稳定的逐观测量归一、sHG force恢复路径、scope限制和Richardson闭合。
- `VERSION_LINEAGE.md`：区分`747e9d26`、MoS₂已运行binary、HfO₂ dirty-tree candidate binary和WS₂ local binary。
- `TEST_FAMILIES.md`：新增`TF-MOS2-FIELD-TAIL`和`TF-WS2-SG15`。
- `CURRENT.md`：刷新当前结论、最小上下文和下一个高区分度动作，不将未授权的新计算写成已实施。

## 验证与清理门禁

提交前必须通过：Markdown链接/表格、RUNS 14字段、claim/idea/test-family重复ID、归档body等价、manifest哈希和`git diff --check`。提交后才推送固定账本分支，使用GitHub远端完整SHA核对；只有核对成功且外部输入SHA未变时，才执行清理。
