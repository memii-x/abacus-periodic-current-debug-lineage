---
id: 20260831-144857-pull-active-mask-pre-excitation-version
project: abacus-periodic-current-debug
created_at: '2026-08-31T14:48:57+08:00'
base_ledger_commit: 12ce3571c7e69c764e619f621ea846d09b4d56bf
status: merged
source_session: 01a055cd-8725-7593-abbe-0a58a19d5790
title: pull-active-mask-pre-excitation-version
---

- [repro] 远端历史没有“精确active mask但完全不含投影”的现成提交；从`de6c49fe1fde02409c638f8415f19f41120f4a7f`移除全部projection INPUT、H/S/WFC及snapshot导出钩子，形成提交`5e619d3a76041ad3fd6bcfc5b32150ca41f07843`。独立工作树为`worktrees/td-active-mask-no-projection`，分支`review/td-active-mask-no-projection-20260831`，工作树clean。该分支已推送到`git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`，`git ls-remote`核对远端完整SHA与本地一致。谱系仍包含stable `d862dd86693234f7e3bbf51e2961cbaa44702fb3`和Berry输出精度`b1d30274342b788d7483f58a3689db5e9980951c`。
- [evidence] 最终版本保留按每条带occupation threshold构造的精确active mask；inactive holes不传播且不进入Löwdin metric。相对`b1d3027...`的差异仅涉及active-mask实现及专项测试；对`source`和`tools`检索未发现`out_td_projection`、`td_projection`、激发后处理或same-frame projection钩子。
- [evidence] WSL Debug配置下成功编译`MODULE_LCAO_tddft_norm_psi_test`和`MODULE_LCAO_tddft_upsi_test`，对应CTest 2/2通过；`git diff/show --check`通过。治理检查未通过：相对`b1d3027...`，该active-mask改动被报告新增6处、删除3处GlobalV/GlobalC/PARAM引用，净增3个全局依赖，另有header依赖和文档同步警告。
- [evidence] 由提交`5e619d3...`通过`git archive`生成源码包`packages/td-active-mask-no-projection/abacus-td-active-mask-no-projection-5e619d3a76.zip`，共7492个归档条目；SHA-256为`AA8E27E5A1554172BABEDFFD83010FCB240A038006D4BA42409E0D7B3090EF84`，同目录保存`.zip.sha256`校验文件。
- [handoff] 本轮没有创建PR，也未编译二进制或提交、运行任何科学作业。源码提交已满足commit、push和远端SHA核对，但治理检查的全局依赖净增及文档警告仍须处理或明确记录例外；用于正式科学计算前仍需记录构建环境、binary SHA-256和INPUT SHA-256。
