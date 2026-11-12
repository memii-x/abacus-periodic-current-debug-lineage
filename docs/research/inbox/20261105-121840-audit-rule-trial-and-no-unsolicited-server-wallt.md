---
schema_version: 2
id: 20261105-121840-audit-rule-trial-and-no-unsolicited-server-wallt
project: abacus-periodic-current-debug
created_at: '2026-11-05T12:18:40+08:00'
base_ledger_commit: f73c6619ecd289260459d87971e7708d7e97eead
status: merged
source_session: 01a1a9e3-5e7e-7f30-bcc1-17bfb07ffebe
title: Audit rule trial and no unsolicited server walltime
topic: research-ops
---

- [decision] @method 用户2026-11-05针对731199超时明确禁止服务器主动加walltime/--time，站点强制或用户指定例外。根AGENTS独占认领只插入一条，逆向去插入后与原bytes完全相同，其他修改保留；预计24h工程授权不等于调度时限。Evidence: AGENTS.md；tmp/writer-claims/history/root-entrypoints-abacus-audit-20261105-walltime/handoff.json。
- [evidence] @current 第1/3轮规则观察：旧ff0预留消失，新82bd/f721共4核在无worker时仍登记；原负责人保持暂停并核实后释放，本审资源表0与原入口核对。WSL aa13 r7独立监督与run.exit0/1.12fs产物相符。731199超时已向01a1392d派发新证据，尚无重试交付。Evidence: work/research-ledger/docs/research/audits/2026-11-05-unified-project-memory-audit.md；轮次唯一表为E:/CodexData/.codex/automations/abacus/memory.md。

- [decision] @method 用户2026-11-05要求审计与每日分发/规则/项目维护分开。abacus保留周一/四03:30记忆审计；新项目cron abacus-3每日10:30承接续办、规则和低影响项目维护，结果仅写原入口及pending，不改中央账本。三轮专项已完成1/3迁至abacus-3/memory.md，下一实际轮2/3，本配置不计轮。两边消息证据键去重，审计新故障可即时通知一次，每日核后续；BTO专属和暂停AlAs不变。model/medium/failed_runs_only及项目身份读回一致，无科学操作。Evidence: E:/CodexData/.codex/automations/abacus/automation.toml；E:/CodexData/.codex/automations/abacus-3/automation.toml及memory.md。Supersedes: 本delta前条仅abacus维护规则观察轮次。

- [decision] @method 用户批准精简身份记录：日常四项摘要，构建身份一次、运行引用回执与实际输入，按变化/冲突/首次科学采用核对应证据。已更新根AGENTS单条、原schema入口和checkpoint skill；lookup默认4×300并缩短显示指纹，audit-diff默认变化摘要/marker计数且可detail/page，完整机器冻结与清理门保留。abacus/abacus-3提示已同步，时间/模型/通知保持；旧账本和历史未迁移。Evidence: studies/project-memory-schema/README.md；sparse-record-validation-20261105.json同目录。
- [evidence] @method 7项行为测试通过；3个真实查询首来源保持，aa13输出5420→1911字符；同次audit detail3561→compact1157字符，19变化marker仍可展开，队列字节未变。只是输出字符比较，未测未来自动化token或效果；不计第2观察轮。Evidence: studies/project-memory-schema/sparse-record-validation-20261105.json。

- [decision] @method 用户要求剩余第2/3轮真实执行核精简收益及遗漏：同批输入/任务入口对照摘要，最多3新实例，检查待办/失败/交付/关键结果与限制；记录覆盖/遗漏及修正复查。实际usage含核验开销，同范围可比才判token节省，字符/估算单列，无实测标未验证。abacus-3提示和唯一专项表已更新并读回，配置不计轮，仍1/3。Evidence: E:/CodexData/.codex/automations/abacus-3/memory.md；automation.toml同目录。
