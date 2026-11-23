---
schema_version: 2
id: 20261119-123820-daily-pr8321-ci-clearance-and-suspended-referenc
project: abacus-periodic-current-debug
created_at: '2026-11-19T12:38:20+08:00'
base_ledger_commit: c25f2091badb257bcee43e643ff02d87ec70ccf1
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily PR8321 CI clearance and suspended reference cleanup
topic: research-ops
---

- [evidence] @current 2026-11-19 12:37 CST独立只读public API核PR8321完整head与原发布身份相同，open/未merge；ASE43901010391 attempt2 completed/success，11项同head PR workflow记录全completed/success，两项ReadTheDocs success，没有in_progress。新键PR8321|58c797f9|ASE43901010391-attempt2-success|01a1392d已派且核原owner实际回填报告/原pending/最终回执，关闭“缺Actions权限等待ASE重跑”提醒；只等maintainer review，不自动merge/发评论或再重跑。协调及原owner本轮未发起该外部attempt，不猜重跑者；此前偶发负密度的精确根因仍未解，不因重跑通过称根因修复。Evidence: data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/ase-ci-20261117/ci-final-20261119.json；原分析README；tmp/abacus-3-20261119/pr8321-ci.json。Supersedes: 本任务17/18日ASE失败待权限触发，不改首次失败的历史证据。
- [evidence] @current R04原地SIGSTOP的两条9.6fs raw参考已失去内存现场。11/19 12:39原owner01a004fc依原暂停回执核监督/客户端消失、WSL未运行、run.exit缺失和walltime空，按中断而非正常完成；确切中断原因/时刻未定，不以当前Windows启动时间补猜。原.01/.005最后输出6.46/6.00fs均保留。只释放自己的6CPU417600a2及6CPU10269d9c，协调复查登记0，WSL保持停止；没有resume/SIGCONT/新启动/重跑/科学分析/取消。键raw001+raw0005-9p6fs|SIGSTOP-handles-missing+WSL-stopped+no-run.exit|417600a2+10269d9c|01a004fc已核实际闭环。目标仍paused，后续须用户明确并先核落盘重启可用性，旧PID不能直接恢复。Evidence: analysis/quasistatic-defect-theory/history/pt-material-20261104/mos2-raw-9p6fs-post-pause-interruption-20261119.json；原frontier32.74/pending；tmp/abacus-3-20261119/paused-reference-check.txt。Updates: 原01:56 SIGSTOP且保留12CPU现场记录；与昨日bba6原生exit0收尾分开。
- [handoff] @current 新移动离子RT源码审查报告已存在，核原报告为审查/三个数学诊断交付，未作为ABACUS材料或Ehrenfest验收。原owner01a1efb0当前active，报告README补链已在自己的pending留给共享入口owner/统一审计；协调不重复派修补、不接管共享修改或扩大为科学运行。Evidence: studies/rt-code-maintenance/rt-md-audit-20261119.md；原pending20261119-013314。已交付AlP/AlAs12条及其他关闭批次本轮未轮询，三轮专项未重开。
