---
id: 20260831-234201-rt-tddft-four-dialogue-knowledge
project: abacus-periodic-current-debug
created_at: '2026-08-31T23:42:01+08:00'
base_ledger_commit: 12ce3571c7e69c764e619f621ea846d09b4d56bf
status: merged
source_session: unrecorded
title: rt-tddft-four-dialogue-knowledge
---

- [evidence] 已归档用户指定前三个 ChatGPT 对话的完整分页读取结果；第四个对话使用用户提供的 share 链接经 ChatPeek 导出（跳过附件）。来源目录：studies/rt-tddft-dialogue-knowledge/sources/；A/B/C.json 保留会话 ID 和读取覆盖元数据，D-share/ 保留原始导出。
- [evidence] 2026-09-01 完成 studies/rt-tddft-dialogue-knowledge/README.md 及四专题，覆盖 48 轮、41 个编号主题；SOURCES.md 逐轮映射，03-error-analysis.md 重点覆盖 D13–D24。已在 PROJECT_MAP.md 加共享入口。理论、历史报告、项目状态、待验证与本次算术复核分开，不升级探索性结论。未修改中央账本或正式源码，未提交科学作业。
- [repro] 用户切换账号后提供其余三 share 链接，均已用 ChatPeek 归档至 sources/ABC-share/；标题/问题顺序/轮数对应旧存档 A=14、B=4、C=6。SHARE_LINKS.md 记录映射；VALIDATION.json 保存十个来源文件哈希。verify_knowledge.py 检查预测公式矩条件、理想群计数、外推算术、轮数及本地链接，全部通过。只作纯算术验证，不是科学收敛或渲染验证。
- [learning] 共享笔记保留关键防误用边界：Löwdin 非幺正且等权时也会改变 raw 密度；fixed-occupation 共传播不等于瞬时带 population 固定；strict-midpoint A 消除 stage 二阶项但不使 CN 四阶；真实 midpoint A 不能沿用 A_left=2A_mid-A_end；平台二阶不等于整曲线统一因子可迁移；标量能隙估计不充分确定多态 Cayley 步长。见 G07/G11、E05/E08/E09/E12。
- [conflict] D19 所列 HSE A/B 相对百分比直接 log2 比为约 1.022/0.995，与其另报 0.967/1.003 不完全一致；可能不同归一化/绝对差指标。E10 保留原值及边界，未据此否定 CURRENT 的一阶缺陷判断，精确指标需原审计数据。历史 source.zip、D 附件/隐藏输出未复现；C 的大 Markdown 附件未全文核读。参见 SOURCES.md。
