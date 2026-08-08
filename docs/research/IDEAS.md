# 方案与决策记录

| ID | 状态 | 方案 | 决策依据/后续 |
|---|---|---|---|
| I-001 | completed | `td_lowdin_verify_freq`，默认100 | 只降低完整 post 检查频率，不跳过 Löwdin。 |
| I-002 | completed | full-band Löwdin 全分布式 `M -> X -> CX` | 取代 rank-0 gather/eigensolve/broadcast。 |
| I-003 | superseded | full-band Löwdin 作为最终物理算法 | 保留为诊断/稳定性方案；最终路线转向 occupied-only。 |
| I-004 | completed-code | 初始占据活动子空间传播 | 代码和 smoke 完成，正式科学 A/B 待闭合。 |
| I-005 | completed-code | 拆出 sHG 快变相位，平均 bare H(R)/S(R)，再以中点 A 折叠 | 已与 occupied-only 集成。 |
| I-006 | completed-code | endpoint-H/S 一致性修复 | Runs 47995/48050 完成，科学指标待分析。 |
| I-007 | rejected | 传播后端点状态继续用中点 S 做 Löwdin/observable | 时间层不一致。 |
| I-008 | isolated | current1 midpoint observable 分支 | 未并入 endpoint-consistent 主线，未核实正式运行。 |
| I-009 | deferred | CFM4/Magnus 高阶传播 | 两节点联合自洽成本高；先完成 occupied-only/时间层闭环。 |
| I-010 | hypothesis | HFX current2 cell mapping A/B | 需构造仅改变映射/相位次序的最小受控测试。 |
| I-011 | deferred | beta7 移植 Endpoint-A | 先由 Endpoint-A-only 控制和 endpoint-H/S 结果判断价值。 |
| I-012 | completed-run | Endpoint-A-only 吸收谱控制 | Runs 47736/47737 完成，尚未定量后处理。 |
