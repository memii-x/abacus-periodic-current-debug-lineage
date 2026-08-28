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
| I-013 | completed-diagnostic | 双精度并行 TD restart checkpoint/read | final commit `439aaccc...`；短 smoke 和长时 A/B 48368/48371-72 已完成；仅改善极小横向噪声，未消除主接缝。 |
| I-014 | active | full `norm_psi/evolve_psi` 分配归因 | isolated PZHEEVD 11M稳定；100k full-norm replay稳定，下一步做成本受控长 replay/阶段 RSS。 |
| I-015 | active | WS₂ 分阶段频率扫描：先 `+E` 定峰，再在峰及肩点补 `-E` | 正场 48330–34 已定位 2.80–2.84 eV；2.80 eV 负场 48422 与 `.01 fs` 正场 48423 已完成，待统一后处理。 |
| I-016 | planned | fresh same-version `.05/.025/.0125 fs` 平滑窗口时间阶验证 | 旧 dt 家族有 metric 时间层缺陷，不作为正式二阶验收；`.10 fs` 仅在门槛通过后短筛选。 |
| I-017 | candidate | 等占据块的 occupation-aware Cholesky-QR2 | 等占据时与 symmetric Löwdin 密度等价；分数占据必须分块或保持 occupation-aware。 |
| I-018 | candidate | 一步 predictor + residual gate 减少每步 SCF 修正 | AlP 基线已约2次迭代/步；需报告一步接受率及 J/P 误差，不能只放宽阈值。 |
| I-019 | retracted | 5.2M isolated PZHEEVD replay 已超过 AlP 失败阈值并排除 eigensolver | 调用数曾少算 SCF迭代×k点；11M corrected test 才真正跨过约10M阈值并稳定。 |
| I-020 | completed-diagnostic | PZHEEVD workspace 长度取 communicator-wide maxima | synthetic non-diagonal 4×8 A/B 消除 PDLASRT错误/挂起；是通用正确性修复，但未证明是 AlP OOM 唯一原因。 |
| I-021 | active | HSE predictor history 先按各自 `A_source` 去相位到 ordinary `P0`，再在共同 frame 混合并以 `A_mid` 折叠 Fock | endpoint-only partial patch 显示一阶缺陷；简单 reset mixer 导致 SCF 失稳，必须保留并运输 predictor。 |
| I-022 | planned | corrected-A 谱系保存/恢复完整传播状态 | 从 fresh 初态运行，并在 checkpoint 后保留短 uninterrupted overlap；只增加文本小数位已无高诊断价值。 |
| I-023 | planned | HfO₂ Born 电荷低幅 `±E` 中心差分 | 现有 erf 全程割线稳定但极端尾部不可分辨；以零场漂移、偶残差和跨幅一致性确定噪声下限。 |
| I-024 | active | hard-event Hamiltonian 双侧 `H_q^- / H_q^+` cache 与 restart side 语义 | 单 cache 会把有限跳变涂抹成一个 `dt` 的过渡；平滑窗口严格用 `t<t_cut`，事件本身尚未放行。 |
| I-025 | planned | MoS₂ excitation projection 可分辨性验证 | 二选一：重跑原始 `t0=7.5236 fs`、`k=.4575 fs^-1` conservative-cutoff slow reference 并输出投影，或先做固定 `k=1.64637176 fs^-1` 的可分辨幅值梯级；两路都保留 duration-matched 零场作 leakage subtraction。 |
