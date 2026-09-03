# 2026-09-03 delta逐条分类

每条编号对应[input manifest](2026-09-03-input-manifest.json)中该delta原文的第n个项目。`new/refinement/duplicate/conflict/supersession`仅表示相对账本/同流历史的关系，不表示科学证据等级。未闭合项不升级；持久摘要分配至CURRENT、CLAIMS、RUNS、IDEAS、AUDIT_GAPS、KNOWLEDGE、VERSION_LINEAGE、TEST_FAMILIES及learning。

## D01 20260831-134245-quasistatic-dc-excitation-acceptance.md

处置：merged（推送核对后才可清外部副本）。采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | refinement | 稳态DC研究目标定义为尽可能接近给定DC场下的准静态绝缘响应，要求可分辨的激发投影尽量小；J=dP/dt是动态极化/电流内部一致性检查，不作为少量激发的直接探测器。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 2 | refinement | 自由载流子存在时，正确连续展开的动态极化变化仍可满足J=dP/dt；但wrapped Berry phase会跨极化量子，金属/分数占据/混合稳态的静态体极化不自动具有良定义。需区分固定秩纯态传播与导电稳态。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 3 | new | 后续准静态DC验收同时检查同长度零场、场幅标度、关场残余投影/能量吸收、平台传导电流与Berry分支连续性；不能由J/P吻合推出无激发。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 4 | refinement | 用户确认研究范围是无耗散封闭体系：从绝缘基态出发，以固定占据轨道数作幺正实时演化。即使相对瞬时绝热能带出现自由载流子，只要TD占据子空间在k空间保持连续、相邻重叠/Wilson-loop行列式非奇异并连续展开极化分支，动态Berry极化仍成立且理论连续极限满足J=dP_ | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 5 | duplicate | J=dP/dt只作运动学/实现一致性验收；少量激发或自由载流子可在二者完全吻合时存在。准静态DC另外要求最小可分辨N_exc、平台低传导电流/低吸收及稳定有限时间窗。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 6 | new | 老师期望后续测试分三层推进：缓变电场和多个台阶下验证J=dP/dt；用较弱静电场在一组材料上计算Z=dF/dE与chi=dP/dE；再对选定材料扫描场强，观察Z和chi偏离线性的高阶效应。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 7 | new | 在提交或运行上述测试前，先形成供老师审阅的完整方案，明确材料选择、电场形式和强度、时间步与时长、零场/正负场对照、收敛检查、数据处理和验收标准；老师确认后再分阶段测试。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 8 | new | 用户提出以少量代表性台阶的多步长校准，减少整组台阶的精细步长重复计算；将其纳入未来方案作为待验证的时间离散误差外推/校正策略，不视为已成立的统一乘法修正因子，也不据此修正当前约5%的J/P差异。 | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |
| 9 | refinement | 校准阶段固定连续物理场、初态和物理时间窗，先以至少三个步长检验观测量的实际收敛阶，再检查校正随场强、台阶位置及历史的变化；独立保留未参与拟合的台阶验证。平台Z/chi与完整J/P曲线分别验收，后期短窗须控制初态累计误差，不能仅切小步长即视为全程精细参考。当前仅记录方案， | 采纳为研究目标、条件性学习和待审计划；不把J/P吻合等同无激发。learning/IDEAS I-026覆盖。 |

## D02 20260831-144857-pull-active-mask-pre-excitation-version.md

处置：merged（推送核对后才可清外部副本）。GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | 远端历史没有“精确active mask但完全不含投影”的现成提交；从de6c49fe1fde02409c638f8415f19f41120f4a7f移除全部projection INPUT、H/S/WFC及snapshot导出钩子，形成提交5e619d3a76041a | GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。 |
| 2 | refinement | 最终版本保留按每条带occupation threshold构造的精确active mask；inactive holes不传播且不进入Löwdin metric。相对b1d3027...的差异仅涉及active-mask实现及专项测试；对source和tools检索未 | GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。 |
| 3 | refinement | WSL Debug配置下成功编译MODULE_LCAO_tddft_norm_psi_test和MODULE_LCAO_tddft_upsi_test，对应CTest 2/2通过；git diff/show --check通过。治理检查未通过：相对b1d3027...， | GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。 |
| 4 | new | 由提交5e619d3...通过git archive生成源码包packages/td-active-mask-no-projection/abacus-td-active-mask-no-projection-5e619d3a76.zip，共7492个归档条目；SHA- | GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。 |
| 5 | new | 本轮没有创建PR，也未编译二进制或提交、运行任何科学作业。源码提交已满足commit、push和远端SHA核对，但治理检查的全局依赖净增及文档警告仍须处理或明确记录例外；用于正式科学计算前仍需记录构建环境、binary SHA-256和INPUT SHA-256。 | GitHub完整SHA、clean独立树、ZIP和现存专项测试核验；历史治理警告继续保留，未放行科学运行。 |

## D03 20260831-150954-erf.md

处置：merged（推送核对后才可清外部副本）。文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | 新增独立的 erf 场新手教程，统一说明 $F,k,t_0,c,h,q_1$、ABACUS 输入换算、从带隙粗筛到有限因果谱、$W_2/W_3$ 和实际传播验收的四级选 $k$ 方法，以及左尾、平台时间和时间步选择。Evidence: studies/field-des | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 2 | refinement | 教程将 HfO2 的 c=1e-4 仅标为已测条件下的全观测量候选，将 c=1e-3 限于平台标量加速候选；MoS2 k=.4575 保留为历史 PyATB 加权结果，k=1.64637176 保留为尚未完成投影激发验收的小场快速候选。Basis: C-029、C-03 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 3 | refinement | 主题主 README 保持统一知识库，不嵌入教程正文，仅在证据入口链接独立指南。Evidence: studies/field-design/README.md. | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 4 | refinement | 教程用途不再限于弱场线性响应；新增有限直流偏置准静态背景后叠加光场的流程，并要求使用开场路径的保守 $E_{g,\min}(F)$、慢开场参考和只有直流场的背景控制。Evidence: studies/field-design/guides/erf-field-begi | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 5 | refinement | HfO2 的 $k=1\ \mathrm{fs}^{-1}$ 是依据 $E_g=4.7$ eV 频谱粗筛选取的保守经验值，不是预设阈值的精确等号解；其实际带隙点相对谱尾为 $2.91136\times10^{-6}$，绝对谱幅标尺为 $29.1136$ V/m。教程据此 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 6 | refinement | 教程补入 MoS2 PyATB $yy$ 向吸收谱换算标准：从 $F=.016$ V/Angstrom、$k=.4$ fs^-1 匹配到 $F=.001$ V/Angstrom，得到 $k_{W2}=.4574791331$、$k_{W3}=.4575569658$ f | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 7 | new | 新增给 Agent 的极简 erf 换算说明，只依赖带隙：普通默认 $k=0.250303E_g$，不熟悉体系或保守参考取 $0.204372E_g$；左尾默认 $c=1e-4$、更保守取 $1e-5$，并给出 $t_0$、平台归一化、传播时长和完整 INPUT 示例。 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 8 | new | 用户提供的 ChatGPT ramp 讨论已用 ChatPeek 完整归档，未下载附件；原始 Markdown SHA-256 为 768D04FFC7598635AB4E1461F7A8FDE58EDE7C0CE8BF5C5DC955A0EFB34F0BFA。对话最后 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 9 | new | 多步长工程选参采用同一连续 $F,k,c,t_0$，分别计算传播器 midpoint-stage 离散谱，要求所有步长的 $\Lambda_h=\max_{E_g\le\varepsilon\le E_{\rm cut}}/G_h//F$ 同时低于 $\eta$，再在可 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 10 | refinement | $\eta=1e-4$、$\delta=1e-3$ 和 $k\simeq.25E_g,c\simeq1e-4$ 目前只是工程起点；需用平台残余振荡比例 $R_O=A_{\rm osc}//\Delta O_{\rm qs}/$ 标定场强指数 $\gamma$，并用至少三 | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |
| 11 | supersession | README 与联合 $k,c$ 工程选参文档统一采用四谱分工：$G_{\rm full}$ 作解析粗筛，$G_{[0,T]}$ 作有限因果连续基准，$G_h^{\rm FOH}$ 只作端点线性重构诊断，当前优化约束只使用端点平均 stage $M_n=(E_n+E_{ | 文档及原始分享哈希核验；四谱口径采纳；历史重放只作原任务报告，不冒充本輪新传播验证。新接口语义另设版本边界。 |

## D04 20260831-210817-hse-common-frame-density-and-missing-left-exx-au.md

处置：merged（推送核对后才可清外部副本）。不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | Static audit at clean source 439aaccc15e996841a8a93c661ff5c80fc3823e9 found an additional HSE midpoint-cache omission: TD selects Add_H | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 2 | refinement | Do not describe the present implementation as two correctly constructed endpoint Focks averaged each iteration. For historical exx_sepa | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 3 | new | User proposed exploiting exchange linearity to average endpoint density before the expensive build. For fixed ions/basis/screened kerne | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 4 | new | Correct the earlier diagram's assumption that the cached left Hamiltonian includes EXX. Repair plan must cover three issues: source-A d | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 5 | refinement | User supplied the intended earlier GPT proposal: form ordinary-frame endpoint-average density, reuse averaged endpoint Hartree and EXX  | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 6 | refinement | For a smooth density-only functional in a fixed representation, endpoint-H average differs from H at endpoint-average P by dt^2/8 H''[P | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 7 | refinement | The proposed cheap midpoint builder should preserve separate accepted-endpoint and propagation-stage objects, include left EXX explicit | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 8 | new | Git introduction audit pins missing-left-EXX regression to b925a3b369359a8388b2f09a0a621b9e48b817cd (tddft: restore exact sHG midpoint  | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 9 | refinement | Projection-export distinction checked in source: generic TD out_mat_hs2 reads getHR_vector() (ctrl_scf_lcao.cpp:266-273), whereas local | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 10 | new | User asks to separate HR/Hk concepts more clearly at code level and understand independent connection assembly. Proposed scope is expli | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 11 | refinement | Clarify three distinct field quantities for interval h: endpoint average (A_n+A_next)/2 = A_mid + h^2 A''_mid/8 + O(h^4); midpoint poin | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 12 | refinement | Under the project VG-to-sHG convention, stripping the lattice phase from the propagation matrix leaves H0_R[P0] + E dot D_R, not just t | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 13 | refinement | TD hybrid-gauge call-chain audit at clean source 439aaccc15e996841a8a93c661ff5c80fc3823e9: runner updates At/Et (esolver_ks_lcao_tddft. | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |
| 14 | new | Chronology: hybrid-gauge connection machinery was introduced with 8e8c30fb431e46b75a8ccd47a3dd0f57301a21f6 (2025-07-10); HSE/RT EXX k-s | 不可变439aaccc/cache及EXX ownership核验，b925→d862祖先关系通过；其余设计/学习按固定离子条件保留，不推断运行量级或性能。 |

## D05 20260831-234201-rt-tddft-four-dialogue-knowledge.md

处置：retain-pending。48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | 已归档用户指定前三个 ChatGPT 对话的完整分页读取结果；第四个对话使用用户提供的 share 链接经 ChatPeek 导出（跳过附件）。来源目录：studies/rt-tddft-dialogue-knowledge/sources/；A/B/C.json 保留 | 48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。 |
| 2 | new | 2026-09-01 完成 studies/rt-tddft-dialogue-knowledge/README.md 及四专题，覆盖 48 轮、41 个编号主题；SOURCES.md 逐轮映射，03-error-analysis.md 重点覆盖 D13–D24。已在  | 48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。 |
| 3 | refinement | 用户切换账号后提供其余三 share 链接，均已用 ChatPeek 归档至 sources/ABC-share/；标题/问题顺序/轮数对应旧存档 A=14、B=4、C=6。SHARE_LINKS.md 记录映射；VALIDATION.json 保存十个来源文件哈希。v | 48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。 |
| 4 | refinement | 共享笔记保留关键防误用边界：Löwdin 非幺正且等权时也会改变 raw 密度；fixed-occupation 共传播不等于瞬时带 population 固定；strict-midpoint A 消除 stage 二阶项但不使 CN 四阶；真实 midpoint A  | 48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。 |
| 5 | conflict | D19 所列 HSE A/B 相对百分比直接 log2 比为约 1.022/0.995，与其另报 0.967/1.003 不完全一致；可能不同归一化/绝对差指标。E10 保留原值及边界，未据此否定 CURRENT 的一阶缺陷判断，精确指标需原审计数据。历史 source | 48轮/41主题与10来源hash检查；D19精确指标冲突未决，附件未作为验证来源；全delta保留pending。 |

## D06 20260901-132025-td-hse-moving-ion-frame-audit.md

处置：retain-pending。源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | At current formal-source checkout 439aaccc15e996841a8a93c661ff5c80fc3823e9, use_td_moving_gauge is initialized to false and has no assi | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 2 | new | The exact-midpoint cache boundary correction is incomplete for ion cell crossings: reset_matrix_boundary transforms only Hk_laststep, S | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 3 | new | Scope the first HSE same-frame bug fix to fixed-ion electronic propagation while preserving explicit geometry/time metadata. Do not dir | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 4 | new | Before claiming TD+MD/HSE support for the refactor, audit and enable the moving-basis correction intentionally, define old/new/mid geom | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 5 | new | On the user-selected projection-preserving Nexc baseline de6c49fe1fde02409c638f8415f19f41120f4a7f, exploratory branch fix/td-hse-common | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 6 | new | The midpoint cache now adds the accepted left-endpoint TD EXX to the folded hr_previous H(k) before endpoint averaging. Post-propagatio | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 7 | refinement | WSL Debug build with MPI, LibRI, LibXC, LCAO and -D__EXX linked abacus_std_para successfully on the projection-preserving baseline. Foc | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 8 | conflict | RT Studio and the fixed research ledger identify scheduler Job 47393 / local Job mos2_hse_amp0008_k020_dt0010 as the completed verified | conflict：旧总账把allocation 47393/47394与独立8x8 srun混写；新RUNS明确allocation only，原始模板不可借用。 |
| 9 | supersession | The repair-validation variant preserves Job 47393 physical inputs and existing E/A/current2/Berry outputs, and adds out_td_projection_d | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 10 | supersession | RT Studio preview correctly blocked because Job 47393 has no explicit Runtime identity. Formal submission requires the uncommitted HSE  | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 11 | supersession | Corrected template provenance: the screenshot/report HSE 8x8x1, dt=0.04 fs, 614-step sHG A/B case was not a standalone RT Studio Job. I | supersession：冻结8x8 INPUT替代正式47393模板；47393/47394正式scheduler记录均CANCELLED。完整手工子作业provenance仍open。 |
| 12 | refinement | RT Studio Job 47408 is a separate unarchived 8x8x1, dt=0.04 fs Job using the patched binary, but its frozen INPUT hash is 6674f481440b8 | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 13 | supersession | Supersede the earlier plan to use Job 47393 as the scientific template. The correct new repair validation should derive from the frozen | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 14 | new | Formal repair branch fix/td-hse-common-density-frame-projection-20260901 was committed as d742e1ca8a96c79951a69d8af4ede1631d2b250e, pus | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 15 | refinement | Host 125 built abacus_std_para with IntelLLVM 2022.1.0, Intel MPI, MKL, ELPA, LCAO, LibRI and __EXX from commit d742e1ca8a96c79951a69d8 | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 16 | new | RT Studio registered runtime slurm_125_abacus_td_hse_common_frame_d742e1ca8_20260901 points to /public/home/hlx/zya/opt/abacus-patched/ | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 17 | new | The first formal repair-validation Run was submitted through RT Studio after explicit runtime/resource provenance validation: Run ID mo | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 18 | supersession | The initially submitted 64-core Run 49170 was cancelled before dispatch at the user's later direction to keep the original configuratio | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 19 | new | The original 64-core script and sparse Nexc input were restored unchanged and resubmitted as Run mos2_hse_common_frame_nexc_d742e1ca8-4 | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 20 | supersession | Scheduler Job 49171 later reached COMPLETED with exit 0:0, but the ABACUS process terminated during initialization before SCF/TD propag | supersession：49171 COMPLETED 0:0却2秒初始化退出，stdout明确HSE不识别；Run JSON failed。 |
| 21 | refinement | Root cause was the remote build cache having ENABLE_LIBXC:BOOL=OFF even though the runtime module loaded libxc/6.2.2; xc_functional.cpp | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 22 | refinement | RT Studio registered runtime slurm_125_abacus_td_hse_common_frame_d742e1ca8_libxc_20260902 for that binary and revised Job mos2_hse_com | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 23 | supersession | The corrected validation rerun is Run mos2_hse_common_frame_nexc_d742e1ca8-49263-2026-09-02T110614Z (scheduler Job 49263, remote .../ru | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 24 | new | Phase-map fallback commit db1e8ef4d6b8fb63d6d472676e0a58dcdf066063 was pushed and remote SHA matched; host-125 LibXC binary /public/hom | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 25 | refinement | Main-node smoke scheduler Job 49281 completed through second EXX SCF and endpoint force processing without map::at or fatal stderr; thi | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 26 | supersession | Formal Run 49263 was cancelled after runtime repair because its LibXC binary still lacked the phase-map fallback; remote historical out | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 27 | conflict | A first replacement submission 49282 was cancelled before dispatch after read-only file audit found the root start_new_run upload omitt | conflict：49282 root INPUT 499681...不同于冻结b73e...，且无独立snapshot；保留记录，不推断当前root等于历史输入。 |
| 28 | new | Correct isolated Run mos2_hse_common_frame_nexc_d742e1ca8-49283-2026-09-02T123638Z (run_005, scheduler 49283) was submitted with runtim | 源码/ref/binary/Run/INPUT及scheduler关键链核验；原模板身份更正。剩余构建flags、旧47408以及smoke/运行科学输出未完全闭合，保留pending。 |
| 29 | supersession | Run 49283 is currently PENDING (Priority); wait for scheduler start/completion, then inspect HSE/EXX logs and Nexc snapshots before any | supersession：本轮sacct为RUNNING而非PENDING；backend pending是旧快照，本轮不改backend。 |

## D07 20260901-142738-mos2-kpoint-ramp-result-checkpoint.md

处置：retain-pending。终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | supersession | Jobs 49118/49119/49120 completed with exit 0:0 on host 125; elapsed 00:25:50, 00:17:24, and 00:50:51. Evidence: sacct snapshot and resu | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 2 | refinement | New 24x24x1 small-field runs and 12x12x1 baselines were analyzed with the bundled current/Berry loaders and project MD force parser. Pl | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 3 | refinement | Same-frame projection postprocessing completed for all six cases. Small-field N_exc is about 7.75e-11 (12x12x1) and 8.01e-11 (24x24x1)  | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 4 | refinement | The 24x24x1 mesh changes force/current little (current full-curve RMS difference below 0.1% of the reference peak; force plateau differ | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 5 | refinement | The historical slow ramp and the c=1e-3 ramp reach 99% field at about 11.12 fs and 8.37 fs respectively. After aligning at the 99% poin | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 6 | refinement | Projection values are leakage diagnostics only: this batch has no same-length zero-field control on each mesh, so it cannot establish a | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 7 | new | Reproducible analysis script and figures: results/mos2_kpoint_ramp_validation_20260831/analyze_results.py, analysis/metrics.json, analy | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 8 | refinement | Existing 12x12x1 amplitude/zero controls were reanalyzed without new runs. Across 1e3/2e3/4e3 V/m, platform force peak-to-peak scales a | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 9 | refinement | The force/current platform oscillations are not consistent with an absolute numerical floor: they are coherent and essentially linear i | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 10 | refinement | A preliminary tail spectrum places the shared fast-field F/J/P feature near a 1.2 fs period, but the fast run has only 1.20 fs after E  | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |
| 11 | supersession | Recommended staged diagnosis: first run identical short inputs on b1d3027, 5e619d3, and existing de6c49f to isolate active-mask/project | 终态和INPUT核验；保存的F/J/P/projection汇总与脚本已哈希，未独立重算全部指标；校准与最终归因open，保留pending。 |

## D08 20260901-180951-mos2-projection-coherence-diagnostic.md

处置：retain-pending。9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | Extended analysis/field-response-utils/td_projection_excitation.py with optional explicit unoccupied-band density blocks, Tr(rho_cc), T | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 2 | refinement | Full 53-NAO reference space (13 occupied + all 40 unoccupied bands) captures the old complement loss with fraction 1 to numerical preci | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 3 | refinement | 1e3-4e3 V/m projection excitation/coherence is unresolved: matched zero-field N_exc(3.52 fs)=7.73271e-11, while zero-subtracted values  | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 4 | refinement | Both 1e7 V/m, k=.4575 fs^-1 ramps give resolved N_exc about 5.44e-7, //rho_vc// about 7.38e-4; about 93.6% of coherence-norm squared li | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 5 | new | For this unitary integer-occupation KS propagation, the scalar ratio Tr(rho_vc rho_cv)/N_exc is approximately one, so //rho_vc// is alm | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 6 | supersession | Projection-export-off A/B Job 49172 was submitted on 125 and remained pending at the checkpoint. Superseded k=.2/.3/.4 scan Jobs 49173- | supersession：49172现COMPLETED；49173–49182均0秒取消。其科学输出仍未审，不作激发结论。 |
| 7 | new | Corrected review-only E=1e3 V/m scan is locally prepared at submissions/mos2_e1e3_k_nearfast_review_20260901/REVIEW_PACKET.md: new k=1. | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 8 | refinement | The aggressive k=1.64637176 candidate matches ideal full-line Gaussian W2 between the old 0.016 V/Angstrom, k=.4 field and 1e3 V/m, usi | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 9 | refinement | current_tot.txt (out_current=1) contracts the TD density with the real-space Velocity_op gradient plus nonlocal-commutator matrices. Ex | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 10 | supersession | The small-field C-control scan must keep the calibrated value exactly fixed at k=1.64637176 fs^-1 and vary only c=1e-3,1e-4,1e-5; the e | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 11 | new | If measured output size remains modest, instantaneous self-consistent H(R)/S(R) snapshots will use the same 0.08 fs cadence as endpoint | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 12 | new | Local exploratory worktree worktrees/td-projection-observable-export-20260901 now adds default-off INPUT switches out_td_projection_vel | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 13 | refinement | analysis/field-response-utils/td_projection_excitation.py now supports --basis instantaneous --decompose-current, complete instantaneou | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 14 | supersession | The planned 10^7 V/m branch remains part of the matrix and precedes the small-field scans. First use c=1e-3, k=.4575 fs^-1, dt=.01 fs a | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 15 | supersession | The long-field/new-export A/B gate above is superseded by a cheaper triangular benchmark matched exactly to completed small-field Job 4 | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 16 | supersession | Jobs 49188 (active_de6_projection_off) and 49189 (stable_d862_minimal) were submitted on host 125 and initially verified PENDING (Prior | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 17 | new | Local stable-export commit 5dca680da7171b5003b5ce3247228b18ca8635a4 and the earlier de6-based 4df249e... are not used by Jobs 49188/491 | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 18 | supersession | With user confirmation, the queued pure-stable Job 49189 was cancelled before start and replaced by stable_berry15_minimal Job 49191. T | supersession：49189取消后用49191；不能引用未采用的5dca/4df作为三角门控源版本。 |
| 19 | supersession | Replacement Job 49191 is submitted on host 125 and initially PENDING (Priority). Its INPUT, KPT, and STRU hashes are respectively 60591 | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 20 | refinement | Build Slurm Job 49190 was cancelled while pending because its estimated start was 2026-09-05; the same precision-only source was compil | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 21 | supersession | Jobs 49188 and 49191 completed with exit 0:0 (wall times 00:09:38 and 00:08:26). Their identical dt=.01 fs, E=1e3 V/m, c=1e-3, k=1.6463 | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 22 | refinement | Three-way read-only comparison (completed 48786 projection-on, 49188 de6 projection-off, 49191 stable Berry-precision-only) shows curre | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 23 | refinement | Forces are reproducible at the macroscopic scale but more sensitive to run/source path: stable minus de6 projection-off has max compone | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 24 | refinement | The common oscillatory structure in J_y(t) and P_y(t) is not caused by projection export, Active Mask gating, or Berry print precision: | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 25 | refinement | In the E=1e3 V/m run the Berry curve contains visible sub-fs jagged structure even after 15-digit output, but the three-way differences | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 26 | refinement | Reanalysis shows the earlier raw late-window J_y--dP_y/dt correlation ≈0.217 was dominated by differentiation of pointwise Berry noise. | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 27 | refinement | Absolute normalization is not yet closed: the fitted integral scale is 2481.515 C/m^2 per (a.u. fs), whereas the naive standard atomic- | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 28 | refinement | Source and cross-run audit rules out a simple universal unit or time-layer explanation for the MoS2 approximately 5% J--Berry amplitude | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 29 | refinement | The mismatch does not vanish as dt^2 -> 0: the prior fixed-field MoS2 series extrapolates to J/(dP/dt)=0.95114661 and integral J dt/Del | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 30 | new | The exact projection/Active-Mask source de6c49fe1fde02409c638f8415f19f41120f4a7f was refreshed from GitHub through the authenticated Wi | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 31 | supersession | A local WSL sequential MoS2 E=1e3 V/m, c=1e-3, dt=.01 fs, 12x12x1, fixed-ion k sweep over .4575,.5,.6,.7,.8 fs^-1 was submitted using 2 | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 32 | supersession | The superseded local binary labeled c5201cb... is an earlier occupied-only/exact-midpoint/endpoint-HS/current1-midpoint experimental ch | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 33 | conflict | Four of five local WSL small-field sweep cases (k=.4575,.5,.6,.7 fs^-1) completed with exit 0; .8 was still running. Over the common no | conflict：原z分量解释撤回。y场不能因array index 2误画z而认定输入错误或k不敏感。 |
| 34 | supersession | Retracted the preceding physical interpretation: ABACUS td_vext_dire is 1-based, so value 2 is the intended Cartesian y field, and gdir | supersession：使用更正Fy/Jy/Py；具体物理相干来源未定，旧z图不得评估y场。 |
| 35 | refinement | The remaining platform ripple in individual S-atom F_y is almost purely antisymmetric between the two mirror-related S atoms. After fit | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 36 | refinement | Direct line-shape comparison between current E=1e3 V/m,k=.4575,c=1e-3 and historical strict E=1e7 V/m,k=.4575,c=5.64267e-7 after scalin | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 37 | refinement | The fifth local WSL case k=.8 fs^-1 completed with exit 0, closing the five-case .4575,.5,.6,.7,.8 sweep. Its t>=7.5 fs S-antisymmetric | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 38 | refinement | Reanalysis of the historical stable-chain MoS2 field (Emax=.001 V/Angstrom, k=.4575 fs^-1, t0=7.5236 fs, force cadence .2 fs) isolates  | 9项unit tests和保存资产核验；scheduler/输入与ZIP更新核验。WFC重算、WSL全链及振荡解释未闭合，保留pending。 |
| 39 | refinement | Added the completed historical-slow dt=.01 fs E1e7_dt001_chist_proj force-only record to the antisymmetric comparison. Its 10-15 fs F_a | refinement：de6 dt=.01与stable其他dt及force cadence不同，仅上下文点，排除严格同源Richardson用法。 |
| 40 | supersession | Prepared a shareable input-only package for the five antisymmetric-force cases at submissions/mos2_s_antisymmetric_dt_inputs_20260902/  | supersession：原输入-only ZIP已被20文件版覆盖；保留旧hash作历史，不要求当前ZIP匹配旧hash。 |
| 41 | supersession | Updated the shareable package to include the corresponding MD_dump in each of the five case directories. It now contains exactly 20 fil | supersession：20文件INPUT/KPT/STRU/MD_dump包及新SHA已实测一致。 |

## D09 20260901-224851-ws2-49028-partial-run-cancellation.md

处置：merged（推送核对后才可清外部副本）。只读终态、最终current行数/哈希、警告核验；取消前2299行更新为最终2302行，不是完整25fs。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | supersession | WS2 2.80 eV positive-field dt=0.01 fs, 25 fs Run Job 49028 was explicitly cancelled on host 125 after reaching 2299/2500 output rows (2 | 只读终态、最终current行数/哈希、警告核验；取消前2299行更新为最终2302行，不是完整25fs。 |
| 2 | refinement | At cancellation, running_md.log had no fatal, abort, out of memory, segmentation, or NaN matches. It contained six Memory Allocation Wa | 只读终态、最终current行数/哈希、警告核验；取消前2299行更新为最终2302行，不是完整25fs。 |
| 3 | refinement | The two warning families are treated as nonfatal diagnostics, not as a proven cause of the slow run or a scientific failure. The partia | 只读终态、最终current行数/哈希、警告核验；取消前2299行更新为最终2302行，不是完整25fs。 |
| 4 | new | If a final 25 fs dt=0.01 fs comparison is still needed, submit a separately reviewed replacement/continuation after deciding whether to | 只读终态、最终current行数/哈希、警告核验；取消前2299行更新为最终2302行，不是完整25fs。 |

## D10 20260902-003659-rt-k-point-field-symmetry-development-ownership.md

处置：retain-pending。采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | new | This task/window owns the RT-TDDFT k-point field-symmetry reduction development direction. Scope starts from a conservative first versi | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 2 | refinement | Current formal source disables all k-point reduction for esolver_type == "tddft" by forcing symmetry = "-1"; the generic kvec_ibz_kpoin | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 3 | new | Reusable implementation assets already exist in K_Vectors::kstars/ibz_index and LCAO LibRI source/source_lcao/module_ri/module_exx_symm | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 4 | supersession | Next action for this window is a read-only source contract audit and minimal design for field-operation filtering, full k-star metadata | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 5 | supersession | Scope narrowed on 2026-09-02: the product is a project-exclusive, opt-in linear-response workflow/module, currently promising only Born | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 6 | refinement | When the module is disabled, existing ABACUS input semantics and generic TDDFT behavior must remain unchanged. A time-dependent envelop | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 7 | supersession | Packaging architecture remains to be approved. Recommended direction is an external/project workflow facade plus minimal in-core opt-in | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 8 | refinement | User approved the phase-1 symmetry boundary: reduce k points only with the unitary spatial subgroup that maps the structure, initial st | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 9 | refinement | Current RT-TDDFT uses esolver_type=tddft but enters time propagation through the outer calculation=md driver and md_nstep/estep_per_md, | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 10 | supersession | Initial production matrix is three Cartesian field directions times two time steps, six primary fixed-ion RT trajectories. Both time st | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 11 | supersession | The six trajectories should share one immutable converged ground-state artifact rather than repeat six ground-state SCFs. Preferred exe | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 12 | refinement | Existing init_wfc=file reads NAO coefficients, eigenvalues, and occupations and bypasses the normal initial eigensolve branch; init_chg | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 13 | supersession | The shared-SCF/six-trajectory/tensor-service workflow is deferred to a future plan. Current implementation scope is only two opt-in add | supersession：公共SCF/六轨迹工作流延期，当前只场参数与k约化两模块。 |
| 14 | refinement | The shifted-erf field will retain a direct-parameter entry and add an automatic entry based on band gap and spectral tolerance eta that | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 15 | refinement | Current code uses E_old(t)=amp*[erf(k(t-t0))+erf(k t0)]/2, so its asymptotic plateau is amp*(1-c) with c=erfc(k t0)/2. A plateau-normal | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 16 | supersession | Automatic Eg,eta -> k,c must receive the full time-step set used for convergence, or an identical precomputed field card, so paired run | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 17 | supersession | Legacy shifted-erf amplitude compatibility is no longer required for this testing-stage development. Update the field definition direct | supersession：用户取消legacy幅值兼容，当前开发amp=真实F；旧源码教程必须标版本。 |
| 18 | refinement | Do not encode a fixed two-step convergence set into the runtime field interface. The continuous direct specification should be time-ste | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 19 | supersession | Recommended convenience split: an external/project field-card selector takes Eg,eta plus the candidate time-step set and produces a fro | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 20 | supersession | Revised spectral policy: adding a later time step triggers advisory recomputation/reporting of its discrete spectrum, not a hard eta ga | supersession：新增运行步长仅advisory诊断，不自动重新优化物理场。 |
| 21 | new | Initial joint field optimization should include one fine anchor step of about 0.01 fs plus the two larger candidate production/extrapol | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 22 | refinement | For the endpoint-average stage, coarse sampling commonly adds sinc-like attenuation within the first Nyquist band, so its above-gap dis | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 23 | refinement | Keep the 0.01 fs anchor internal for now; do not expose separate anchor/production/selection step parameters. Automatic selection accep | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 24 | refinement | Independent RT inputs need no result dependency between them. Each automatic-mode INPUT repeats the same selection tuple (Eg,eta,h1,h2, | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 25 | new | To make repeated automatic resolution auditable without a workflow, print the resolved F,k,c,t0_fs, selection tuple, and a deterministi | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 26 | new | Development baseline selected on 2026-09-02: cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4, the current remote tip of origin/feature/td-proj | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 27 | supersession | An exploratory implementation branch feature/rt-field-symmetry-response-pbe was created directly from cadbc5ca2ced7f9f67c15aee62de24c28 | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 28 | supersession | The first symmetry slice deliberately stops at operation filtering: deleting RT k points is not yet scientifically closed because densi | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 29 | refinement | Focused exploratory checks on 2026-09-02 passed: shifted-erf C++ unit tests 7/7, field-symmetry C++ unit tests 3/3, field-selector Pyth | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 30 | supersession | Phase-1 Route A vertical slice is now connected on the exploratory branch: td_field_symmetry is opt-in; representative-k propagation is | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 31 | supersession | The connected path is fail-closed and deliberately narrow: LibRI-enabled/PBE build, calculation = md, fixed-ion md_nstep = 1, regular M | supersession：这是早期拒绝sHG的门控；后续测试树改为sHG并限制static-sewing，不能当当前已验收支持列表。 |
| 32 | refinement | After adding the calculation = md guard and full-DMK/EDMK layout checks, focused GNU C++ syntax checks for read_input_item_tddft.cpp, k | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 33 | refinement | Field-symmetry mode now disables legacy full-point-group charge/force/stress averaging when symmetry=1; the detected full space group i | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |
| 34 | refinement | Current output refreshes the ordered full-BZ DMR immediately before consuming DMK-derived current, so optional SCF DMR mixing cannot le | 采纳当前范围和冻结场策略；旧workflow/兼容性/未接通状态由后续条目替代。实际code gate与测试树随开发变化，保留pending。 |

## D11 20260902-193933-field-symmetry-review-baseline.md

处置：retain-pending。c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。

| 项 | 分类 | 候选内容摘要 | 证据/处置 |
|---|---|---|---|
| 1 | supersession | Review baseline pushed as branch feature/rt-field-symmetry-response-pbe at commit 1fc4eb8da545eca0cbd0f2193bb3c14422b4548a; remote orig | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 2 | refinement | tools/02_postprocessing/rt-tddft-tools/test_td_erf_field_selector.py passed 4 tests. git diff --check passed before commit; no full reb | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 3 | refinement | The branch remains exploratory and requires review before hybrid-gauge enablement; current code still has known endpoint EDM/DMR and di | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 4 | new | The remote branch advanced to c7606336cbac84f9ab50c2f25efea797dfa4a2dd; a Debug LCAO+LibRI binary built successfully with cmake --build | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 5 | new | A one-process PBE+sHG Si 2x2x2 current A/B smoke test reduced 8 full-BZ k points to 4 representatives with star sizes 1,4,1,2 and 8/48  | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 6 | refinement | Current equivalence is not closed. The initial energy and zero-field current agree, while finite-A energy/current diverge from output s | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 7 | conflict | First-nonzero-field matrix forensics at output step 2 verified the endpoint phase contract to 4.33680868994201774e-19 and R(k+A)=Rk+A t | conflict：旧overlap检验用了错误congruence；其测得失配不证明正确operator sewing失败。 |
| 8 | refinement | Direct full-BZ versus restored full-BZ DMK at the same point failed with max element error 2.87643809364087778e-5 and global relative F | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 9 | supersession | Diagnose operation-dependent AO sewing for symmetry operations 27 and 33, including fractional translation/return-lattice phase and ope | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 10 | conflict | Follow-up forensic output identifies operations 27 and 33 as nonsymmorphic atom swaps with return lattice (1/4,1/4,-3/4). Endpoint over | conflict：minus-A与额外fractional scalar归因由13–17撤回，禁止据此改生产q符号。 |
| 11 | refinement | Sweeping the actual DMK restoration argument k_rep + lambda A_end gives the best tested candidate at lambda=+0.5 (midpoint), but same-b | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 12 | refinement | The DMK gate remains closed. Next diagnosis must resolve the midpoint/endpoint state-frame transform for nonsymmorphic operations 27/33 | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 13 | supersession | The earlier interpretation of the M(k_rep-A_end) overlap pass as a metric-frame or missing-fractional-phase clue is superseded. contruc | supersession：正确operator congruence为M^T S_rep M*，密度转置另用M^dagger D^T M。 |
| 14 | refinement | The nonsymmorphic fractional translation is already present in the atom-dependent integer return lattice L=R tau+t_g-tau_rot and hence  | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 15 | refinement | The corrected finite-field operator gate now passes: using the physical-operator congruence M(k_rep+A_end)^T S_rep M(k_rep+A_end)^* giv | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 16 | refinement | An environment-gated independent full-BZ trajectory self-test reproduces the DMK failure without invoking reduced-k restoration: k-map  | refinement：full-BZ自身DMK也失败，不能定位为reduced restoration独有缺陷。 |
| 17 | supersession | The finite-A failure is no longer attributed to a missing fractional-translation scalar or to the reduced-to-full restoration alone. Be | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 18 | refinement | Left/mid/end full-BZ self-sewing at the first finite-field point shows midpoint DMK sewing is best but not exact: relative errors are 3 | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 19 | new | The reliable first-stage boundary is the subgroup whose hybrid-gauge AO-center sewing is time independent for the selected field direct | new：static-sewing是更小的临时实现子群，不是完整保场群目标已实现；需人的科学/设计验收。 |
| 20 | refinement | The production static-sewing subgroup closes the PBE+sHG fixed-ion DMK-to-DMR-to-current gate. A final compliant rerun used one MPI pro | refinement：本轮复算11点current及DMK与delta一致；只登记exploratory，不接受production措辞。 |
| 21 | refinement | Focused unit test ctest -R '^MODULE_CELL_SYMMETRY_field$' --output-on-failure passed 1/1 after adding the AO-center trajectory-compatib | c760远端及final14原始数组核验；早期sewing解释撤回；full群与静态子群分开。源码未提交、结果文档落后和EDMK/force未闭合，保留pending。 |
| 22 | new | Work paused at user request. Tomorrow: refresh result-document numbers to the final 14-thread rerun, inspect the uncommitted diff and r | new：尊重原任务暂停；本审计不修改、提交或推送其源码，不重跑科学测试。 |
