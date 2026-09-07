# 当前研究状态

更新时间：2026-09-07（统一审计；125只读SSH超时，未刷新调度终态）

## 已确定

- HSE/sHG 输入密度相位根因和 MoS₂ current1 正交漂移根因继续成立。
- full-band Löwdin 是强诊断/稳定性方案，分布式实现与旧实现数值等价；但它不再被视为未经限制的最终物理方案。
- 当前主算法方向是 **occupied-only + 精确 sHG 中点相位 + endpoint-H/S 一致性**。
- 吸收谱旧“full-band Löwdin 与 native 重合”结论已撤回，因为运行实际未使用 Löwdin binary。
- 正确的 occupied-only beta7 吸收谱 Jobs 48278–48281 已完成；在四个 dt、25 fs MoS₂ 输入下与 legacy/native 仅有约 `1e-10` 相对差异。
- AlP 长时失败是约30小时后最后 BLACS process column 的匿名堆快速增长并耗尽节点；真实 metric 的 isolated PZHEEVD replay 到11M调用仍稳定，因此 eigensolver-only call-count leak 不是充分解释。
- `J` 与 `dP/dt` 的波形高度一致，但严格单位下 AlP约有6.7%、MoS₂约有5%幅值差；目前不采用统一缩放因子，也不修改 current 单位。
- WS₂ 1.00–1.50 V/Å 正场结果只作强场诊断，不能作为微扰电导率；低场 `±E`、零场与频率扫描尚在闭合。
- 项目记忆入口已固定为 `work/research-ledger/`，不再随正式源码工作树切换分支而失效。
- beta7 绝缘体稳定版的正式运行基线为 `d862dd86693234f7e3bbf51e2961cbaa44702fb3`；125 二进制与原 INPUT 哈希已登记。远端集成分支后来推进到其直接子提交 `8c887b6f6e1185201b7d5c0e4eaab66683a6910b`，不得把可变分支 tip 与已运行 commit 混写。
- beta7 HSE/LibRI 有两层 density/history frame 缺陷，另有 cached-left EXX 缺项（C-036）。固定离子修复 `d742e1ca8a96c79951a69d8af4ede1631d2b250e` 和 phase-map fallback `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063` 已核对GitHub；这不代表科学验证完成。49171初始化报不识别HSE，49263/49282已取消；当前49283运行中，尚无完整科学结果。
- AlP dual-restart 长时 A/B 已完成：提高 checkpoint 文本精度没有消除主方向接缝或后期 Jx 毛刺，但把 Jy/Jz 对称性噪声压低约 2000 倍。该结论只适用于旧生成场 A 时间层版本；下一步需在 corrected-A 谱系上从初态保存/恢复完整传播状态。
- WS₂ 48330–48334支持2.80–2.84 eV宽峰区；48332/48422的`.05 fs`偶响应为`209.41 µA·Å/V²`，零场/幅值/步长仍未闭合。48423只有5 fs；49028已取消，最终电流文件2302行，不是25 fs完整控制。内存分配/起始电荷警告不等于OOM或科学失败（C-037）。
- HfO₂ erf 力轨迹 48419 已完成。正确端点为 `q=2*MDSTEP`；全程原点约束拟合与零点到最后5步割线仅差约 0.1–0.2%，不支持 Born 电荷在该轨迹中大幅变化。近零场或平台上的局部 `ΔF/ΔE` 因分母过小而不适合作为严格零场值。
- MoS₂ 投影验证 Jobs 48784–48790 均已完成。固定 `k=1.64637176 fs^-1`、`dt=.01 fs` 的 `1e3/2e3/4e3 V/m` 电流、Berry 极化和平台力呈干净线性，Born 力约为 `Z*_yy(Mo,S,S)=(-0.84689,0.42345,0.42344)`；但 `1e3 V/m` 的投影激发数低于零场数值泄漏，尚不可分辨。
- Job 48790 不能作为历史 absorption-equivalent slow reference：本批 fast/slow 均使用 `c=1e-3`，有限左截断造成高频泄漏；恢复历史 `t0=7.5236 fs`、`k=.4575 fs^-1`、`c=5.64267e-7` 后，权重比才回到原推导附近。
- 从 `F:\Codex-transfer\abacus-zstar-project` 导入的 681 个文件已逐路径/大小核对；它们是无顶层 `.git` 的迁移工作资产，不是正式源码版本或 Git 谱系。根 `AGENTS.md` 的唯一同名冲突未被覆盖。
- MoS₂ 49118–49120、49188和49191均已核验COMPLETED。既有结果支持继续调查平台振荡，但小场投影仍未分辨；本轮不把保存的汇总自动升级成独立原始数据重算。相关delta的剩余校准/版本链仍pending。
- 电场定义入口为 `studies/field-design/README.md`；优化只用端点平均stage谱 $G_h^S$，FOH仅诊断。`k≈.250303E_g,c≈1e-4`只是工程起点。新开发分支将amp解释为真实平台，旧输入换算不得跨版本套用。
- 无投影active-mask提交 `5e619d3a76041ad3fd6bcfc5b32150ca41f07843` 已推送核对、ZIP核验且现存专项测试11+4通过；治理全局依赖/文档警告仍保留，不是科学运行放行。
- 对称性分支远端为 `c7606336cbac84f9ab50c2f25efea797dfa4a2dd`；当前工作树有用户未提交改动。Si静态-sewing子群8→5 k点的现存14线程数据复算DMK/电流到舍入误差（C-038），但完整保场群、EDMK/力、Berry、HSE、多MPI和移动离子均未闭合，不作为正式科学版本。
- 对称性开发已到本地`747e9d26...`上的dirty候选树：HfO₂ PBEsol同binary五步full/reduced已将电流、rho和分项/总力闭合到舍入量级（C-042），canonical恢复短A/B也显示明显时间收益（C-043）。两者均只是固定离子、单MPI、Debug探索证据，不升级为发行或通用speedup。
- MoS₂本地匹配场尾测试支持：同`k=.4575`时`c=.01`相对`.001`显著放大平台振荡，但平台均值只变约0.005–0.014%。按DeltaPy、Mo/S Fy、Jy分别估计，当前工作区间为`1e-4 <= c <= 1e-3`；S力/J将下一个直接检验推向`c=1e-4`，现在不是收敛证书（C-040/C-041）。
- WS₂ SG15/user-W-2f本地cell-relax明确收敛，primitive PyATB精扫在2.76 eV给出25.73164 uA/V²（C-044）。直接SLURM Job49451上次见PENDING；本轮SSH超时，不猜终态，不宣称TD科学结果。
- 系统测试矩阵现将一个场扫组织为多平台单任务；只有固定物理的`h,h/2,h/4`且`R->4`才给二阶外推。这是方案与验收规则，不授权新计算（C-045）。

## 当前最重要的下一步

1. 用同一脚本闭合47955/47995/48050。MoS₂ k12–k24已有分析且本轮复现：斜率0.95264→0.94388，幅值差未消失；下一步是物理时间轴、积分/微分与dt联合验收，不重复“下载k20/k24”。
2. WS₂下一步需决定是否做SG15/基组单频交叉验证，以及是否补完整25 fs与匹配负场；未授权新计算。论文轨道参数线索尚需原文核验，不能自动替换资源。
3. 等49283终态后检查真实SCF/TD和Nexc输出；同时闭合constant-A/矩阵回归及构建身份。模板取冻结8×8 patched输入，不能把47393正式Job输入当成截图的sHG案例。
4. corrected-A 谱系从 fresh 初态保存/恢复完整传播状态，并保留短 uninterrupted overlap；不再重复只增加 checkpoint 小数位的长跑。
5. 对 HfO₂ 做可分辨的低幅 `±E` 中心差分以获得严格零场 Born 电荷；现有单条 erf 极端尾部只用于方法与时间层诊断。
6. 对 AlP OOM 做成本受控的 full-`norm_psi/evolve_psi` 长 replay或阶段分配归因；不再重复 eigensolver-only replay。
7. MoS₂不再等待49118–49120；coherence范数已确认近似与`N_exc`重复，下一步是同frame速度算符的`Jdiag+Jcoh`闭合，不再只增加一个标量范数。
8. 先写多台阶J/P、多材料弱场Z/chi及高阶响应的完整方案供老师审阅，再分阶段测试；少量台阶的误差校准只是待验证方案，不是统一乘法修正。
9. 若要继续场尾标定，用同k=.55、dt=.1 fs直接测`c=1e-4`，逐项看S1/S2 Fy与Jy；本审计未授权运行。
10. 恢复125连接后先只读核对49451终态和产物完整性；外部TZDP结果需先导入INPUT/KPT/J/P/E与哈希，再判定k收敛归因。

## 新任务最小上下文

本轮逐条分类185项delta；安全合并与保留队列分开，见[9月3日审计](audits/2026-09-03-unified-project-memory-audit.md)。缺记录、未闭合科学解释和未提交测试树不能用推测清队列。中央账本更新不修改源码工作树或科学作业。

补审结论：HfO₂截断通过不代表时间步通过，`.05/.10 fs`曲线外推仍有11.42%归一残差（C-034）。HfO₂投影小残差未校准，不是严格激发上界（C-035）。用户放弃三个缺失记录marker并确认归属修复；其余三份历史已分类，具体未决科学问题由AUDIT_GAPS跟踪。详见 [历史补审](audits/2026-08-31-history-followup-audit.md)。

1. 先读本文件；只按当前问题检索 `CLAIMS.md` 或 `AUDIT_GAPS.md`。
2. 查运行身份用 `RUNS.tsv`；查源码用 `VERSION_LINEAGE.md`。
3. 不从历史对话直接复制结论；对话只用于发现候选证据。
4. 新测试先归入 `TEST_FAMILIES.md`，尽量复用现有分析脚本与参数矩阵。
5. 未核实的信息写“未核实”，不要补猜。
6. 单个任务的新持久变化先写 `.project-memory.yaml` 配置的 E 盘外部 pending 队列；只有统一同步任务更新主总账，已处理 delta 才可归档进仓库。
7. 稳定账本位于 `work/research-ledger/`；不要从当前源码 checkout 的分支猜测账本是否存在。
8. 根目录迁移的 `abacus zstar` 资产没有顶层 Git 身份；复用其中源码、INPUT 或结果前必须重新核对 provenance，不能据目录名推断正式版本。
