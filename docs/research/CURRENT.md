# 当前研究状态

更新时间：2026-08-31（历史补审；新作业快照11:16、历史作业快照12:06–12:17 +08:00）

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
- beta7 HSE/LibRI 路径已确认存在两层 frame 缺陷：端点密度以 `A_mid` 去相位，以及 `Mix_DMk_2D` 在去相位前混合左右端点历史。探索性三步长 A/B 显示一致的一阶缺陷模态；正式修复必须先把各源密度带回共同普通 `P0` frame，再保留 predictor 混合，不能简单 reset mixer。
- AlP dual-restart 长时 A/B 已完成：提高 checkpoint 文本精度没有消除主方向接缝或后期 Jx 毛刺，但把 Jy/Jz 对称性噪声压低约 2000 倍。该结论只适用于旧生成场 A 时间层版本；下一步需在 corrected-A 谱系上从初态保存/恢复完整传播状态。
- WS₂ 48330–48334 正场频率扫描支持 2.80–2.84 eV 宽峰区。48332/48422 的 `.05 fs` 匹配正负场晚期偶响应给出 `209.41 µA·Å/V²`，仍缺匹配零场、幅值和步长收敛。48423 虽已完成，却只覆盖 5 fs，不能作 25 fs 对照；修正后的 49028 当前 RUNNING。
- HfO₂ erf 力轨迹 48419 已完成。正确端点为 `q=2*MDSTEP`；全程原点约束拟合与零点到最后5步割线仅差约 0.1–0.2%，不支持 Born 电荷在该轨迹中大幅变化。近零场或平台上的局部 `ΔF/ΔE` 因分母过小而不适合作为严格零场值。
- MoS₂ 投影验证 Jobs 48784–48790 均已完成。固定 `k=1.64637176 fs^-1`、`dt=.01 fs` 的 `1e3/2e3/4e3 V/m` 电流、Berry 极化和平台力呈干净线性，Born 力约为 `Z*_yy(Mo,S,S)=(-0.84689,0.42345,0.42344)`；但 `1e3 V/m` 的投影激发数低于零场数值泄漏，尚不可分辨。
- Job 48790 不能作为历史 absorption-equivalent slow reference：本批 fast/slow 均使用 `c=1e-3`，有限左截断造成高频泄漏；恢复历史 `t0=7.5236 fs`、`k=.4575 fs^-1`、`c=5.64267e-7` 后，权重比才回到原推导附近。
- 从 `F:\Codex-transfer\abacus-zstar-project` 导入的 681 个文件已逐路径/大小核对；它们是无顶层 `.git` 的迁移工作资产，不是正式源码版本或 Git 谱系。根 `AGENTS.md` 的唯一同名冲突未被覆盖。
- MoS₂ 49118/49119（24×24×1、`.01/.02 fs`）和 49120（恢复历史 `c≈5.64267e-7` 慢场）已在此前任务获授权提交，本轮仅核验为 PENDING (Priority)。INPUT、binary、source 身份已登记，不代表已获得结果。
- 电场统一定义入口已迁到项目根下 `studies/field-design/README.md`。已采纳 `c/q1/首区间误差`、full/causal/FOH 谱、`I2/W2/W3/投影泄漏` 的区分；草案的传播步数公式必须按源码版本核对，不能跨版本套用。

## 当前最重要的下一步

1. 用同一脚本闭合47955/47995/48050。MoS₂ k12–k24已有分析且本轮复现：斜率0.95264→0.94388，幅值差未消失；下一步是物理时间轴、积分/微分与dt联合验收，不重复“下载k20/k24”。
2. 等待 WS₂ 49028 完成后核对真实 25 fs 输出，再比较正场 `.05/.01 fs`；偶响应步长收敛还需匹配负场，最终值仍需零场/幅值控制。不得将 48423 延拓到 25 fs。
3. 在正式分支实现 HSE density/HFX history 的共同 `P0` frame 契约；先做 constant-A、线性 ramp 和一个频点短验证，再考虑长时 HSE。
4. corrected-A 谱系从 fresh 初态保存/恢复完整传播状态，并保留短 uninterrupted overlap；不再重复只增加 checkpoint 小数位的长跑。
5. 对 HfO₂ 做可分辨的低幅 `±E` 中心差分以获得严格零场 Born 电荷；现有单条 erf 极端尾部只用于方法与时间层诊断。
6. 对 AlP OOM 做成本受控的 full-`norm_psi/evolve_psi` 长 replay或阶段分配归因；不再重复 eigensolver-only replay。
7. 等待 MoS₂ 49118–49120，分开比较面内 k 采样和 ramp 截断。当前三组没有各自匹配的零场/时长控制，投影只作诊断；两步长不能自行证明二阶。

## 新任务最小上下文

补审结论：HfO₂截断通过不代表时间步通过，`.05/.10 fs`曲线外推仍有11.42%归一残差（C-034）。HfO₂投影小残差未校准，不是严格激发上界（C-035）。用户放弃三个缺失记录marker并确认归属修复；其余三份历史已分类，具体未决科学问题由AUDIT_GAPS跟踪。详见 [历史补审](audits/2026-08-31-history-followup-audit.md)。

1. 先读本文件；只按当前问题检索 `CLAIMS.md` 或 `AUDIT_GAPS.md`。
2. 查运行身份用 `RUNS.tsv`；查源码用 `VERSION_LINEAGE.md`。
3. 不从历史对话直接复制结论；对话只用于发现候选证据。
4. 新测试先归入 `TEST_FAMILIES.md`，尽量复用现有分析脚本与参数矩阵。
5. 未核实的信息写“未核实”，不要补猜。
6. 单个任务的新持久变化先写 `.project-memory.yaml` 配置的 E 盘外部 pending 队列；只有统一同步任务更新主总账，已处理 delta 才可归档进仓库。
7. 稳定账本位于 `work/research-ledger/`；不要从当前源码 checkout 的分支猜测账本是否存在。
8. 根目录迁移的 `abacus zstar` 资产没有顶层 Git 身份；复用其中源码、INPUT 或结果前必须重新核对 provenance，不能据目录名推断正式版本。
