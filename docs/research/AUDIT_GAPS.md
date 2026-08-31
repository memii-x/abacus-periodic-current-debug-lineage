# 审计缺口与待办

按优先级排序：

1. **闭合 occupied-midphase / endpoint-H/S 主线。** Runs 47955、47995、48050 仍缺同一脚本的 J、P、能量和正交指标 A/B；长时 48234/48235/48273/48274 提供了新证据，但不能替代这三个同条件控制。
2. **闭合 MoS₂ k/dt与严格时间轴验收。** 8月31日补审已复现k12–k24全部产物，撤销“k20/k24尚未处理”的旧待办。比例0.95264→0.94388未趋近1；当前只能排除“加密到k24即可消除幅值差”。旧脚本的500样本标签0.05–25 fs与物理初态对齐仍需统一，严格积分/微分和dt联合验收保持open；见C-033。
3. **闭合 WS₂ 低场/频率扫描。** C-031已有匹配正负场晚期估计209.41；48423被排除为25 fs控制（仅5 fs）。49028当前RUNNING；待完整输出后比较正场步长，偶响应仍需负场、匹配零场和幅值控制。
4. **定位 AlP OOM 的 full-path 分配点。** eigensolver-only 11M 负控已排除简单 call-count 泄漏；48375/48376 只证明100k full-`norm_psi` replay稳定。下一步需按投影成本做带2 GiB/rank stop的长 replay或阶段分配归因。
5. **恢复完整 TD 传播状态。** dual-precision 48368/48371/48372 已完成并排除“仅提高文本精度即可消除主接缝”。下一步须在 corrected-A 谱系 fresh 起算，保存前一层波函数、H/S、时间层与场相位等完整状态，并保留短 uninterrupted overlap。
6. **严格解释 `J`–`dP/dt` 幅值差。** 当前 AlP约0.933、MoS₂约0.95，不是统一常数。需联合 k、dt、积分/差分和 current/Berry convention 收敛，禁止提前改单位或应用拟合修正。
7. **修复吸收谱历史身份并保留边界。** occupied-only 对 native 的四 dt A/B 已闭合；旧 `download_old/*_r6` 仍不是 full-band Löwdin。若需 full-band 吸收谱结论，仍要用已核验 binary 重跑。
8. **后处理 Endpoint-A-only 47736/47737。** 运行完成，尚缺与 native 同 dt 的 Jz 和 Im epsilon 差异统计。
9. **设计 HFX current2 最小 A/B。** 仅改变 `cell_nearest` 映射与 A 相位次序，验证 C-013；完成前保持 hypothesis。
10. **修复 RT Studio 资源与生命周期边界。** 首批 48316–48320 因轨道路径渲染失败；derived-r2 可工作，但 clean-rerun 仍受 legacy `job_id` 阻塞，提交成功后 Run snapshot 必须原子持久化。
11. **修复 HSE/LibRI density 与 HFX history frame。** 已确认 direct input phase 和 mixer history 两层缺陷；正式补丁须在 ordinary `P0` frame 保留 predictor，并通过 constant-A、线性 ramp、短频点和长窗 density/HFX observables。
12. **闭合 HfO₂ 严格零场 Born 电荷。** 48419 只支持全程近线性与稳定平台割线；极端小场局部斜率不可分辨。需同一初态的可分辨 `±E` 中心差分、零场漂移和偶残差。
13. **实现 hard-event 双侧 Hamiltonian cache。** 现有单 `H_q` cache 不能同时表示到达区间的 `H_q^-` 与离开区间的 `H_q^+`；修复前硬切换端点及 restart side 保持 open。
14. **闭合 MoS₂ excitation projection。** 原小场excess低于零场leakage。49118–49120已提交但仍排队；新k网格及15.04 fs慢场均缺匹配零场，不能把原零场直接借用后声称严格激发数。当前优先诊断k采样/ramp，不新增本轮作业。
15. **约束迁移 `abacus zstar` 资产身份。** 根目录导入快照无顶层 `.git`，只完成路径/大小迁移核验；其中源码、输入或结果若要进入正式结论，必须单独恢复 Git、哈希和运行 provenance。
16. **限定草案传播时长公式。** `studies/field-design/README.md` §1 的 `estep_per_md*(md_nstep-1)` 及“md_nstep=1只得初态”未限定版本，与da491谱系WS₂ 48422/48423的实际输出不符。只采纳本轮核验的场指标定义，不把该时长公式推广；逐版本以INPUT、源码循环和输出端点闭合。
17. **会话覆盖阻塞已处置。** 用户明确放弃三个无transcript marker，并确认任务归属修复；不冒充独立验证。三个有记录任务的136条去重历史final已分成19组，证据、排除及未决项见 `audits/2026-08-31-history-followup-audit.md`。在推送核对后清理本批marker/delta；科学缺口转入具体条目，不再把整个会话列为未审计。
18. **保留待整理历史资产。** 两个f086缓存含 `b7ddf1a1ad8fa55570458cafd4f394817fe2a92e`；`.tmp/lowdin-metric-capture-20260811/metric-capture.incremental.bundle` 实测SHA-256为 `8bce41c37a1bcb12a53123817a1962b774b185866a48e8ea4f5de7b0047e8e1b`。本轮未证明远端覆盖，不能整目录删除。迁移到 `submissions/hfo2_e003_dt_sweep_20260817/legacy_staging/INPUT_dt015` 的输入现为first-order，不得冒充原始基准dt015。

19. **HfO₂历史精度与原始证据边界。** C-034已复现`.05/.10 fs`曲线外推仍有11.42%峰值归一残差，不能用比值外推认证电流收敛；c1e-4截断通过不是时间步通过。48743–46的投影缺匹配零场/E²控制，残差不能当真实激发或严格上界。48442/48443原始MD_dump/efield尚未在本轮目标资产树匹配，旧CSV不能替代原始重算；部分力扫描只下载过力/场，缺本地完整log。逐文件身份见历史input manifest；需要复用相应结论时先补只读证据，不自动重跑。

任何新结论若命中仍开放的上述缺口，必须在 CLAIMS 中保持 `provisional` 或 `hypothesis`。
