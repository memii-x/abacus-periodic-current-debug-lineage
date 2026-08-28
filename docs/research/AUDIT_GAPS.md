# 审计缺口与待办

按优先级排序：

1. **闭合 occupied-midphase / endpoint-H/S 主线。** Runs 47955、47995、48050 仍缺同一脚本的 J、P、能量和正交指标 A/B；长时 48234/48235/48273/48274 提供了新证据，但不能替代这三个同条件控制。
2. **完成 MoS₂ k 收敛。** Jobs 48338–48341 均已 `COMPLETED 0:0`；现有报告只覆盖 k12/k16，必须下载并用同脚本处理 k20/k24 后再判断约5% `J`–`dP/dt` 幅值差是否随 k 收敛。
3. **闭合 WS₂ 低场/频率扫描。** 48330–48334 已全部完成并定位 2.80–2.84 eV 宽峰；匹配 2.80 eV 负场 48422 与 `.01 fs` 正场 48423 也已完成。待统一做 phase-balanced `±E`、零场处理与 `.05/.01 fs` 时间步比较，再决定负场肩点。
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
14. **闭合 MoS₂ excitation projection。** Jobs 48784–48790 的电流、Berry 极化和力已线性，但 `1e3 V/m` 投影 excess 低于零场 leakage；48790 又因 `c=1e-3` 不是历史 conservative-cutoff slow reference。需按 I-025 补一个可分辨受控族。
15. **约束迁移 `abacus zstar` 资产身份。** 根目录导入快照无顶层 `.git`，只完成路径/大小迁移核验；其中源码、输入或结果若要进入正式结论，必须单独恢复 Git、哈希和运行 provenance。

任何新结论若命中上述缺口，必须在 CLAIMS 中保持 `provisional` 或 `hypothesis`。
