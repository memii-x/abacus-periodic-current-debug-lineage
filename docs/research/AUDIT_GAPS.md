# 审计缺口与待办

按优先级排序：

1. **闭合 occupied-midphase / endpoint-H/S 主线。** Runs 47955、47995、48050 仍缺同一脚本的 J、P、能量和正交指标 A/B；长时 48234/48235/48273/48274 提供了新证据，但不能替代这三个同条件控制。
2. **完成 MoS₂ k 收敛。** Jobs 48338–48341 均已 `COMPLETED 0:0`；现有报告只覆盖 k12/k16，必须下载并用同脚本处理 k20/k24 后再判断约5% `J`–`dP/dt` 幅值差是否随 k 收敛。
3. **闭合 WS₂ 低场/频率扫描。** 48283–48288 已完成；修正扫描 48330–48332 已完成、48333–48334 在本轮审计时仍运行。待全部终态后统一做 cycle-average、零场扣除和峰位分析，再决定负场肩点。
4. **定位 AlP OOM 的 full-path 分配点。** eigensolver-only 11M 负控已排除简单 call-count 泄漏；48375/48376 只证明100k full-`norm_psi` replay稳定。下一步需按投影成本做带2 GiB/rank stop的长 replay或阶段分配归因。
5. **完成双精度 restart 长时 A/B。** 48368 正在生产共同 checkpoint，48370–48372 为 afterok 链；须核对两分支读入路径、第一步 jump、长时 current/频谱与 uninterrupted control。
6. **严格解释 `J`–`dP/dt` 幅值差。** 当前 AlP约0.933、MoS₂约0.95，不是统一常数。需联合 k、dt、积分/差分和 current/Berry convention 收敛，禁止提前改单位或应用拟合修正。
7. **修复吸收谱历史身份并保留边界。** occupied-only 对 native 的四 dt A/B 已闭合；旧 `download_old/*_r6` 仍不是 full-band Löwdin。若需 full-band 吸收谱结论，仍要用已核验 binary 重跑。
8. **后处理 Endpoint-A-only 47736/47737。** 运行完成，尚缺与 native 同 dt 的 Jz 和 Im epsilon 差异统计。
9. **设计 HFX current2 最小 A/B。** 仅改变 `cell_nearest` 映射与 A 相位次序，验证 C-013；完成前保持 hypothesis。
10. **修复 RT Studio 资源与生命周期边界。** 首批 48316–48320 因轨道路径渲染失败；derived-r2 可工作，但 clean-rerun 仍受 legacy `job_id` 阻塞，提交成功后 Run snapshot 必须原子持久化。

任何新结论若命中上述缺口，必须在 CLAIMS 中保持 `provisional` 或 `hypothesis`。
