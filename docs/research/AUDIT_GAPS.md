# 审计缺口与待办

按优先级排序：

1. **分析 Runs 47955、47995、48050。** 三者已由 Run registry 确认 `COMPLETED 0:0`，但缺统一的 J、P、能量、正交误差与 k 收敛报告。这是判断 occupied-only + endpoint-H/S 是否成为新参考路线的关键。
2. **修复吸收谱数据身份。** 旧 `download_old/*_r6` 不是 Löwdin。保留数据但必须重命名/标注为 native replication；若要比较 full-band Löwdin，需用已核验 binary 重新提交受控任务。
3. **后处理 Endpoint-A-only 47736/47737。** 运行完成，尚缺与 native 同 dt 的 Jz 和 Im epsilon 差异统计。
4. **补齐正式 Run 身份。** 若未来把 107 长时或部分 125 运行用于论文结论，需补 binary SHA-256、完整 INPUT SHA-256 和远端结果目录校验。
5. **设计 HFX current2 最小 A/B。** 仅改变 `cell_nearest` 映射与 A 相位次序，验证 C-013；在完成前保持 hypothesis。
6. **真正 occupied-only 强场/长时 A/B。** n32 代理不能替代，应与 legacy、Endpoint-S、full-band Löwdin在相同 INPUT 下比较。
7. **服务器实时状态。** 本轮统一审计以持久化 registry/provenance 为准，没有重新登录 107/125/235 检查当前文件是否仍在。

任何新结论若命中上述缺口，必须在 CLAIMS 中保持 `provisional` 或 `hypothesis`。
