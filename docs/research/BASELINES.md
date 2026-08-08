# 历史基线

## B-20260727

截至 2026-07-27 的共同上下文，以以下材料为准：

1. `E:/agent projects/codex/abacus代码检查/results/root_cause_report/ABACUS_RT_HSE_HFX_INPUT_PHASE_ROOT_CAUSE.md`：HSE/sHG 输入密度 HFX 相位根因与 6×6、8×8 A/B。
2. `E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流调试工作交接_20260725.md`：早期源码谱系、二进制、时间层和交接边界。
3. `E:/agent projects/codex/abacus代码检查/ABACUS_周期体系电流bug调试阶段总结_20260727.md`：current1 平台漂移、Endpoint-S、full-band Löwdin 与正式 MoS₂ 运行。
4. 阶段汇报 PPT v7：叙事索引，不作为原始证据；SHA-256 `9D73A148CF150FEBA17EAC3C62378D95322FA8196A499238CFEF47C093B8C0DA`。

## 基线已确认的核心结果

- HSE/sHG 输入密度 HFX 相位修复使 8×8 完整平台期 `Pa` 漂移约缩小 1974 倍、`Pb` 约 36 倍；传播健康判据应看原始 `Pa/Pb`，不是只看投影量。
- MoS₂ current1 平台偏置的主要数值来源是非正交基传播中的正交性漂移。Endpoint-S 仅有限改善，full-band Löwdin 将平台 shift 从 `-2.2729e-8` 降至 `-1.3416e-10`，改善约 99.41%。
- 基线 full-band Löwdin 正式源码 `2cab0f7cff3ea80300a9e5629fde7407318bfc83`；二进制 SHA-256 `fcb6ab042926884888183dab9c38d27c1652f3d061eb9d9f5c6cd07a34eb1329`。

所有后续任务只登记相对 B-20260727 的 `NEW / REPLICATION / VARIANT / CORRECTION / CONTRADICTION`。
