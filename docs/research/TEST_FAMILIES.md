# 测试族

| ID | 目的 | 固定量 | 主要变量 | 主要判据 | 可复用资产 |
|---|---|---|---|---|---|
| TF-HFX-PHASE | 验证 HSE/sHG 输入密度相位 | 结构、场、k 网格、时长 | old/patched | 原始 Pa/Pb 漂移、NaN/Inf | root-cause report、6×6/8×8 A/B |
| TF-MOS2-RAMP | 诊断 MoS₂ ramp 后平台电流 | k=12×12×1、约25 fs | propagator、dt=.05/.08 fs | shift/peak、J–dP/dt | `analysis/mos2_bigdt_25fs_20260728` |
| TF-ABS-MOS2 | 比较激发态吸收谱 | k=8×8×1、约25 fs、z impulse | dt、Endpoint-S、Endpoint-A | Jz、Im epsilon | `analysis/mos2_excitation_absorption_20260731` |
| TF-HHG-MOS2 | 比较非线性高频响应 | 63 fs、dt=.02 fs | 场强、正交处理 | J/P RMS、H3/H5/H7/H9 | `results/hhg_alp_20260801` |
| TF-ALP-DT | AlP 单台阶时间步收敛 | k=8³、50 fs、42 bands | dt=.01/.02/.04/.08 fs | 45–50 fs shift、J–dP/dt | `results/hhg_alp_20260801` |
| TF-ALP-NBANDS | 检查空带数代理效应 | k=8³、50 fs | nbands=32/42、dt | J/P RMS、NRMSE | `results/alp_single_n32_fixedocc_analysis_20260802` |
| TF-LOWDIN-MPI | 验证分布式 Löwdin 等价与性能 | 相同 INPUT/源码意图 | rank-0/distributed、MPI×OMP | RMS、峰值比、耗时 | Run registry、并行汇报材料 |
| TF-OCC-MID | 验证 occupied-only 与时间层一致性 | AlP、dt=.02 fs | midphase、endpoint-H/S、k=8³/10³ | 正交、J/P/能量定量 A/B | beta7 provenance、Runs 47955/47995/48050 |
| TF-HFX-CURRENT2 | 定位 HSE current2 偏置 | 同一 HSE A/B 输出 | observable/晶胞映射 | Jx–dPx/dt、cell mapping | HFX 源码审计与 full-run 输出 |
