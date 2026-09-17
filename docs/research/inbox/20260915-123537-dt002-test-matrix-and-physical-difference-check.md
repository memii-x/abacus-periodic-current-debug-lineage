---
id: 20260915-123537-dt002-test-matrix-and-physical-difference-check
project: abacus-periodic-current-debug
created_at: '2026-09-15T12:35:37+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: 01a08960-1074-7b53-8e1a-ac8b3d4a41d0
title: dt002-test-matrix-and-physical-difference-check
---

- [evidence] Local workbook `C:\Users\15425\Desktop\副本测试任务.xlsx` was copied to `E:\agent projects\codex\abacus代码检查\outputs\20260915副本测试任务\副本测试任务_dt002_no_extrapolation.xlsx`; rows marked 必要 / 要 / try were retained, 不必要 rows removed from the populated matrix, and every retained task now states `Δt = 0.02 fs` with no timestep extrapolation. Source was left untouched; output SHA-256 is `8D58AC02FCEF5CE5A2BE74A6F084F234810A9805B6CAAACAE874CB2B67BE115F`.
- [evidence] Same-grid `.01/.02 fs` physical-response check: MoS₂ 12×12×1 plateau force-derived Z* changes about 0.19–0.21%, platform P about 0.070%, and current peak about 0.289%; HfO₂ 1e3 V/m k=1.8–2.0 pair changes about 0.06–3.0% across Zyy components, 4.1–4.8% in epsilon, and 3.9–4.0% in current waveform RMS. Sources: `results/mos2_kpoint_ramp_validation_20260831/analysis/metrics.json` and `results/hfo2_e1e3_k_scan_projection_results/{force_current_berry_summary.csv,dt001_dt002_comparison.csv}`. Berry raw-curve ~92% RMS is quantization/near-zero scale dominated, not a physical fit-error estimate.
