---
id: 20260907-144904-submit-mos2-hse-k-point-sweep
project: abacus-periodic-current-debug
created_at: '2026-09-07T14:49:04+08:00'
base_ledger_commit: a740d2a7c651ae98b313bb70947f026179fdf79c
status: merged
source_session: unrecorded
title: Submit MoS2 HSE k-point sweep
---
- [repro] Submitted two independent MoS2 HSE TD runs from frozen Job 49283 baseline with only KPT changed to 12x12x1 and 16x16x1; runtime `slurm_125_abacus_td_hse_phase_map_fallback_db1e8ef4d6_20260902`, source HEAD `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063`, binary SHA-256 `7eb01d06fd222a3d939888a4d048c0c1c5bdc9287077f33fec90bc3b7fcea57a`.
- [evidence] KPT variants were submitted with scheduler IDs 49497 (12x12x1) and 49498 (16x16x1), both initially `PD (Priority)` on SLURM 125; remote run directories are `/public/home/hlx/zya/work/MoS2_HSE_frame_repair_validation/mos2_hse_common_frame_nexc_d742e1ca8_k12121/run_001` and `_k16161/run_001`. Formal INPUT/STRU hashes remain `499681ece8014cde1caf702ae6f0786c4e66e929141be9059983fab0fb55aeee` and `6ae494a365c8aa283be07fc6a110e66a816049cf702688df471b063f95b057cc`; KPT hashes are `05a733a9c1d13b4fe7c347c8db5c6d5b72ed5dbf37a24302e53d451562c01c1b` and `b20feb4a0f2d86014761755eb4a25faaaed6eeaf989850ab108065add11a9e73`.
- [repro] Both jobs use `td_dt=0.04 fs`, 614 steps (24.56 fs), x-directed field, and `out_td_projection_freq=10` for sparse Nexc output; resource config was restored from the verified baseline and has SHA-256 `a0306f18e67d1ae54e23282aa33371a050066247254c18f6caac0a4d13b6389a`.
- [handoff] Scientific validity and Nexc/current/polarization results remain pending until the two runs reach terminal state and outputs are collected; GitHub remote SHA verification was unavailable in this turn because HTTPS 443 timed out.
