---
id: 20260917-215423-mos2-tenfold-field-local-control
project: abacus-periodic-current-debug
created_at: '2026-09-17T21:54:23+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: 01a0a52d-de9f-7e01-8c25-25788e691a90
title: MoS2 tenfold field local control
---

- [repro] Tenfold field control for the completed local MoS2 pseudopotential run: Mo `Mo_ONCV_PBE-1.2.upf`, S `S_ONCV_PBE-1.0.upf`, same TZDP orbitals, 24x24x1 K mesh, frozen structure, `td_dt=0.02 fs`, `td_tend=720`, `md_nstep=145`, and `2 MPI x 7 OMP`. Case: `submissions/mos2-pseudopotential-comparison-20260917/mo_pbe12_s_pbe10_field1e6/`.
- [evidence] The only physical input change is `td_error_amp=1e-4 V/Angstrom` (`1e6 V/m`) with the same `td_error_k`, physical `td_error_t0`, and `+x` direction as the `1e5 V/m` control. Local run started at 2026-09-17 21:53:25 +08:00; raw output target: `data/mos2-pseudopotential-comparison-20260917/mo_pbe12_s_pbe10_field1e6/`.
- [handoff] After completion, compare current, Berry polarization, and force traces against the 1e5 V/m control, checking both signal scaling and high-frequency residual amplitude.
- [evidence] The run completed with exit code 0 at 2026-09-17 23:03:18 +08:00; output contains 721 current points, 720 field points, 721 Berry samples, and 145 force frames. Analysis artifacts: `analysis/mos2-field-strength-control-20260917/REPORT.md` and `analysis/mos2-field-strength-control-20260917/metrics.json`.
- [decision] The +x current scales linearly: high/low peak ratio `9.9999993`, and after dividing the high-field current by 10 the full-window difference is `2.28e-5` of the low-field peak; its high-frequency RMS is also unchanged (`1.8160e-13` versus `1.8158e-13`). The x polarization main response is close to linear (peak ratio `9.9639`, scaled full-window difference `0.466%`), but its Savitzky-Golay residual after division by 10 is about one tenth of the low-field residual. This supports a field-scaled current ripple and a possibly field-independent Berry-polarization ripple; source attribution remains open pending `J=dP/dt`, time-step, and ramp controls.
