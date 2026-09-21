---
id: 20260917-211040-mos2-pseudopotential-mopbe12-local-run
project: abacus-periodic-current-debug
created_at: '2026-09-17T21:10:40+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: 01a0a52d-de9f-7e01-8c25-25788e691a90
title: MoS2 pseudopotential MoPBE12 local run
---

- [repro] Local full MoS2 pseudopotential control prepared from `submissions/systematic-rt-td-inputs-20260916/MoS2_E1e5_x`; only Mo is `Mo_ONCV_PBE-1.2.upf`, while S remains `S_ONCV_PBE-1.0.upf`. Case files: `submissions/mos2-pseudopotential-comparison-20260917/mo_pbe12_s_pbe10/`.
- [evidence] Run completed with exit code 0 at 2026-09-17 21:08:45 +08:00; 721 current rows, 721 Berry samples, and 145 force frames were produced. Comparison report and metrics: `analysis/mos2-pseudopotential-comparison-20260917/REPORT.md` and `analysis/mos2-pseudopotential-comparison-20260917/metrics.json`.
- [decision] Treat the comparison as strong agreement for the principal +x response, not as a pure pseudopotential attribution: `Jx` and `Px` differ by about `3.74e-7` and `5.22e-7` of baseline maxima, while `Jz` and `Fz` differ by about `0.245%` and `0.209%`; `Jy`/`Fy` are near numerical floor. Basis: `analysis/mos2-pseudopotential-comparison-20260917/REPORT.md`.
- [evidence] Run started locally with `td_dt=0.02 fs`, `td_tend=720`, `md_nstep=145`, `estep_per_md=5`, `md_dumpfreq=1`, `+x=1e5 V/m`, 24x24x1 K mesh, TZDP orbitals, and 2 MPI x 7 OMP. Raw output: `data/mos2-pseudopotential-comparison-20260917/mo_pbe12_s_pbe10/`; binary SHA-256 `20761c44fa1fa3c17ff581312dadc7e25b46fef167e80ed17ae01d4b7b8e3e3e`.
