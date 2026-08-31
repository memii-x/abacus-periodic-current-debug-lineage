---
id: 20260828-222055-ws2-2-80ev-dt-and-matched-field-results
project: abacus-periodic-current-debug
created_at: '2026-08-28T22:20:55+08:00'
base_ledger_commit: 784324e61b63f3ddea450b9d12479df882e46310
status: merged
source_session: unrecorded
title: WS2 2.80eV dt and matched-field results
---

- [evidence] WS2 Job 48422 (`-E`, 0.05 fs) and Job 48423 (`+E`, nominal 0.01 fs) both resolve as Slurm `COMPLETED`, exit `0:0`. Downloaded `current_tot.txt`, `efield_0.txt`, Berry polarization and STRU to `results/ws2_2p80_dt_and_pm_20260828/download_current/`.
- [decision] The matched 2.80 eV +/-E pair at 0.05 fs supports an even-current estimate `3.31118644e-7` a.u. using the last five complete rising and falling field-zero cycles. With `Lz=20.1455922 Angstrom`, this gives `sigma^yyy = 209.41 microA Angstrom/V2`; phase-origin half-difference is `2.48e-9` a.u. Evidence: `results/ws2_2p80_dt_and_pm_20260828/tables/summary.json` and `figures/jy_even_cycle_averages.png`.
- [conflict] Job 48423 is not a 25 fs dt=.01 control despite `td_tend=2500`: inherited `estep_per_md=500` and `md_nstep=1` limited it to 500 electronic steps / 5.00 fs, with 501 current records. It cannot establish 25 fs time-step convergence. A corrected derived input needs `td_dt=.01`, `estep_per_md=2500`, `md_nstep=1`, and `td_tend=2500` (plus unchanged physical field). Evidence: saved INPUT and `results/ws2_2p80_dt_and_pm_20260828/tables/summary.json`.
- [evidence] On only the valid shared 0.01--5.00 fs interval, the .01/.05 positive-field Jy maximum difference is `1.7717e-6` a.u. (4.48% of .05 peak), RMS `1.1058e-6` a.u.; this is short-window evidence only and not a late-time shift-current convergence result. Evidence: `figures/jy_positive_dt_difference.png`.
- [evidence] Restricting the matched +/-E 0.05 fs pair to the first 5 fs and averaging only four complete field-zero-to-zero optical-cycle windows gives an even (DC) current `6.68655e-8` a.u., or `sigma^yyy = 42.29 microA Angstrom/V2` with the same `Lz` conversion. The rising/falling phase-origin half-difference is `1.73462e-8` a.u. (about 26% of the mean), so this is an early transient estimate rather than a converged plateau. Evidence: `results/ws2_2p80_dt_and_pm_20260828/tables/summary.json`.
- [repro] Submitted the corrected 25 fs positive-field 2.80 eV `dt=.01 fs` control as RT Studio Job/Run `w2p80_E0p027449_pos_dt001_25fs_r1`, Slurm `49028`, remote directory `/public/home/hlx/zya/work/WS2/w2p80_E0p027449_pos_dt001_25fs_r1`. It clones Job 48423 and changes only `estep_per_md: 500 -> 2500`; `td_dt=.01 fs`, `td_tend=2500`, field, 24x24x1 KPT, 100 Ry cutoff, 64 MPI x 1 OpenMP, and beta7 endpoint-H/S Runtime `slurm_125_abacus_beta7_occMid_endpointHS_da4918481_20260804` are preserved. Scheduler verified it as `PD (Resources)` immediately after submission. Candidate INPUT SHA-256: `538cf8df94b13de08b75f83be64e5fde7b9e649a6a5014f2af0df80e28806d36`.
