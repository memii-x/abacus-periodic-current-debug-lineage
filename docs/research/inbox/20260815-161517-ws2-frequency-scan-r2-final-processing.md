---
id: 20260815-161517-ws2-frequency-scan-r2-final-processing
project: abacus-periodic-current-debug
created_at: '2026-08-15T16:15:17+08:00'
base_ledger_commit: 49591bd65cb75dd80362bb69f5379fe1314db898
status: merged
source_session: unrecorded
title: WS2 frequency scan r2 final processing
---

- [evidence] WS2 corrected positive-field frequency-scan Jobs 48330--48334 all resolve from Slurm `sacct` as `COMPLETED` with exit code `0:0`; each current file has 501 rows and the common field/current analysis window is 0.05--25.00 fs with 500 samples. Evidence: RT Studio queue-status receipts on 2026-08-15 and `results/ws2_frequency_scan_r2_20260815/data/`.
- [repro] Extracted y-current with both rising- and falling-zero full-cycle windows, combining each origin's last five complete cycles. The sampled phase-balanced positive-field means at 2.72/2.76/2.80/2.84/2.88 eV are `1.32484e-7`, `2.62484e-7`, `3.25152e-7`, `3.05400e-7`, and `2.05516e-7` a.u. Evidence: `results/ws2_frequency_scan_r2_20260815/analyze_frequency_scan.py` and `tables/frequency_scan_summary.tsv`.
- [decision] The positive-field scan supports a broad peak region near 2.80--2.84 eV, with the largest sampled locator at 2.80 eV. The derived 205.64 microA Angstrom/V2 value at 2.80 eV remains only a positive-field sigma proxy because odd-order response is not removed; a final shift conductivity still requires matched negative-field data at the selected frequency. Basis: `results/ws2_frequency_scan_r2_20260815/RESULTS_SUMMARY.md` and `figures/frequency_scan_peak_locator.png`.
- [repro] Submitted a 2.80 eV positive-field time-step check as RT Studio Job `w2p80_E0p027449_pos_dt001_r1`, Slurm 48423: `td_dt=0.01 fs`, `td_tend=2500`, 25 fs, `td_gauss_amp=+0.0274492 V/Angstrom`, y direction, 100 Ry, 64 MPI x 1 OMP, beta7 Runtime `da4918481`. INPUT SHA-256 `693dfd50c171ca79735c7b8017906008ca504fee3b95f3798e7e1cf76e039408`; initial verified scheduler state `R` on `cu10`.
- [repro] Submitted the matched 2.80 eV negative-field reference as RT Studio Job `w2p80_E0p027449_neg_dt005_r1`, Slurm 48422: `td_dt=0.05 fs`, `td_tend=500`, 25 fs, `td_gauss_amp=-0.0274492 V/Angstrom`, with all other scientific/runtime/layout parameters inherited from Job 48332. INPUT SHA-256 `dba6233952f0d82d967a7560641ae70d2b15bef0928ad433526276dec03b05ef`; initial verified scheduler state `R` on `cu09`.
