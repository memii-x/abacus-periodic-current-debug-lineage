---
id: 20260907-200153-ws2-job49451-provisional-period-average
project: abacus-periodic-current-debug
created_at: '2026-09-07T20:01:53+08:00'
base_ledger_commit: a740d2a7c651ae98b313bb70947f026179fdf79c
status: merged
source_session: 019fe233-ef48-7112-8825-a31527d5ce8f
title: WS2 Job49451 provisional period average
---

- [evidence] Job 49451 (WS2 SG15/user-W 2.76 eV, +0.0274492 V/Å, dt=0.05 fs) was still RUNNING at 15.4 fs; period averaging used `td_gauss_freq=0.667365 fs^-1`, 30 samples = 1.5 fs. Evidence: `results/ws2_sg15_4x4_w2p76_E0p027449_pos_dt005_25fs_r1/current_snapshot_20260907/period_block_averages_y_20260907.tsv`.
- [evidence] Excluding the first 1.5 fs turn-on block, the nine available period blocks give provisional `Jy=1.4728e-7` current-density a.u.; conversion with `Lz=20.1456 Å` gives `sigma≈93.1 μA·Å/V²` and with `Lx=12.7115 Å` gives `I≈0.892 μA`. The last five blocks give only `Jy=4.13e-8`, `sigma≈26.1 μA·Å/V²`, `I≈0.250 μA`, so no stable plateau is established.
- [evidence] Phase-locked integration between actual field zero crossings is the preferred period-average check: 9 complete cycles are available. For the last 5 cycles, rising-zero windows give `Jy=3.1669e-10` a.u. (`I=0.0019 μA`, `sigma=0.20 μA·Å/V²`), falling-zero windows give `Jy=3.2223e-7` a.u. (`I=1.952 μA`, `sigma=203.8 μA·Å/V²`), and the phase-balanced mean is `Jy=1.6128e-7` a.u. (`I=0.977 μA`, `sigma=102.0 μA·Å/V²`). The large phase-origin mismatch (about `102 μA·Å/V²` half-difference) means no stable single-field DC value is established; the earlier fixed 30-sample block values are only a diagnostic.
- [repro] Reusable procedure/script: `results/ws2_sg15_4x4_w2p76_E0p027449_pos_dt005_25fs_r1/current_snapshot_20260907/period_average_ws2.py`; it writes the period-average table and figures in the same snapshot directory.
- [handoff] Do not promote the single-`+E` value to a final shift conductivity. Job 49451 needs the completed 25 fs trajectory and a matched `-E` run for the even component `[J(+E)+J(-E)]/2`; current period-average scatter remains large.
- [evidence] Job 49451 finished `COMPLETED`, exit `0:0`, with 500 field/current samples through 25.0 fs. Phase-locked last-five-cycle averages are `Jy=2.8596e-7` (rising) and `2.6542e-7` (falling) a.u.; their positive-field phase-balanced mean is `2.7569e-7` a.u., converting to `I=1.670 μA` and `sigma=174.35 μA·Å/V²`. Evidence: `current_snapshot_20260909/tables/summary.json` and `cycle_averages_y.tsv`.
- [decision] The completed SG15/user-W result is still below the earlier Dojo 2.80 eV matched-±E result (`209.41 μA·Å/V²`, `J≈3.3112e-7` a.u.) but only by about 17%, not by a factor of two; SG15 raw peak is `3.9799e-5` a.u. versus the Dojo 2.80 eV positive reference `4.0395e-5` a.u. This comparison remains cross-frequency and cross-pseudopotential/orbital, so it is diagnostic rather than a final attribution.
- [repro] Final analysis artifacts: `current_snapshot_20260909/analyze_final.py`, `figures/jy_final_with_field_20260909.png`, `figures/jy_cycle_averages_20260909.png`, and `tables/summary.json`.
- [handoff] A matched negative-field SG15/user-W run is still required before calling `174 μA·Å/V²` the final shift conductivity; the current result is a positive-field estimate with small rising/falling phase mismatch (`6.5 μA·Å/V²` half-difference).
