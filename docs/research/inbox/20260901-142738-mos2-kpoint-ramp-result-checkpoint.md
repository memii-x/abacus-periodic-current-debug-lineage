---
id: 20260901-142738-mos2-kpoint-ramp-result-checkpoint
project: abacus-periodic-current-debug
created_at: '2026-09-01T14:27:38+08:00'
base_ledger_commit: 12ce3571c7e69c764e619f621ea846d09b4d56bf
status: merged
source_session: 01a01f8d-c5c0-7891-bcd3-6e9bf2487c68
title: MoS2 kpoint ramp result checkpoint
---

- [evidence] Jobs 49118/49119/49120 completed with exit 0:0 on host 125; elapsed 00:25:50, 00:17:24, and 00:50:51. Evidence: `sacct` snapshot and `results/mos2_kpoint_ramp_validation_20260831`.
- [evidence] New 24x24x1 small-field runs and 12x12x1 baselines were analyzed with the bundled current/Berry loaders and project MD force parser. Plateau force response is approximately `(-0.8460, +0.4230, +0.4230)` eV/A per (V/A) for 24x24x1; k-mesh change is about 0.1%, while dt=0.02 increases force oscillation amplitude but leaves the plateau mean nearly unchanged.
- [evidence] Same-frame projection postprocessing completed for all six cases. Small-field `N_exc` is about `7.75e-11` (12x12x1) and `8.01e-11` (24x24x1) at 3.52 fs; max TD orthogonality error is `3.47e-6`. Historical slow-ramp `N_exc` is about `5.45e-7` at 15.04 fs. Evidence: remote `td_projection_analysis/td_excitation_total.csv` and local copies.
- [decision] The 24x24x1 mesh changes force/current little (current full-curve RMS difference below 0.1% of the reference peak; force plateau difference about 0.1%), so the dominant visible small-field late-time noise is not explained by in-plane k sampling alone. Berry pointwise/final values remain more noise-sensitive than platform averages.
- [decision] The historical slow ramp and the `c=1e-3` ramp reach 99% field at about 11.12 fs and 8.37 fs respectively. After aligning at the 99% point, normalized current and polarization agree to about `1.3e-2` and `1.3e-4` RMS relative to the reference peak; the unaligned pulse difference is primarily the intended time shift.
- [handoff] Projection values are leakage diagnostics only: this batch has no same-length zero-field control on each mesh, so it cannot establish an absolute excitation signal. Next useful control is a matched zero-field run or an E^2 scaling series before interpreting the 1e-11 small-field values.
- [repro] Reproducible analysis script and figures: `results/mos2_kpoint_ramp_validation_20260831/analyze_results.py`, `analysis/metrics.json`, `analysis/README.md`; generated with `E:\Program\anaconda3\python.exe` and bundled `tddft-polarization` plotter functions.
- [evidence] Existing 12x12x1 amplitude/zero controls were reanalyzed without new runs. Across `1e3/2e3/4e3 V/m`, platform force peak-to-peak scales as `E^1.0025`, current peak-to-peak as `E^1.0000005`, and Berry-polarization peak-to-peak as `E^0.944`. The zero-field/E=1e3 peak-to-peak ratios are about `1.64e-3` for force, `4.58e-5` for current, and `0.192` for Berry polarization. Evidence: `results/mos2_kpoint_ramp_validation_20260831/raw_controls`.
- [decision] The force/current platform oscillations are not consistent with an absolute numerical floor: they are coherent and essentially linear in field while the zero-field signal is tiny. Berry polarization is much closer to its numerical/printing floor and needs a stronger diagnostic field or broad averaging.
- [learning] A preliminary tail spectrum places the shared fast-field F/J/P feature near a 1.2 fs period, but the fast run has only 1.20 fs after E reaches 99%, so that frequency is window-limited and not yet a measurement. The historical slow run has about 3.93 fs of plateau and shows roughly 2 fs content in J/P/Mo force and 1 fs content in S force, compatible with electronic interband timescales but not sufficient to prove a physical origin.
- [handoff] Recommended staged diagnosis: first run identical short inputs on `b1d3027`, `5e619d3`, and existing `de6c49f` to isolate active-mask/projection-version effects; then extend the plateau to at least 8 fs after E99 and compare fixed-field fast/slow k plus zero and +/-E controls; add `dt=.005/.01/.02` only if version and field-shape tests remain ambiguous.
