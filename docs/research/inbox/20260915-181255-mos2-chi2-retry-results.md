---
id: 20260915-181255-mos2-chi2-retry-results
project: abacus-periodic-current-debug
created_at: '2026-09-15T18:12:55+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: 01a057c8-c22c-7e50-8ab0-7cd7e11799a9
title: mos2-chi2-retry-results
---

- [evidence] 125 retry Jobs 49899--49903 all have `COMPLETED 0:0`, complete 45.76 fs observable outputs, and a verified retry receipt: 49899/49900 are HSE exact-coordinate `.02/.04 fs`, 49901/49902 PBE exact-coordinate `.02/.04 fs`, and 49903 PBE raw-coordinate `.02 fs`. HSE writes `current_tot_comm.txt` (`out_current=2`); PBE writes `current_tot.txt` (`out_current=1`), so the two current definitions are not used for a direct functional comparison.
- [evidence] Builder-defined 0.60 fs platform windows give HSE $\chi^{(2)}_{yxx}$ origin fits `-6.249/-6.292 pm/V` for `.02/.04 fs`; its four pointwise values remain within about 2.3%. PBE first three platform values give `4.752/4.840 pm/V`, but the fourth has strong $P_y/J_y$ oscillation and shifts a four-stage fit to `3.794/3.969 pm/V`. This is a useful positive-field screening result, not final $\chi^{(2)}$: it lacks matched $-E$/zero-field isolation and a three-step time-order closure.
- [evidence] Exact versus raw coordinate PBE `.02 fs` changes $P_y$ by at most `2.49e-9 C/m2` (`0.012%` of peak), below the observed platform oscillation; coordinate truncation is not the main source of this dataset's transverse variation. All five force trajectories contain 287 frames over 45.76 fs; final longitudinal force changes are order `5.6e-2--6.5e-2 eV/Angstrom` on Mo, confirming this is a strong nonlinear-field test rather than a weak-field Born-charge extraction.
- [repro] Local read-only archive and analysis are at `results/mos2-chiyxx-multistep-20x20-49899-49903/`; `raw-observables.tar.gz` SHA-256 `F899651A625DFB8D361D0B702EF19FD85E06A79E093C5968A5CA7A18F463CF1F`, with `render_observable_plots.py`, `analyze_platform_statistics.py`, figures, JSON and CSV. The direct scalar `N_exc` file is absent: only `eig_occ.txt`, projection reference matrices and `td_projection_snapshots.dat` were emitted, so an $N_{exc}(t)$ curve still needs a defined postprocess rather than being inferred from the field metadata.
