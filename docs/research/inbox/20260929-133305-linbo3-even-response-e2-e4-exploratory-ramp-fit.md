---
schema_version: 2
id: 20260929-133305-linbo3-even-response-e2-e4-exploratory-ramp-fit
project: abacus-periodic-current-debug
created_at: '2026-09-29T13:33:05+08:00'
base_ledger_commit: db1406d353088f311601993ab5433fe5dfe14e04
status: merged
source_session: 01a0c837-5a57-7823-901d-d453fdfb587f
title: LiNbO3 even response E2 E4 exploratory ramp fit
topic: systematic-rt-validation
---

- [evidence] @current Exploratory even-polarization fit for LiNbO3 PBEsol+Dojo runs 53756/53757 with matched zero 53758, fitting `$P_{z,even}/epsilon_0=chi2*E_z^2+chi4*E_z^4$` on the saved shifted-erf ramp. The 10–90% window gives chi2=74.154 pm/V and quartic contribution +6.759 pm/V at 0.1 V/angstrom; 10–99% gives 76.734 pm/V and +2.087 pm/V. Late/plateau windows reverse the quartic sign; plateau design condition number is 379. Residual lag-1 correlation in 10–99% fit is 0.999, so the reduction in residual is not independent-sample evidence. Retain as exploratory only; no static coefficient separation or experimental correction claim. Evidence: `analysis/linbo3-sg15-dojo-field-zero-20260929/nonlinear-parity/quartic-fit/README.md`, `summary.json`, and `chi_eff_vs_amplitude.png`; script `fit_even_quartic.py`.
