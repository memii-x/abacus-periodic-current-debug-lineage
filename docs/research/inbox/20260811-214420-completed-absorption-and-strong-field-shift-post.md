---
id: 20260811-214420-completed-absorption-and-strong-field-shift-post
project: abacus-periodic-current-debug
created_at: '2026-08-11T21:44:20+08:00'
base_ledger_commit: 28ae01a680ba3cb04f19038a8d01c0ec7a781f3c
status: merged
source_session: unrecorded
title: completed absorption and strong-field shift postprocessing
---

- [evidence] MoS2 occupied-only beta7 Jobs 48278-48281 completed and reproduce their mapped legacy/native Jobs 47722-47725 at all four dt values: relative maximum current differences are 3.50e-11 to 6.82e-10 and relative maximum absorption differences are 8.05e-11 to 5.91e-10. Evidence: `analysis/mos2_occ_only_absorption_20260811/RESULTS_SUMMARY.md` and `tables/legacy_vs_occ_only_metrics.tsv`.
- [decision] Occupied-only beta7 propagation does not produce a detectable absorption-spectrum change under the tested 25 fs MoS2 inputs; the visible absorption variation remains the known time-step dependence, not the occupied-only route. Basis: Jobs 48278-48281 versus 47722-47725.
- [evidence] Full 25 fs WS2 strong-field Jobs 48249-48251 give late-cycle means -1.4135e-5, -3.5401e-5, and -7.2524e-5 a.u. at 1.00, 1.25, and 1.50 V/Angstrom. A free-intercept quadratic fit gives sigma=-22.39 microampere Angstrom/V^2 and B=3.47e-5 a.u.; forcing the fit through the origin gives -13.04 microampere Angstrom/V^2. Evidence: `results/ws2_shift_current_full_20260811/RESULTS_SUMMARY.md` and `tables/quadratic_fit.tsv`.
- [decision] The completed strong-field trajectories confirm that the previous partial result was not only a truncation artifact, but the large intercept and fit-form dependence exclude these three fields as a reliable perturbative conductivity benchmark. They remain a strong-field diagnostic pending low-field +/-E and zero-field completion.
- [repro] Reusable postprocessing scripts and figures are under `analysis/mos2_occ_only_absorption_20260811` and `results/ws2_shift_current_full_20260811`; both use the installed TDDFT loaders/plotter, and absorption uses ABACUS official `plot_absorption.py`.
