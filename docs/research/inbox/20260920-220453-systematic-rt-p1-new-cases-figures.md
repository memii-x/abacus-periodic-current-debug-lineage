---
id: 20260920-220453-systematic-rt-p1-new-cases-figures
project: abacus-periodic-current-debug
created_at: '2026-09-20T22:04:53+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: 01a0a52d-de9f-7e01-8c25-25788e691a90
title: systematic-rt-p1 new cases figures
---

- [evidence] 125/Slurm reports `COMPLETED 0:0` for LiNbO3 jobs 51948--51950, NaCl job 51951, and GaP k12 jobs 51995--51997; remote output contains current, field, Berry log, force dump, and scheduler logs. Evidence: `submissions/systematic-rt-td-inputs-20260916/SUBMISSION_RECEIPT.md`, `submissions/gap-k12-validation-20260918/SUBMISSION_RECEIPT.json`, remote bases `td-rt-20260917-gapmin02-mpi4` and `td-rt-20260918-gapmin02-k12-mpi4`.
- [evidence] Downloaded the analysis-required raw files to canonical `data/systematic-rt-p1-20260917/{LiNbO3_E1e5_{x,y,z},NaCl_E1e5_x,GaP_E1e5_{x,y,z}_k12}` and generated 7 new 9-figure folders under `analysis/systematic-rt-p1-20260917/figures`; the unified index now records 17 cases and 153 figures. Evidence: `analysis/systematic-rt-p1-20260917/COMPLETED_CASES.md`, `completed_cases_summary.json`.
- [repro] Extended `analysis/systematic-rt-p1-20260917/plot_completed_cases.py` with jobs 51948--51951 and 51995--51997; figures use the existing Berry branch-unwrapping, TDDFT data loader, current/polarization plotter, and force-dump parser. Evidence: script and generated case summary.
- [decision] Keep old GaP 10x10x10 figures and new GaP 12x12x12 figures as separate folders; do not overwrite the old k-mesh result. Basis/functional/field remain PBE/TZDP, 1e5 V/m, with 0.02 fs electronic step and 0.1 fs force sampling.
