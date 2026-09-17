---
id: 20260917-012209-systematic-rt-p1-submission-and-mpi-layout
project: abacus-periodic-current-debug
created_at: '2026-09-17T01:22:09+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: unrecorded
title: systematic RT P1 submission and MPI layout
---

- [decision] The systematic RT package now uses the PBE/TZDP path-sampled minimum gap minus 0.2 eV for field-builder shape selection; HfO2 uses the user-fixed 4.7 eV record minus 0.2 eV. Evidence: `analysis/systematic_band_pyatb_20260916_gap_summary.md` and regenerated `submissions/systematic-rt-td-inputs-20260916/manifest.json`.
- [repro] Bulk cases use 4 MPI x 16 OMP; MoS2 and HfO2 retain 2 MPI x 16 OMP half-node layout. The regenerated bundle passed local and remote `BUNDLE_SHA256SUMS` verification. Evidence: `submissions/systematic-rt-td-inputs-20260916/SUBMISSION_RECEIPT.md`.
- [evidence] P1 only was submitted to 125 at remote root `/public/home/hlx/zya/work/Systematic_RT_systematic-test/td-rt-20260917-gapmin02-mpi4/`: jobs 51933-51951 for 19 unique cases. P2 (18 linear 1e7 V/m plus 7 zero controls) was staged but not submitted. Initial states: HfO2/MoS2 jobs running; remaining P1 jobs pending. Evidence: the submission receipt and Slurm snapshot recorded there.
