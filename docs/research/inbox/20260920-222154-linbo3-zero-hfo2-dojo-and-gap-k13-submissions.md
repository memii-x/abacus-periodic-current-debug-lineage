---
id: 20260920-222154-linbo3-zero-hfo2-dojo-and-gap-k13-submissions
project: abacus-periodic-current-debug
created_at: '2026-09-20T22:21:54+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: unrecorded
title: LiNbO3 zero HfO2 Dojo and GaP k13 submissions
---

- [evidence] Three explicitly authorized submissions succeeded on 125 and were `PENDING (Priority)` at the verification boundary: LiNbO3 zero-field job `53531`, HfO2 historical Dojo +x job `53532`, and GaP +x k13 job `53533`. Remote case root: `/public/home/hlx/zya/work/Systematic_RT_systematic-test/td-rt-20260917-gapmin02-mpi4/`.
- [repro] All three use registered runtime `slurm_125_abacus_td_berry_opt_2693557_20260915` and binary SHA-256 `68628e3ee19b547299fdaa0a10885b303ba5269b23a33200c663634edb025526`. Remote INPUT SHA-256: LiNbO3 `1f39f066945a902b1683bb44f7f8b6a0d412de99f5d7639aa6083586524d5595`; HfO2 Dojo `f869cd9567a8720c9597fc7d34f7d636f172b823471bfdd20f9cae55042f54cf`; GaP k13 `ced34c60904dfed5f9d0d3198f1aeef5bf69f6c6865f587c7cc7f159fe381dd5`.
- [decision] HfO2 is a resource-combination validation: current HfO2 +x/PBEsol/13x13x9/2MPIx16OMP/0.02 fs settings are unchanged, while resources are `Hf.upf`, `O.upf`, `Hf_gga_9au_100Ry_6s3p3d2f1g.orb`, and `O_gga_9au_100Ry_2s2p1d.orb`, all verified on 125 by SHA-256. GaP is a k-point-only refinement from 10x10x10 to 13x13x13; LiNbO3 is an explicitly authorized zero-field control.
- [handoff] Do not infer scientific validity from the pending state. After completion, collect the three run outputs by job ID and compare only within matched source/binary/input identities; local receipts and metadata are in the three case directories under `submissions/`.
- [evidence] Terminal scheduler states: `53531` LiNbO3 zero-field `COMPLETED` in `03:57:38` on `cu08`; `53532` HfO2 Dojo +x `COMPLETED` in `02:46:52` on `cu07`; `53533` GaP k13 `FAILED` in `00:01:26` on `cu07`, exit `1:0`. Evidence: scheduler history and remote `job.*.out`/`OUT.*` logs.
- [decision] Classify GaP `53533` as a k-mesh/active-occupation-threshold interaction, not an OOM or scheduler failure: `hamilt2rho_single` reports no occupied band after initial SCF because `td_occupation_threshold=1e-3` is applied to weighted occupations; `2/2197=9.10e-4` for k13 is below the threshold, while k10 gives `2/1000=2e-3`. No retry was submitted.
- [evidence] Completed-run raw outputs were downloaded to `data/systematic-rt-20260921/` and the bundled TDDFT loader/plotter plus project MD-force parser generated 18 figures and `analysis/systematic-rt-20260921/summary.json` for LiNbO3 zero-field and HfO2 Dojo +x. LiNbO3 zero-field uses an in-memory zero E control for plotting because ABACUS correctly emitted no `efield_*.txt` file.
- [handoff] If GaP k13 is retried, choose and authorize a threshold change explicitly (a value below `9.10e-4`, e.g. `1e-4`, would retain the occupied bands); do not alter or resubmit automatically from this diagnosis.
- [decision] User-authorized threshold correction: record that `td_occupation_threshold` is currently applied to k-point-weighted occupations (`wg`), while the intended conceptual threshold was an O(1) band occupation guard. This explains the k13 failure at `1e-3`; use `1e-4` for the isolated GaP k13 rerun. This is a case-level validation setting, not yet a universal source-default fix.
