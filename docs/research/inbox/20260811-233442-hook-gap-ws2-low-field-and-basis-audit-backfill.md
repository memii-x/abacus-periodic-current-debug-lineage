---
id: 20260811-233442-hook-gap-ws2-low-field-and-basis-audit-backfill
project: abacus-periodic-current-debug
created_at: '2026-08-11T23:34:42+08:00'
base_ledger_commit: 28ae01a680ba3cb04f19038a8d01c0ec7a781f3c
status: merged
source_session: 019fe233-ef48-7112-8825-a31527d5ce8f
title: Hook gap WS2 low-field and basis audit backfill
---

- [evidence] PyATB eta-only control Job 48283 completed with `occ_band=13`, `eta=0.05 eV`, `domega=0.01 eV`, and 600x600x1 grid. Its `yyy` maximum is about `26.56 microampere/V^2` near 2.82 eV, equivalent to about `535 microampere-Angstrom/V^2` using `Lz=20.14559354 Angstrom`; at 2.80 eV it is about `499 microampere-Angstrom/V^2`. Evidence: Slurm 48283, remote project `/public/home/hlx/zya/work/WS2/pyatb`, and `results/ws2_shift_current_sweep_20260810/EXTERNAL_SUBMISSION_RECEIPT.md`.
- [evidence] Running low-field Jobs 48284/48285 at 2.80 eV and `+/-0.0274492 V/Angstrom` reached a common 15.75 fs snapshot. Phase-balanced even-current averaging gives `1.70175e-7 a.u.` and a provisional `sigma_yyy=107.62 microampere-Angstrom/V^2`; the zero-field Job 48286 has peak `|Jy|` only about `4.7e-15 a.u.`, excluding zero-field background as the source of the remaining RT/PyATB gap. This is a provisional running-job result, not a terminal value. Evidence: `results/ws2_shift_current_lowfield_snapshot_20260811/tables/snapshot_summary.tsv` and `figures/jy_even_cycle_averages_snapshot.png`.
- [decision] Use a staged frequency scan: phase-balanced single `+E` trajectories are sufficient for locating the peak because the completed 2.75-eV pair gives +E and -E cycle means within about 4.2% of each other and each within about 2% of the even component. After the peak is located, add `-E` only at the peak and adjacent shoulders for the final even-response estimate; do not infer conductivity from a single phase window.
- [learning] Official ABACUS W orbital options were identity-checked. SG15 DZP provides `W_gga_10au_100Ry_4s2p2d2f1g.orb`; the official no-g, 2f alternative is Dojo-NC-FR TZDP `W_gga_10au_100Ry_6s3p3d2f.orb` (SHA-256 `5b949687d86badf93794042a211d098d64dfdced3b308ff9662fa0dca7fc6110`). No official `4s2p2d2f` no-g W orbital was found. The selected first scan instead retains the smaller Dojo-NC-FR DZP family at 10 au/100 Ry; SG15 and Dojo orbitals must remain paired with their own pseudopotential families.
