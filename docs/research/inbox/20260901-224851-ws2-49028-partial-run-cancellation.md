---
id: 20260901-224851-ws2-49028-partial-run-cancellation
project: abacus-periodic-current-debug
created_at: '2026-09-01T22:48:51+08:00'
base_ledger_commit: 12ce3571c7e69c764e619f621ea846d09b4d56bf
status: merged
source_session: 019fe233-ef48-7112-8825-a31527d5ce8f
title: WS2 49028 partial run cancellation
---

- [evidence] WS2 2.80 eV positive-field `dt=0.01 fs`, 25 fs Run Job 49028 was explicitly cancelled on host 125 after reaching 2299/2500 output rows (22.99 fs); `sacct -X` reports `CANCELLED by 32029`, exit `0:0`, workdir `/public/home/hlx/zya/work/WS2/w2p80_E0p027449_pos_dt001_25fs_r1`. The partial `current_tot.txt` and `efield_0.txt` were preserved.
- [evidence] At cancellation, `running_md.log` had no `fatal`, `abort`, `out of memory`, `segmentation`, or `NaN` matches. It contained six `Memory Allocation Warning` messages, including a largest reported `ORB::Jl(x)` allocation of about 829.7 MB; `warning.log` repeatedly reported a tiny negative/imaginary starting charge (`neg=-1.8769e-4`, `ima=3.2642e-9`) followed by charge normalization.
- [decision] The two warning families are treated as nonfatal diagnostics, not as a proven cause of the slow run or a scientific failure. The partial positive-field cycle average is not a final shift-current conductivity because the 0.01 fs negative-field partner is absent.
- [handoff] If a final 25 fs `dt=0.01 fs` comparison is still needed, submit a separately reviewed replacement/continuation after deciding whether to address the allocation warnings; do not infer a complete trajectory from Job 49028.
