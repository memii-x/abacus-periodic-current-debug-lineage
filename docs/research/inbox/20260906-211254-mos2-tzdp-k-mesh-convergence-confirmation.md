---
id: 20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation
project: abacus-periodic-current-debug
created_at: '2026-09-06T21:12:54+08:00'
base_ledger_commit: f6746c22cbfcfaa9a6b6d255c585963d911ba1c6
status: merged
source_session: 01a06546-019f-74b1-b035-85e60924924a
title: MoS2 TZDP k-mesh convergence confirmation
---

- [evidence] User-reported external TZDP data at `dt=0.1 fs`: `12x12x1`, field `k=0.4255`, has peak current about `4.89e-5 C m^-2 fs^-1` and plateau-offset magnitude about `9.4e-7 C m^-2 fs^-1` (about `1.92%` of the peak); the matched TZDP `24x24x1` platform current is nearly zero and `J` nearly agrees with `dP/dt`, with only a small amplitude difference. Evidence: source session `01a06546-019f-74b1-b035-85e60924924a`; external files are not yet present in this project.
- [decision] The enlarged TZDP `12x12x1` platform offset is attributed to Brillouin-zone spatial discretization rather than degradation from the TZDP orbital basis itself. Status: user-confirmed but locally unaudited pending import of the external run artifacts.
- [handoff] When the other computer's data become available, import or link the exact INPUT/KPT/current/polarization/field outputs and record provenance, then quantify the `12x12x1` to `24x24x1` platform change and the remaining `J-dP/dt` amplitude residual. Blocker: no local artifact or hash is currently available.
