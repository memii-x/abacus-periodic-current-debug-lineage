---
schema_version: 2
id: 20261024-154005-hse-51895-strict-raw-j-p-closure-figure
project: abacus-periodic-current-debug
created_at: '2026-10-24T15:40:05+08:00'
base_ledger_commit: 891029ed604df8e2323250376cbcba151a3dfdfe
status: merged
source_session: 01a0c837-5a57-7823-901d-d453fdfb587f
title: HSE 51895 strict raw J-P closure figure
topic: jp-consistency-dojo-tzdp
---
- [evidence] @method Reproduced strict full native-grid MoS2 HSE+SG15/TZDP job51895 Jx/Px closure from canonical local raw output,615 endpoints0-24.56fs,dt.04fs,K20x20x1,Ex.016V/A. Midpoint forward derivative versus endpoint-averaged raw J, no smoothing/fitted scaling/zero subtraction; peak bias+0.03398949percent, integral bias+0.01787033percent, relative RMS0.03523759percent. Evidence: analysis/current-polarization-consistency/dojo-tzdp-jp/plot_hse_51895.py,HSE_51895_metrics.json,HSE_51895_x_closure.png; source hashes recorded, figure visually checked. Reused R02/question-current-polarization-consistency; historical hse-current writer scope left untouched. workflow validate passed; no scientific jobs changed.
