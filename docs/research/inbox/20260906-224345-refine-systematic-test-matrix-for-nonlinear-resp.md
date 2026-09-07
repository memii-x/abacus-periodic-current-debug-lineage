---
id: 20260906-224345-refine-systematic-test-matrix-for-nonlinear-resp
project: abacus-periodic-current-debug
created_at: '2026-09-06T22:43:45+08:00'
base_ledger_commit: f6746c22cbfcfaa9a6b6d255c585963d911ba1c6
status: merged
source_session: 01a06546-019f-74b1-b035-85e60924924a
title: Refine systematic test matrix for nonlinear response
---

- [decision] The teacher-facing matrix now treats every field sweep as one task containing multiple plateaus; observables are extracted per plateau rather than submitting one task per field amplitude. Evidence: `C:/Users/15425/Desktop/测试矩阵_修订版.xlsx`, Sheet1 rows 2-8.
- [decision] Nonlinear testing is split into cross second-order polarization, polar longitudinal second/third-order polarization, and exploratory field-dependent Born charge. AlP starts with a positive composite-field multistep sweep; sign-reversed multistep sequences and then the full four-sign projection are escalation steps only if stability is insufficient. Evidence: revised workbook, rows 4-6.
- [handoff] Field-dependent nonlinear Born charge is not promised to be identifiable: force oscillations and internal propagation/SCF/basis/k-space discretization precision may dominate the small even component, and increasing printed digits is not a remedy. Report an upper bound or current non-identifiability if the signal does not clear that floor. Evidence: revised workbook, row 6.
- [decision] A new near-term module tests bias-field propagation stability and timestep extrapolation on HfO2 and monolayer MoS2. Possible CN moving-basis S-orthogonality/metric drift and endpoint/self-consistency effects remain hypotheses; assess them against M off-diagonal error and platform drift rather than treating the mechanism as established. Evidence: `results/test-matrix/测试矩阵_完善版.xlsx`, Sheet1 row 3.
- [decision] Quantitative second-order extrapolation is allowed only after a fixed-physics h, h/2, h/4 closure supports R approaching 4; HfO2 and MoS2 should each show raw values, the h-squared fit, and the extrapolated value. Evidence: `results/test-matrix/测试矩阵_完善版.xlsx`, Sheet1 rows 3-4.
- [decision] The linear-response module now includes all symmetry-independent electric-response tensor components; symmetry-forbidden components are tracked separately as numerical-error monitors. Evidence: `results/test-matrix/测试矩阵_完善版.xlsx`, Sheet1 row 4.
