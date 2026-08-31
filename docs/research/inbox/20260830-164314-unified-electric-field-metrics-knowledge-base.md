---
id: 20260830-164314-unified-electric-field-metrics-knowledge-base
project: abacus-periodic-current-debug
created_at: '2026-08-30T16:43:14+08:00'
base_ledger_commit: 784324e61b63f3ddea450b9d12479df882e46310
status: merged
source_session: unrecorded
title: Unified electric-field metrics knowledge base
---

- [handoff] Sent the merged definitions and root knowledge-base path to the companion task 01a00afd-22b5-70c0-99f6-174950ea3086 so future field construction and audit use the same metric names.

- [repro] Merged the cross-window audit from analysis/field-metrics-audit-20260830/AUDIT.md into the draft. The field card now records q1 separately from c, first-interval slope and max/MSE/RMS errors, finite-causal versus ideal-full-line versus FOH spectral references, complex versus amplitude error, energy measure, and projection reference.
- [learning] Audit corrections: c=S(0) is not q1=E(h)/F; first-interval interpolation error has endpoint-zero residual and must use internal roots D(t)=s_n; Gh already includes the FOH Fourier integral and must not receive an extra h; an integral of |G|^2 is a spectral-square integral I2 (units eV relative), not an L2 norm; W2/W3 already include actual |G|^2 and must not be multiplied by F^2 again; Nexc is projection leakage relative to a specified zero-field subspace, not automatically irreversible excitation.

- [repro] Added draft common knowledge base `E:\agent projects\codex\abacus代码检查\FIELD_METRICS_KNOWLEDGE_BASE.md` and linked it from `PROJECT_MAP.md`. It fixes the canonical shifted-erf construction, same-continuous-field contract, common physical windows, endpoint-linear discrete derivative spectrum, absolute/relative spectral amplitudes, (L_\infty/L_2) leakage, (W_2/W_3), measured (N_{\rm exc}), and (F/P/J) acceptance metrics.
- [learning] Defined (W_p=\int \sigma_{\rm abs}(\varepsilon)|G(\varepsilon/\hbar)|^2/\varepsilon^p\,d\varepsilon): (W_2) is an absorbed-energy proxy and (W_3) an excitation-number/photon proxy under linear response. Neither is a measured excited-electron count or a percentage of total electrons; ratios require identical material spectrum, direction, window, cutoff, sampling and normalization.
- [decision] Recommended metric hierarchy: use relative derivative spectrum for shape, absolute derivative spectrum for actual drive/noise, (W_2/W_3) only for material-coupled candidate ranking, and same-frame zero-control-subtracted (N_{\rm exc}) for final excitation validation; use (F/P/J) linearity and (dt^2) tests for (Z^*/P) production.
- [conflict] Clarified the 48790 percentages: `0.204%/0.243%` are fast-field (W_2/W_3) divided by the submitted `c=1e-3` Job 48790 weights, whereas `98.5%/78.9%` use the historical conservative slow field (`c≈5.64e-7`). Job 48790 is therefore not an absorption-equivalent reference for the original derivation.
