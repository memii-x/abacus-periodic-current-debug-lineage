---
id: 20260919-130418-theory-startup-review-correction
project: abacus-periodic-current-debug
created_at: '2026-09-19T13:04:18+08:00'
base_ledger_commit: 83fe667870f1c50a192307d93d8ba02b52ada7c7
status: merged
source_session: luna-contract-audit-20260919
title: theory startup review correction
---

- [learning] Corrected the prior T07 objection: the $O(h^{-1})$ derivative of $(B_1-B_0)/h$ is an independent-endpoint sensitivity and does not apply to T07's fixed exchanged endpoint pair, where $(B_0-B_1)/(-h)=(B_1-B_0)/h$. Even an $O(h^5)$ round-trip defect excludes a nonzero $h^4$ local term under T07's expansion. Evidence: `studies/quasistatic-compensation-implementation/theory-startup-review.md`, fixed source HEAD `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e`.
- [evidence] Added finite-dimensional startup audit `analysis/quasistatic-defect-theory/verify_startup_review.py`: two-level Richardson has order `3.99984` for even branch error but `2.98056` with an odd cubic term; three-level weights recover `3.99972`; toy local Richardson+history gives `3.97085`; nonorthogonal metric projection gives order `4.00001` with metric idempotence residual below `6e-16`. These are model checks only.
- [decision] Keep T07 as a conditional ideal-map result, not ABACUS certification. Prefer evaluating positive-time local Richardson2 startup only as default-off/diagnostic, fixed-ion PBE CPU non-tensor with common ordinary frame, equal occupations, accepted branch endpoints and parity gate; do not use triple-jump until signed field state/reverse SCF contracts exist. Blockers remain accepted-only history, HSE ordinary-frame HFX, stage/metric checks, SCF residual/root stability and production field symmetry.
