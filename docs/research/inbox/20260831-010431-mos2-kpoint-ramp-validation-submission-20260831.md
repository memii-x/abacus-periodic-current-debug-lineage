---
id: 20260831-010431-mos2-kpoint-ramp-validation-submission-20260831
project: abacus-periodic-current-debug
created_at: '2026-08-31T01:04:31+08:00'
base_ledger_commit: 784324e61b63f3ddea450b9d12479df882e46310
status: merged
source_session: 01a01f8d-c5c0-7891-bcd3-6e9bf2487c68
title: MoS2 kpoint ramp validation submission 20260831
---

- [evidence] On host 125, known HfO2 projection jobs 48743–48746 and MoS2 projection jobs 48784–48790 were `COMPLETED` with exit `0:0`; no unfinished job was safely identifiable for blind resubmission. Evidence: read-only `sacct` query on 2026-08-31.
- [repro] Generated and remotely uploaded three MoS2 fixed-ion cases under `/public/home/hlx/zya/work/mos2_kpoint_ramp_validation_20260831`: `E1e3_dt001_k24_proj`, `E1e3_dt002_k24_proj`, and historical slow-reference `E1e7_dt001_chist_proj`. Inputs preserve the de6c49f projection executable, force/current/Berry outputs, and three end-platform projection frames. Evidence: `submissions/mos2_kpoint_ramp_validation_20260831/REVIEW_PACKET.md` and `SUBMISSION_MANIFEST.md`.
- [evidence] Successful scheduler submission returned Job IDs 49118, 49119, and 49120; initial state for all three was `PENDING (Priority)`. Executable SHA-256: `4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`.
- [learning] The first `sbatch` attempt was rejected before submission because Windows CRLF line endings were present; converting only `run.sbatch` files to LF fixed the configuration issue without changing scientific inputs. No Job ID was created by the failed attempt.
- [handoff] After completion, compare the 12×12×1 baseline with 24×24×1 at dt=0.01/0.02, and compare the corrected historical slow ramp (`c≈5.64267e-7`, `t0=7.5236 fs`) against Job 48790 (`c=1e-3`) using field-normalized force/current/polarization and projection as a diagnostic only.
