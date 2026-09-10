---
id: 20260909-191357-mos2-multistep-chi-yxx-force-cadence-inputs
project: abacus-periodic-current-debug
created_at: '2026-09-09T19:13:57+08:00'
base_ledger_commit: a740d2a7c651ae98b313bb70947f026179fdf79c
status: merged
source_session: unrecorded
title: MoS2 multistep chi yxx force cadence inputs
---

- [decision] User authorized a five-run fixed-ion MoS2 $\chi^{(2)}_{yxx}$ screening matrix at `20x20x1`: exact-coordinate PBE/HSE at `.04` and `.02 fs`, plus original-rounded-coordinate PBE at `.02 fs`. The raw-coordinate HSE repeat is deferred until this PBE control establishes whether coordinate rounding affects the transverse response.
- [repro] Input generator and physical-time field card are at `E:/agent projects/codex/abacus代码检查/submissions/mos2_chiyxx_multistep_20x20_20260909/`; generated INPUT/KPT/STRU/script hashes are in `manifest.json`. The common field has four `0.016 V/Angstrom` increments, $k=0.43083437817586245\,fs^{-1}$, and physical $t_0=(6.6985181543,18.3279543064,29.2572642726,39.6192877339)\,fs`; it requires source `6459467a0b16566c67eaabd1e1a1a611f9bea214` and no public `td_error_c`.
- [decision] All atoms are fixed (`m 0 0 0`) while forces are evaluated. Force dumps are at exactly `.16 fs` for every time step: `.04 fs` uses `estep_per_md=4`, `td_tend=1144`, `md_nstep=287`; `.02 fs` uses `8`, `2288`, `287`. Current, field/vector potential, Berry polarization, and projected excitation remain electronic-step cadence.
- [handoff] Build a clean LibXC/LCAO executable from the named physical-time source on 125 before submission; do not reuse the older phase-map-fallback binary because its `td_error_t0` accepts step indices rather than physical fs. Record source archive/binary hashes and scheduler identities before interpreting output.
- [decision] The five-case matrix was refreshed from source `e7deb90d789d58c72a920ff0628deba1e56be7b0` so the physical-time observable sampler is available. PBE uses `out_current=1`; HSE keeps `out_current=2`; both use regular `.20 fs` and dense `.10 fs` current/Berry sampling, with a `[11.80,12.80] fs` dense window and `.40 fs` projection cadence.
- [evidence] Matching binary `/public/home/hlx/zya/opt/abacus-patched/td-e7deb90d-20260909/bin/abacus_td_e7deb90d_obs_125` has SHA-256 `2355e96c449a62bc85f1e2a7d4eb4d3860da00c7f486cf4d4232de9529c86aee`; `--check-input` passed for a matrix case. Jobs `49710`--`49714` were submitted on host 125 and were `PENDING (Priority)` at the first status query; no scientific output is available yet.
- [handoff] The short PBE smoke `49709` is the first runtime gate for sample markers and reduced output; only after it starts should runtime logs and sampled traces be interpreted.
