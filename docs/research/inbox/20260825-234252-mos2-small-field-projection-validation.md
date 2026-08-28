---
id: 20260825-234252-mos2-small-field-projection-validation
project: abacus-periodic-current-debug
created_at: '2026-08-25T23:42:52+08:00'
base_ledger_commit: 552d3f1ea4c7016407a14d0021d9945cd23ae8b2
status: merged
source_session: unrecorded
title: MoS2 small-field projection validation
---

- [evidence] MoS2 Jobs 48784--48790 all completed with scheduler exit `0:0`; force, `current_tot.txt`, Berry records, and three full-144-k projection snapshots are complete. Remote root: `/public/home/hlx/zya/work/mos2_projection_validation_20260824`. Projection binary SHA-256: `4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`. INPUT SHA-256 values are recorded by case in the task analysis output.
- [evidence] At fixed `k=1.64637176 fs^-1`, `c=1e-3`, `dt=.01 fs`, the `1e3/2e3/4e3 V/m` responses scale as `1/2.000004/4.000004` for peak `Jy` and `1/2.000000/3.999874` for final `Delta Py`. Platform force gives approximately `Z*_yy(Mo,S,S)=(-0.84689,0.42345,0.42344)` with the all-atom force sum near numerical zero. Local evidence: `analysis/mos2-projection-validation-20260824/response_summary.csv` and `analyze_results.py`.
- [evidence] The projector's absolute zero-field baseline grows from about `3.5e-11` to `7.7--7.9e-11` electrons over 2.72--3.52 fs. The small-field excess is inconsistent in sign and only `O(1e-13--1e-12)`, so `N_exc` for `1e3 V/m` is unresolved even though current, Berry polarization, and force are cleanly linear. The `E=1e7 V/m,k=.4575,c=1e-3` case gives `N_exc=5.4393e-7`.
- [learning] The apparent failure of the historical `k=1.64637` PyATB scaling arose because this batch incorrectly used `c=1e-3` for the slow reference too. Its finite left cutoff creates high-frequency leakage: exact discrete derivative-spectrum weights give fast-small/slow-current ratios only `0.00204` (energy proxy) and `0.00243` (excitation proxy). Against the original historical slow field (`t0=7.5236 fs`, `k=.4575`, implied `c=5.64267e-7`), the same ratios are `0.98466` and `0.78861`, consistent with the original derivation.
- [handoff] Do not use Job 48790 as the absorption-equivalent slow reference. To validate excitation projection, either rerun the original conservative-cutoff slow reference with projection output, or first use a resolvable fixed-`k` amplitude ladder; keep the zero-field run for numerical-leakage subtraction.
