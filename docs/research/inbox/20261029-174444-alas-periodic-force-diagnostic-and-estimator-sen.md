---
schema_version: 2
id: 20261029-174444-alas-periodic-force-diagnostic-and-estimator-sen
project: abacus-periodic-current-debug
created_at: '2026-10-29T17:44:44+08:00'
base_ledger_commit: a6e2d1d94188560b6f6b3c158e42e5a0568bf666
status: merged
source_session: 01a0e648-54f8-7ba3-a90e-38dafb95e851
title: AlAs periodic force diagnostic and estimator sensitivity
topic: nonlinear-cross-response
---

- [evidence] @method AlAs现有25–33 fs紧阈值双步长力试算：每场幅共享频率、各自常数和正弦/余弦系数，2E/3E周期约1.00/0.67 fs；单频解释时间方差84%–89%/64%–87%。6 fs平移窗口对2E多数有改善、3E有限，暂作敏感性分析，不替换Note或正式系数、不施加ASR。证据及复现：analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/probe_periodic_force.py、periodic-force-probe.json和README.md。频率在全窗选择，不冒称独立交叉验证。
