---
schema_version: 2
id: 20261114-233839-ta2nise5-static-strain-force
project: abacus-periodic-current-debug
created_at: '2026-11-14T23:38:39+08:00'
base_ledger_commit: 5759b4919533d6609fae94496803b9077ed03694
status: merged
source_session: 01a1daae-80f4-7633-9255-4d0b7b2827f8
title: Ta2NiSe5 static strain force
topic: ta2nise5-shear-force
---

- [decision] @current 第一次自主实验的剪切偏置问题已登记 R08/ta2nise5-shear-force。七个结构经投影路径与镜像映射检查，可接正式评审后开算。Evidence: studies/ta2nise5-shear-force/README.md
- [repro] @run 2026-11-14 23:49 CST 开始本地无调度器的七点静态力序列。2 MPI×2 OMP，首点正剪切已进 SCF。Evidence: data/ta2nise5-shear-force/shear_plus/background_launch.json
- [evidence] @current 七点均达到 SCF 阈值且核对逐原子力。正剪切力 5.234 → 4.179，正交内部标尺 +3.112 → −0.016 meV/化学式，不采用等效位移。若继续，先分开检验 k 采样及展宽。两份本地资源预留均已释放。Evidence: analysis/ta2nise5-shear-force/README.md
