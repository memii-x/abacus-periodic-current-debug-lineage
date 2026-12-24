---
schema_version: 2
id: td10-joint-independent-01a273d1-20261222
project: abacus-periodic-current-debug
created_at: '2026-12-22T22:54:35+08:00'
base_ledger_commit: 13d9a58ed6eef908f630e8ad24531a72f5cffa36
status: merged
source_session: 01a273d1-489c-7a00-b44c-ff5424d5fa22
title: TD10 联合选路独立审查与双基线实测
topic: rt-code-maintenance
---

- [handoff] @current 用户本轮授权原窗口实施、本人独立审查，目标在 01a29874-9cea-7e81-98c5-1fad417fc13a 启用。独立复核 d5dda2985→816d9881c。指出 4dd183a0c 面内真空会低估近 70%，已核 013ee355a 修复。真实 AlN 轴向轮换及 Direct/Cartesian_au 的支撑平方均值均为 113019.041；三轴暴力计数 389888 与 Gint 一致，Zone 的 551192 不能代入同一解释。实测二进制 ee1d6295 对应 3bdc2048a，816d9881c 只叠加选路，两个源码快照均验过。
  data/rt-code-maintenance/td10-joint-candidate/README.md
  submissions/rt-code-maintenance/td10-integrity/joint-layout/delivery3.json
- [handoff] @current 125 cu06 六组对照用实际推进时间复算。64 核四组总计 121.83→38.812 s，32 核两组 4.68→4.210 s。AlN 324 k 50 步 1.472×。预定口径六组都过 95%，均推荐 8 MPI；仅看手动数据中对应布局，AlAs 512 k 为 89.27%。不支持普遍翻倍或优于固定 8。MoS₂ 15 原子同档对旧版最大力差约 0.00207，对本轮起点约 6e−12，对严参照后两帧约 0.00109 eV/Å；严参照 q10 自身重新收敛。已重核电流和跨布局续算接缝。
  submissions/rt-code-maintenance/td10-integrity/joint-layout/README.md
  submissions/rt-code-maintenance/td10-integrity/joint-layout/panel3.json
  submissions/rt-code-maintenance/td10-integrity/joint-layout/sheetstrict.tgz
- [handoff] @current 5d878ab20 是独立后续候选，已核源码、包、40/8 次提案均有后续完整验收和跨布局续算。AlN 50 步 17.494→17.402 秒，MoS₂ 10 步同一布局两次推进 9.549 / 7.694 秒，自动只有 80.57%。force_virial 扣 runner 与 cal_force_with_views 后的差额约 1.74 秒，和密度档至电子时钟文件时间差相符，不能仅凭此判定具体原因。未剔除该次结果，不将两版计时混报。推荐仍为 816d9881c。
  submissions/rt-code-maintenance/td10-integrity/joint-layout/field.md
  submissions/rt-code-maintenance/td10-integrity/joint-layout/field722.tgz
- [handoff] @current 32 核单路同档补充与原六例分开。AlN 324 k、q2500→2550 自动 4×8 为 27.066 s，显式 4×8 27.237、8×4 30.133，旧 4×8 40.85 s。已核原始记录、两侧 WFC、时钟和力。AlAs 216 k 20 步投影诊断 72→79 轮，7 次低残差提案全部全点复算，推进 5.590 秒相对旧 6.79 秒仅 1.215 倍。即使省掉原有中间计时，在其余段不变的假设下至多约 1.58 倍，不是整个程序的极限。维持 816d9881c，不采用研究探针。
  submissions/rt-code-maintenance/td10-integrity/joint-32/README.md
  submissions/rt-code-maintenance/td10-integrity/joint-32/cross32.tgz
