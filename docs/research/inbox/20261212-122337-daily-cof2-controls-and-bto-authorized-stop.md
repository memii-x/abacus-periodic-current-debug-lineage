---
schema_version: 2
id: 20261212-122337-daily-cof2-controls-and-bto-authorized-stop
project: abacus-periodic-current-debug
created_at: '2026-12-12T12:23:37+08:00'
base_ledger_commit: f0f7e77ee945964c744102b1e833479605130128
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily CoF2 controls and BTO authorized stop
topic: research-ops
---
- [evidence] @current 2026-12-12，CoF₂ 57638.145/.150均原生0、50 fs双时钟及全k断点归档。键 57638.145/.150|core-533-dec09 native0+endpoint5001|01a23b3c 已核交付；43–50 fs原始全胞自旋Mz，[110]/[1-10]/[100]为+2.73739e-4/-2.73741e-4/+1.80e-10 μB/cell；无同方向暗态，此表不扣暗。Evidence: data/cof2-bias-photomagnetism/day2-bias/core-533-dec09/orientation-comparison.json。
- [handoff] @open CoF₂ 737313/737314|force1e4-restart native1+trust-radius-floor|01a23b3c。原负责人已核11/13步BFGS半径触底与末力2.53914e-3/4.17217e-4 eV/Å，未达1e-4；首步换Wilson支，待同分支验证或现有授权的后续决定。保留737175原种子为单独动力学候选。Evidence: submissions/cof2-bias-photomagnetism/shg-relax-49fdacac-opt1-opt2-force1e4-restart/opt1/submission-receipt.json。
- [evidence] @current BTO 736237|tracejob-delete-12/11-23:02+endpoint7967|01a1ac3e 已核源#944按用户指令停止，轨迹至79.66 fs，75 fs结构/双时钟/2744 WFC齐，部分已归档，下一触发为新用户指令。Evidence: submissions/bto-bias-probe-20261029/mobile-direct-three-bias-20261123/ilp64-retry-20261125/extend-E100-100fs-20261205/submission-receipt.json。
- [learning] @method 736237暴露PBS删除时外层job.exit=0但原生退出缺失的误判。看板兼容显式用户停止和同脚本双回执，并把过长Windows SSH采集脚本改为通过stdin传输，6项回归和实际看板刷新无告警，736237显示已取消。Evidence: tools/rt_run_monitor/board_data.py。
- [evidence] @current SnSe D3(BJ)阶段一已交付，无需重复派发。x偏振弛豫后2.085/2.519 eV仍反号，但96网格反差仅+2.53%/-2.77%；下一触发为原授权的等激发数受力判别，未启动RT。Evidence: analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/README.md。
