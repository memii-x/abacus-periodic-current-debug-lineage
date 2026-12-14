---
schema_version: 2
id: 20261211-103153-daily-snse-relaxation-and-pbs-exit-receipts
project: abacus-periodic-current-debug
created_at: '2026-12-11T10:31:53+08:00'
base_ledger_commit: f0f7e77ee945964c744102b1e833479605130128
status: merged
source_session: 01a1d35e-ca37-7cb2-b1e6-2cd11093b5bd
title: Daily SnSe relaxation and PBS exit receipts
topic: research-ops
---
- [evidence] @current 2026-12-11 10:26 CST，SnSe 737066/737067零场及+0.10 V/Å静态D3(BJ)弛豫均原生退出0，27/42步达到0.003 eV/Å，末最大力0.002801/0.002632 eV/Å，终态结构和电荷齐。键 737066/737067|run.exit=0+Relaxation is converged+STRU_FINAL|01a25a6f 已续原负责人；其已落终态并提交737162–737164的Berry路径与层谱接续。下一闸为同场结构极化和弛豫后x偏振两色反差，当前不启动RT。Evidence: analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/relax-final.json。
- [handoff] @open CoF₂含场弛豫旧线737045原生255，第3离子步母SCF用尽240步，末DRHO=1.54e-5高于1e-6；原负责人回执已确认残留种子属第2步。键 737045.mu01|application.err:requires-converged-zero-field-SCF@12/10 19:30:39 CST|01a23b3c。独立小网格候选737161完成两种GGA各三步，但同几何Wilson分支力差约0.0059 eV/Å，未发布为生产版；保持归档，不按旧态盲重试。Evidence: submissions/cof2-bias-photomagnetism/shg-relax-96719b78d-ggagrad2/submission-receipt.json。
- [learning] @method 235的PBS历史消失后，原看板漏读作业目录原生run.exit及下游独立作业回执。修改既有采集并保留job.exit兼容、独立目录和批量查询限制。5项回归与workflow校验通过，真实刷新737045为异常结束、737066/737067为已结束，随后回读Hub一致。Evidence: tools/rt_run_monitor/board_data.py。
- [evidence] @current 2026-12-11 10:25 CST，BTO 736237仍运行约77.12 fs，75 fs结构、同刻MD/TD时钟及2744份非空WFC齐；等待100 fs和打包，56060暂停不变。Evidence: submissions/bto-bias-probe-20261029/mobile-direct-three-bias-20261123/ilp64-retry-20261125/extend-E100-100fs-20261205/submission-receipt.json。
