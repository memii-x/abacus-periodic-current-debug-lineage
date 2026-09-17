---
id: 20260916-161401-systematic-rt-td-input-package-handoff
project: abacus-periodic-current-debug
created_at: '2026-09-16T16:14:01+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: unrecorded
title: systematic RT TD input package handoff
---

- [evidence] 本地已生成 44 个 TD case 目录的输入包，含 manifest/README、每 case 的 INPUT/STRU/KPT/OMP 脚本/资源路径说明及 SHA-256 清单；静态校验 44/44 通过，未使用 RT Studio、未上传、未提交、未运行。Evidence: `submissions/systematic-rt-td-inputs-20260916/manifest.json`, `BUNDLE_SHA256SUMS`.
- [decision] 当前矩阵为 36 个线性非零场 case（6 材料 × 2 场强 × 3 个正方向）+ 1 个 NaCl 动态一致性代表 case + 7 个零场控制；MoS2 的 `1e5 V/m,+y` 同时复用为动态角色，因此不是额外目录。二阶、多台阶、负场、KNbO3、GaAs-HSE 均暂缓。
- [repro] 当前输入合同固定 `td_dt=0.02 fs`、`estep_per_md=5`、`md_dumpfreq=1`，力采样间隔为 `0.10 fs`；非小体系 2 MPI×32 OMP，小体系 MoS2/HfO2 为 2 MPI×16 OMP；场卡由独立 shifted-erf 生成器生成，待 TZDP 带隙得到后需由同一脚本更新 gap/k/t0/时长并重生成输入。
- [handoff] 下一步只做矩阵审阅和待定参数确认；任何服务器提交、重跑、资源变更或正式科学结论仍需用户明确授权。
- [evidence] 完成全工作区脚本体检并新增项目-owned `tools/rt_field_builder.py`；4 个单元测试通过，field-card v2 的 `lambda_max` 全部落在 `9.7215e-5`--`9.8974e-5`，无残留 stdout/stderr builder 文件。Evidence: `studies/field-design/script-audit-20260916.md`, `tools/test_rt_field_builder.py`.
- [decision] 修正 settling-tail 与生产终点的耦合：settling tail 仅作为谱选参诊断窗口，生产窗口按平台末端向上取整到力输出网格；AlAs 示例从旧的 13.0 fs 改为 `propagation_end_fs=12.6`, `td_tend=630`, `md_nstep=127`。Evidence: `submissions/systematic-rt-td-inputs-20260916/AlAs_E1e5_x/field-card.json`, `INPUT`.
- [repro] 44-case 包已在原目录直接覆盖，生成器改为本地 builder 且通过 `--overwrite` 的已知文件保护；external standalone-erf-builder 仅读未改，未调用 RT Studio、上传、调度或远程写入。Evidence: `submissions/systematic-rt-td-inputs-20260916/manifest.json`, `GENERATOR_PROVENANCE.txt`.
- [decision] 当前提交队列分为 P1=19 个唯一目录（18 个线性 `1e5 V/m` + `NaCl_E1e5_x` 动态代表，`MoS2_E1e5_y` 兼任两种角色）与 P2=25 个目录（18 个线性 `1e7 V/m` + 7 个零场控制）；P2 暂缓，44 个目录仍保留且未提交。Evidence: `submissions/systematic-rt-td-inputs-20260916/manifest.json`, `studies/systematic-rt-validation/implementation-spec-20260915.md`.
