# 2026-08-08 历史任务中央审计

## 范围

- 历史基线：B-20260727。
- 输入：11 个 Codex 历史任务的完整结构化摘要。
- 本轮动作：只读核对历史证据并写入研究文档；未登录服务器、未提交或取消计算。

## 核对方法

1. 用完整 thread ID 固化每个任务的最终摘要。
2. 对摘要中的完整 40 位 commit 运行 `git cat-file`；对正式分支运行 `git ls-remote --heads origin`。
3. 对运行状态核对 `E:/cc projects/abacus-preprocess-project/.abacus-workbench/runs` 中的持久化 Run JSON 和 scheduler history。
4. 对数值结论核对原始指标：
   - `analysis/mos2_bigdt_25fs_20260728/metrics.json`
   - `results/hhg_alp_20260801/metrics.json`
   - `results/alp_single_n32_fixedocc_analysis_20260802/metrics.json`
   - `analysis/mos2_excitation_absorption_20260731/tables/comparison_metrics.csv`
5. 对重叠摘要按测试族、source commit、INPUT、scheduler Job ID 和结果路径去重。

## 审计结果

- 11/11 任务摘要已完整取回并登记。
- 关键正式科学版本当前均能由 GitHub 远端分支追溯；研究总账设计分支远端起点为 `6344d9a800938cebf256b6744d8314b73f9970a5`。
- Runs 47955、47995、48050 的 scheduler history 均为 `COMPLETED 0:0`；但未找到统一物理指标包，因此只记为 completed/provisional。
- 旧吸收谱分析的 `lowdin_dt*` 数据实际绑定 native `f09748a` runtime。相关“Löwdin 与 native 重合”结论被标为 excluded，原始数据保留为 native replication。
- Runs 47736、47737 完成，但尚未完成 Endpoint-A-only 定量频谱对比。
- 取消、exit 127、NODE_FAIL 和 failed 的运行均与有效数据分开登记。

## 防止长对话错误总结的门槛

一个历史任务摘要只有同时满足以下条件才可直接更新主总账：

1. 相对明确基线给出增量，而非重写全部历史。
2. 每个 Run 的 Job ID、runtime/source identity、INPUT 与状态可追溯。
3. 数值可在原始指标或结果文件复算/核对。
4. 明确区分 observed、inferred、hypothesis、excluded。
5. 与其他摘要重复时共享同一 claim/run ID，不重复计为独立证据。

未满足门槛的内容留在 `thread-digests/` 或 `AUDIT_GAPS.md`，不进入 supported claim。
