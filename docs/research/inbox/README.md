# Pending thread deltas

本目录保存单个任务尚未合并的稀疏增量。每个任务只维护自己的文件，正文使用
`evidence`、`decision`、`repro`、`handoff`、`learning` 或 `conflict` 类型化条目。

这里的内容不是正式科学结论。统一同步完成后保留文件并将 `status` 标为
`merged`；不采纳时标为 `rejected` 并记录原因。
