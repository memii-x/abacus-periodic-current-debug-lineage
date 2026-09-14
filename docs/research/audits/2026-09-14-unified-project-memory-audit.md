# 2026-09-14 统一项目记忆审计

## 结论

本轮冻结7个pending delta、132个结构化条目与25个SessionEnd marker。逐条分类为：new 54、refinement 15、duplicate 22、conflict 1、supersession 40。

6个delta的持久内容已进入固定账本并原文归档；HSE moving-ion/frame delta继续保留，因为49283终态和真实HSE/EXX/Nexc证据仍无法取得。125只读SSH 22端口在12秒后超时，因此不把任何旧`PENDING/RUNNING/COMPLETED`快照升级为2026-09-14当前状态。

没有提交、重提、重跑、取消或修改科学作业；没有修改正式源码工作树。独立Berry诊断工作树与field-symmetry工作树均保持原有dirty状态。

## 输入与分类

- 冻结原文、路径、字节数、SHA-256、marker transcript状态与处置见[输入manifest](2026-09-14-input-manifest.json)。
- 132项逐条分类与理由见[item classification](2026-09-14-item-classification.md)。
- 合并：TZDP k网格复核、HfAlO R1/零场控制、Berry Phase 1/2A、短窗回测、组会稳定结论与修正。
- 保留：`20260901-132025-td-hse-moving-ion-frame-audit`。
- 覆盖确认后可清理marker：`01a08960-1074-7b53-8e1a-ac8b3d4a41d0`、`01a089e0-758b-7141-a857-18384d912bd3`。其余23个保持`pending-review`；其中新marker `01a08a90...`、`01a08f06...`与`01a09e9f...`为null transcript，不补猜。

## 本地、Git与调度核验

- TZDP ZIP SHA-256实测为`4d5782b6525fd67c1f0360a2fcb53ba239f5b651bfe4f5d0ca8c019f920c1773`；包内含三例INPUT、current、field、running/warning logs、分析脚本与指标。k24/dt=.10的最大残差/峰值和末端积分差分别为`.8956%`与`.8446%`，但全曲线幅值比仍为`1.007773`。
- HfAlO `analysis_metrics.json`、`force_metrics.json`、zero snapshot、两份submission receipt、三个短窗报告、Berry handoff、诊断比较器和最终组会PPT均存在且SHA冻结在manifest。
- 正式源码本地可解析`e7deb90...`与`747e9d...`。HTTPS GitHub连接被reset后，SSH443只读`ls-remote`确认`e7deb90...`、`db1e8ef...`和`747e9d...`三个远端ref完整SHA一致。
- field-symmetry正式源码工作树仍有11 modified加1 untracked；Berry Phase 2A独立工作树仍有8 modified加6 untracked。本轮未触碰这些用户/探索性改动。
- 125只读SSH失败：`ssh: connect to host 222.195.68.125 port 22: Connection timed out`。49283、49742、49899-49903和49919等当前状态保持open。

## 合并后的科学边界

- TZDP说明旧MoS2约5%的`J`--`dP/dt`幅值差强烈依赖基组；k12幅值比已接近1。k24进一步压低局部残差与积分差，但仍保留约`.78%`全曲线幅值差，不能写成精确一致或完整k收敛。
- HfAlO 49721/49722正场`.05/.10 fs`明确未过dt门。49741/49743零场相减给出场相关J/P/F，但平台Jx仍有约`2.864e-9 au`峰峰残差；没有`+/-E`和三步长，不提取BEC。
- MoS2 49730--49734是轨道相对路径启动失败，不是物理失败；49899--49903只修路径后重试，当前终态未知。
- Berry 32x2探索样本只支持“prepare是当前主要热点”。诊断/基线P/J严格比较未过，源码未提交，缺同binary重复性和其余布局，故不支持性能或精度验收。
- 最初1 fs短窗的严格冻结前缀预测失败；较晚局部窗的后验成功不证明可从初态预测，也不构成通用修正或收敛证书。
- field-symmetry最新固定离子一阶力链可记录为狭窄探索结果；Berry、HSE、移动离子、一般多MPI和正式源码发行仍open。

## 校验与清理策略

预清理校验覆盖RUNS字段和run key、inbox/CLAIMS/IDEAS/TEST_FAMILIES重复ID、132项分类计数、6份归档原文等价、12个artifact哈希、本地Markdown链接/表格/UTF-8/围栏以及`git diff --check`。

只有在账本commit、GitHub push、远端完整SHA核对和输入哈希复查全部成功后，才清除6个外部delta与2个covered marker；失败时保留队列。
