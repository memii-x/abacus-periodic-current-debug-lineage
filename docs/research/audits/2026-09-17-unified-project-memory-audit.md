# 2026-09-17 统一项目记忆审计

## 结论

本轮冻结13个pending delta、176个结构化条目与30个SessionEnd marker。逐条分类为：
new 67、refinement 54、duplicate 29、conflict 1、supersession 25。

13个delta的持久内容均已进入固定账本并原文归档。没有提交、重提、重跑、取消或
修改科学作业；scheduler与远端文件访问均为只读。27个缺少独立覆盖证明的marker
继续保留，只有3个与本轮已归档工作流直接对应的marker在覆盖确认后可清理。

## 输入与分类

- 冻结原文、路径、字节数、SHA-256、marker transcript状态与处置见
  [输入manifest](2026-09-17-input-manifest.json)。
- 176项逐条分类与理由见
  [item classification](2026-09-17-item-classification.md)。
- 合并主题包括：HSE moving-ion/frame链、sHG中点公式、准静态单轨迹补偿、`.02 fs`
  测试矩阵、Berry Phase 2A/local优化、MoS2多台阶重试与k网格图、systematic RT
  规划/结构/输入/P1提交，以及workspace canonical storage迁移。
- 清理候选marker：`01a004fc-81fc-7e43-83e5-e6e208d0326c`、
  `01a057c8-c22c-7e50-8ab0-7cd7e11799a9`、
  `01a0a52d-de9f-7e01-8c25-25788e691a90`。其余27个保持`pending-review`。

## 只读Git、产物与scheduler核验

- Job49283为`COMPLETED 0:0`，远端INPUT/STRU/KPT SHA与登记值一致；日志显示615步
  HSE/EXX轨迹正常结束，生成current、projection参考矩阵和采样元数据。未发现直接
  `N_exc(t)`标量文件，因此关闭“终态未知”，但保持projection科学后处理open。
- Jobs49899--49903均为`COMPLETED 0:0`；本地归档支持HSE约`-6.25 pm/V`与PBE前三
  平台约`4.8 pm/V`的正场筛选。HSE/PBE current定义不同，且缺`-E`、零场与三步长，
  不提升为最终`chi^(2)`。
- Job51621按用户授权取消且未完成首离子步；Job51795运行2:10:48后取消，只推进到
  电子步31。二者均不是结构或614步响应结果。
- P1 Jobs51933--51941的scheduler终态、ABACUS结束标记及预期current/field/force计数
  均闭合；51942--51943仍运行，51944--51951仍排队。P2的25例仍仅staged且未提交。
- 14个本地关键产物重新哈希，包括公式笔记、准静态验证、重试receipt、systematic
  manifest/receipt及workspace completion/worktree审计。

## 合并后的主要边界

- sHG固定离子中点推导先区分`P`、`Gamma=SPS`和`PS`；线性Fock等价不外推到完整
  半局域XC或移动离子跨基组问题。
- 准静态full-curvature/history补偿只在解析和非正交自洽模型中显示约四阶全局密度
  收敛；实际ABACUS metric/frame、startup、稳定性、observable和成本仍未验证。
- Berry cached/OpenMP候选只在单MPI Si短跑闭合；4MPI smoke异常慢后停止，源码仍
  dirty/unpushed，不支持分布式、HSE或大体系speedup。
- systematic P1当前只通过部分case生命周期门；没有统一下载/分析，也没有零场、
  负场或P2控制，不能从完成状态直接给出响应结论。
- canonical storage迁移保留历史junction/hardlink兼容视图；本地workspace commit
  `146f38c...`未推送，三个UNDETERMINED tmp项和dirty/unique worktree继续保留。

## 校验与清理策略

预清理校验通过：149行RUNS × 14字段、72个唯一inbox ID、176项分类、13份归档原文
等价、14个artifact哈希、6个本地Markdown链接、9个表格、重复ID、UTF-8/数学/代码
围栏和`git diff --check`。

只有在账本commit、GitHub push、远端完整SHA核对和输入哈希复查全部成功后，才清除
13个外部delta与3个covered marker；失败时保留全部队列。
