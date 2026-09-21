# 2026-09-21统一审计与opt-in边界

## 运行身份先于物理解释

Job 51895 的可复用记录必须同时保存 source commit、binary SHA-256、INPUT/KPT/STRU SHA-256、scheduler job、输出点数和后处理定义。`COMPLETED 0:0`只说明调度生命周期；在固定离子HSE+sHG/TZDP运行中，615个J/P点、400个k点投影和同帧 `N_exc` 后处理可以支持该运行的 scoped 诊断，但不能把历史不同赝势/轨道/结构的8x8输出当成纯k点基准。

## 控制的读取顺序

场幅控制先看原始 $J/P/F$ 和除以场幅后的曲线，再看积分、微分和共同物理时间窗。赝势/轨道控制要把主响应的绝对差、近零分量的绝对尺度、单原子力和 `Total drift` 分开；相反原子力会在净漂移中抵消。时间步变化不能从单一尾部振荡指标推出单调收敛。

## 原型与生产的分层

准静态缺陷补偿的 `history/stage/adapter/startup/workflow` 测试证明的是接口契约和拒绝不安全候选的行为。只有 `converged && algorithm_accepted` 的候选才能进入保存路径；dirty source、短窗材料轨迹、局部binary和未推送分支都不能升级为生产精度、材料级阶数或通用成本结论。

## 生命周期与科学门分离

系统RT任务应分别记录 scheduler 终态、ABACUS结束标记、原始输出完整性、派生图集和逐观测量科学门。缺少本地原始目录的完成任务只能登记为 scheduler-only；失败且没有 `current_tot.txt`/`MD_dump` 的任务不能作物理k点结果。外部pending和marker只能在原文归档、canonical覆盖、账本远端完整SHA核对且输入哈希未漂移后清理。
