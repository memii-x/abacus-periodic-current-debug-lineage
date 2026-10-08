# RT候选与补偿边界：被取代叙述

来源：10/5审计前固定账本HEAD 3824e8576dafe60df723fcb9ced4bea7054eb831。
以下保留原ID、条件和负结果。当前边界查 [AUDIT_GAPS](../AUDIT_GAPS.md)。

49. **准静态补偿场系数存在未决公式冲突。** 9/24 对 dirty exploratory sHG map 的复核反对旧 `+E² L_AA/12`，给出当前 endpoint-average common-phase stage 的 `-E² L_AA/24` 与 `-E_dot L_A/12`；旧 focused test 使用同一旧预期，不能作独立验证。独立两能级例及新增多占据delta中的解析、two-level oracle与timed-map测试支持新系数候选，但证据仍来自dirty exploratory tree，末次source编辑也未重新构建；这缩小候选解释范围，不消除旧账本与新记录的冲突。尚无人对源码约定、完整测试和推导作最终审阅；不修改 C-060 的模型级边界、不判断材料不稳定根因，等待科学判断及独立 map 测试。

54. **准静态多占据原型停在未验证编辑边界。** dirty worktree `worktrees/quasistatic-defect-compensation-20260918`有多组局部/合成测试和较早构建记录；用户暂停时最后一次schema/identity写入尚未重新编译、测试或fresh-OUT smoke。源码保持未提交/未推送，不能把较早测试通过外推到最后修改，也不作生产精度或作业放行。

本轮只将AG-54的“末次源码未编译”更新为已有本地构建/测试证据；fresh-driver schema验收仍缺。AG-49的科学判断、模型范围和材料不稳定原因未解决。旧补偿目录不迁移、不发布其源码。

## 被10/8发布状态取代的10/5条目

| ID | 状态 | 结论 | 证据 | 边界 |
|---|---|---|---|---|
| C-087 | supported-local-engineering | Official-first候选在固定official `ebc79913134f314888b44c78e27edcac4555b5b4` 上实现common-frame EXX、deep per-spin HR/SR、共同传播相位、显式arrival端点H/S、固定正占据列传播与耦合原子换像；21例本地smoke有20条完整短轨迹与1条np2 LAPACK启动失败。 | 本地27 commits至`ca5f80908b05fcd681ebf44d73d58a96f4b36f1c`；[artifact evidence](../audits/2026-10-05-artifact-evidence.json)；TF-RT-OFFICIAL-BASELINE；项目`submissions/official-rt-baseline-local-smoke-20261002/README.md`身份回执 | 未推送；当前候选有24个tracked dirty文件。crossing-001虽exit0却无sewing；002及双k只验证调用路径，未证明材料精度、全轨迹F/P/能量不变性、GPU或完整restart（AG-57）。 |
| C-088 | supported-local-kernel | 当前dirty ca5f候选保留所有严格正的固定wg，采用不等权weighted polar、optional every=2及默认关闭Gram TSV诊断；MPI Gram/transform在block-cyclic布局中用PZHEEVD/PZGESVD，未gather到root。 | 最新source及binary hashes、basic/HSE各4/4既有聚焦CTest日志见[artifact evidence](../audits/2026-10-05-artifact-evidence.json)；[方法条件](../../learning/03-occupied-subspace.md) | 是局部CPU/矩阵和实现证据；无新材料diagnostic、SCF/步长观测量闭环、device runtime或净速度验收。旧运行保留原binary，every=2不作为物理安全门（AG-58）。 |
