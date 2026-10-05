# RT候选与补偿边界：被取代叙述

来源：10/5审计前固定账本HEAD 3824e8576dafe60df723fcb9ced4bea7054eb831。
以下保留原ID、条件和负结果。当前边界查 [AUDIT_GAPS](../AUDIT_GAPS.md)。

49. **准静态补偿场系数存在未决公式冲突。** 9/24 对 dirty exploratory sHG map 的复核反对旧 `+E² L_AA/12`，给出当前 endpoint-average common-phase stage 的 `-E² L_AA/24` 与 `-E_dot L_A/12`；旧 focused test 使用同一旧预期，不能作独立验证。独立两能级例及新增多占据delta中的解析、two-level oracle与timed-map测试支持新系数候选，但证据仍来自dirty exploratory tree，末次source编辑也未重新构建；这缩小候选解释范围，不消除旧账本与新记录的冲突。尚无人对源码约定、完整测试和推导作最终审阅；不修改 C-060 的模型级边界、不判断材料不稳定根因，等待科学判断及独立 map 测试。

54. **准静态多占据原型停在未验证编辑边界。** dirty worktree `worktrees/quasistatic-defect-compensation-20260918`有多组局部/合成测试和较早构建记录；用户暂停时最后一次schema/identity写入尚未重新编译、测试或fresh-OUT smoke。源码保持未提交/未推送，不能把较早测试通过外推到最后修改，也不作生产精度或作业放行。

本轮只将AG-54的“末次源码未编译”更新为已有本地构建/测试证据；fresh-driver schema验收仍缺。AG-49的科学判断、模型范围和材料不稳定原因未解决。旧补偿目录不迁移、不发布其源码。
