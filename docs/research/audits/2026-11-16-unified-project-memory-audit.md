# 11 月 16 日跨任务项目记忆审计

相对 [11/12 基线](2026-11-12-input-manifest.json)，[本次冻结](2026-11-16-input-manifest.json) 含 85 份 pending、613 个 SessionEnd，610 个对象未变；3 个缺席输入与上次已归档的三份相符。变化为 12 份正文、76 个标记。65 个未提供 transcript 路径，11 个路径可读，其中一个仅有 session_meta；本轮均无独立完整覆盖。

|冻结源文件|条目、分类与证据范围|结果入口与待办|
|---|---|---|
|20260924-213354-multi-occupied-static-cn-test.md|595–596 new→暂停；597 conflict（DMR 零范数）；598–604 refinement，逐元素/集体回退、场缩放与积分检查；605–611 new/refinement，细网格、JVP及闭环短窗；612–615 supersession。最终 0.64 fs 原始/新鲜/缓存耗时22.37/23.09/21.84秒，守门经验性，暂停；影子误差未审。|R04 / [Si 重复计时](../../../../../analysis/quasistatic-defect-theory/history/pt-si-residual-20261114/guarded-cache-timing-repeat-20261116.json)。中间原型证据仍属探索。|
|20261029-154627-alas-note-update-and-critical-audit.md|105、109、117、124 supersession：K22 11/12 分支失败；两支 AlAs 只有 signal 9，另列，未统一归因 OOM。106–111、116、122 new/refinement：K16 6/12 完整，截至11/15 18:28。112–115、118–119、123 新分析；120–121、125 慢开场54944未覆盖全部平台。|[K22 失败核查](../../../../../data/fd-matched-linear-20261106/nonlinear-k22/failure-audit-20261115.json)；[K16 平台与开场对照](../../../../../analysis/alp-alas-cross-force-coefficients-20261009/ilp64-k16/README.md)。新模型与旧晶胞、开场、Berry 展开阶数等条件不同。|
|20261105-121821-pr8170-develop-merge-conflict-resolution.md|18–19 new，54805/6 接 54841/2；20 supersession，全程0–14 fs、351端点，纵向电流相差0.00745%，两版共同闭合残差17.72%。原731199保持截断。|AG-83 / [MoS₂ 配对指标](../../../../../analysis/hse-bvk-boundary-audit-20261018/fresh-pair-20261108/continue-to14fs-20261112/metrics.json)|
|20261107-002526-full-paper-reading-model-benchmark.md|16 refinement、17 supersession。个人阅读与机器路线已分工，核到独立项目验收入口；指定 Pro 对话的发送与完成未单独取证。|独立文献项目；保留原输入。|
|20261112-123106-daily-continuation-round-3.md|1、3 duplicate/refinement（K22 同一证据）；2 new，第三轮查漏已结束。原轮次记录及后继日报交叉核证；可比 token 用量仍缺。|abacus-3 / 检索方法|
|20261112-215927-local-code-standards-and-main-mkl-ilp64-port.md|1–2 new 准则和接口移植；3–5 refinement，环境修复及54930→54931→54932；6 supersession，54934 完整编译后验证6项，build/validation exit 0。|版本谱系候选 / [ILP64 构建回执](../../../../../data/mkl-ilp64/20261112/receipt.json)|
|20261113-133030-daily-continuation-new-oom-and-first-checkpoint-.md|1–2 refinement，11/13 核对 K22 失败和首批 K16 10 fs 包；3–4 duplicate/supersession，MoS₂ 新配对已交付，BTO 六谱沿用11/12处置。|原材料入口及 abacus-3|
|20261114-174619-daily-terminal-collection-and-closed-trial-promp.md|1 supersession，三轮试验完成；2–3 refinement，54815 原生六支失败、K16 完成两支；4 conflict，cu09 两个 signal 9 缺可信节点证据。|AG / 原负责人续办入口|
|20261114-190750-issue8285-minimal-upstream-spin-current-fix-and-.md|1–2 new，本地基线重现；3 supersession，排除未重编版后 2 MPI 自旋交换总流最大差 1.57e-7→8.00e-17 a.u.，14组对照及回归；4 refinement，已交本地审查，尚未发布源码。已核补丁、二进制回执及主题入口。|R02 / [本地修复及基线](../../../../../analysis/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/README.md)|
|20261114-225843-latest-main-gpu-path-and-local-timing.md|1–4 new，GPU 路径和待补索引；5–8 refinement，逐条件计时；9–13 conflict→supersession，54949/51/53失败，另建 LP64+ELPA 后54958可作对照；14–20 refinement，计时范围和多材料反例；21–24 supersession，FP64、2×3、每材料8 k点，轨道密度相对 DM 的平均步时 HfO₂ −10.0%，AlAs +22.2%。|E02 / [GPU 八组对照](../../../../../analysis/rt-code-maintenance/gpu-local/GPU-grid-TZDP.md)。共享索引交接保留。|
|20261114-233839-ta2nise5-static-strain-force.md|1 new，登记 R08；2 new，本地七点启动；3 refinement，逐原子投影和七点回执支持正剪切广义力5.234→4.179 meV/化学式；内部标尺3.112→−0.016，无法据此给等效位移。|R08 / [七点投影及逐原子力](../../../../../analysis/ta2nise5-shear-force/README.md)|
|20261115-182654-daily-terminal-and-checkpoints-new-oom-followthr.md|1–2 refinement，11/15 原负责人核对 PID10031 与 cu04 OOM、回收终态及 K16 六条轨迹；3 new，54944 包已核，后继比较待成对平台。|同上 K22/K16；证据键 54814/AlP_h020_p2/10031 已接办。|

本轮发布范围为审计报告、冻结清单及整份覆盖的 #8285 和七点静态力输入归档。中央 CURRENT、RUNS 等主表尚待同步，后续同步请引用表内结果。其余输入保留原处置和未核事项。K22 后续触发为最后分支退出或取得 cu09 可信内核证据；GPU 失败已有原负责人跟进和替代对照。R04 保持用户暂停。
