# 11月19日统一审计与主表同步

[冻结清单](2026-11-19-input-manifest.json)相对[11/16](2026-11-16-input-manifest.json)有10份变化delta、100个变化SessionEnd；共90份pending、702个标记，682个对象未变。两份缺席输入与上次已归档记录对应。未变未决分类复用[11/16处置](2026-11-16-unified-project-memory-audit.md)。标记路径概况为{'可读': 13, '未提供路径': 87}，均未独立完整覆盖，保留。

本轮补齐11/16主表同步待办。上轮检查点提示针对日常pending记录；本轮统一审计的显式授权覆盖中央整理。8个配置入口仅更新受影响状态、条件与原结果链接。共享源码及主题写者范围保持由原负责人维护。

|源文件|条目、分类|证据处置与目标|
|---|---|---|
|20260924-213354-multi-occupied-static-cn-test.md|616–620 refinement，Si闭环与公平基线无明显提速；621–638 new/refinement，步长、细积分表、确切复用及版本链；639–654 new/refinement，源码集成与多步长；655–678 conflict/refinement，MoS₂内层/Gram失败与阈值扫描；679–684 supersession，暂停/断电/恢复；685–701 new/refinement，方程与预条件探索；702–722 conflict/refinement，后继时间积分及不稳定诊断；723–731 new/refinement，逐步基与预测初值短窗；732–734 supersession，5.42fs门拒绝且用户暂停。|CURRENT、AG-86、TEST_FAMILIES、VERSION_LINEAGE。中间各版本独立科学复核未全覆盖，保留整份输入；最终拒绝原生134和两份SIGSTOP身份回执已读。|
|20261029-154627-alas-note-update-and-critical-audit.md|126–127 refinement，AlP完整六条及慢场；128 supersession，K22全失败；129–132 new/refinement，晶胞、对称性与有限A工程审查；133–139 new/refinement，54980、54990取消→54992快速DZP9/10Bohr及原始J/P；140–141 supersession，半程误差界与稿件场形解释；142–143 refinement，常规胞控制及AlAs部分结果；144–146 refinement，PYATB生成来源/措辞；147 supersession，AlAs完整双步长。|CURRENT、C-111/C-112补充、RUNS、KNOWLEDGE。147的401行均值/峰峰比独立复算，六支原生退出及帧数已核。旧科学条件、稿件视觉验收和全部版本链仍保留原作者证据。|
|20261114-225843-latest-main-gpu-path-and-local-timing.md|25、28、48、50 new方法线索；26 new授权；27、29 refinement离线及诊断；30–40 new/refinement，增量网格与TD混合；41–49 new/refinement，recycled secant和严格阈值/长窗口；51–52 refinement，多k及大胞；53 new，未构建021；54 supersession，用户暂停。|CURRENT、VERSION_LINEAGE、TEST_FAMILIES。逐步及whole计时来自原配对入口，未全量重验原始所有窗口，不泛化生产性能；整份保留。|
|20261116-124029-daily-full-alp-and-slow-ramp-closure-with-final-.md|1–2 refinement，AlP收尾及当时9/12；3 supersession，K22终态；4 supersession，11/16暂停后又被后继恢复/暂停覆盖。|CURRENT、RUNS、AG；复用原负责人终态入口，历史时点保留。|
|20261116-124127-november-16-audit-canonical-synchronization-hand.md|1 supersession，11/16主表同步待办本轮完成。|八个配置canonical入口已同步、54841代表检索已可命中RUNS；本项整份完成，发布及冻结字节复核后归档。|
|20261116-171628-publish-issue8285-spin-current-pr-after-independ.md|1–3 new，用户批准独立审查后发布8321；4 conflict，可达shared-HR回归；5–7 supersession，修复并推送；8–10 refinement，collector完整性检查及发布；11 conflict，ASE失败和403重跑权限。|CURRENT、AG-83、VERSION_LINEAGE。沿用publication和11/17诊断、11/18owner复核，保留输入等待新head/attempt或有权限者操作；未把CI称全绿。|
|20261117-123753-daily-alas-terminal-collection-and-pr8321-ase-tr.md|1 refinement，当时11/12；2 conflict，ASE；3 conflict，403；4 refinement，暂停作业断电与资源收尾。|主表由后继终态覆盖，原失败及授权边界保留；每日维护已处理，同证据不重复派发。|
|20261117-163624-bto-biased-relaxed-structure-package-review.md|1 conflict，rt-charge-relax包与main接口错配；2 refinement，三路制备与声子问题。|I-062、AG-90、KNOWLEDGE。ZIP SHA复核一致，纯输入probe与报告支持接口问题；待适配及电子态接续，整份保留。|
|20261118-121643-daily-final-alas-delivery-and-paused-run-resourc.md|1 refinement，暂停中留跑作业结束；2 duplicate，PR同head/attempt；3–4 supersession，AlAs最终产物与分析。|CURRENT、RUNS、C-112补充。核心统计独立复算，终态/检查点复用原回执；日报仍含资源/权限记录，保留原输入。|
|20261119-013314-moving-ion-rt-tddft-source-audit-of-remote-main.md|1 new，固定SHA源码审查；2 conflict，移动基连接及不同路径缺修；3 refinement，原入口占用留交接。|KNOWLEDGE、AG、VERSION_LINEAGE。11份源码片段SHA逐份对照aab242完整commit匹配，数学例与材料验收分列。共享主题README属其他写者，中央知识入口新增链接，原输入保留。|

核证结果与边界

- AlAs外推CSV共401点，独立复算χ²均值−83.4598929227、峰峰/均值13.28580679%；Al C2均值0.531732583920、峰峰/均值37.14093911%。六支原生exit0，细/粗3301/1651帧；保留双步长h²假设和三正场拟合边界。见[数据](../../../../../analysis/alp-alas-cross-force-coefficients-20261009/ilp64-k16/AlAs-full-extrapolation.json)。
- K22终态12失败、0完整对照。末支及两条AlAs只有signal9证据，未统一归因OOM。已被原owner接办并结束常规轮询；新诊断/明确修复及重试授权才触发后续。见[最终回执](../../../../../data/fd-matched-linear-20261106/nonlinear-k22/failure-audit-20261116-final.json)。
- R04已接受前缀与5.42fs中点拒绝核到原生exit134和比较JSON，两条raw的process_pause.json均记录用户SIGSTOP。收尾新回执确认12:39内存态已丢失且原owner已释放预留，仍暂停。01a004fc已诊断，无重复通知。见[唯一原入口](../../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)。
- PR8321由收尾11/19 12:37回执覆盖旧ASE失败/403状态，11条workflow及两个文档状态均成功；本审核回执完整head与所有状态。GPU保持用户暂停，021未构建。

发布前检查包括受影响Markdown新增链接、14列TSV及新增ID、diff和54841/54936代表检索。只归档已完全覆盖的同步handoff；初冻其余9份变化正文及全部SessionEnd保留。未重新运行科学作业。

收尾并发追加

[收尾冻结](2026-11-19-closing-manifest.json)另增4份delta变化和4个SessionEnd，队列变为91/706。

|源文件与条目|分类及证据处置|目标|
|---|---|---|
|20260924-213354-multi-occupied-static-cn-test.md #735|supersession，暂停后内存态丢失、原owner已核两份预留释放；缺原生退出码|CURRENT、AG-86；[中断回执](../../../../../analysis/quasistatic-defect-theory/history/pt-material-20261104/mos2-raw-9p6fs-post-pause-interruption-20261119.json)|
|20261116-171628-publish-issue8285-spin-current-pr-after-independ.md #12|supersession，同完整head的ASE attempt2及11工作流、两个文档检查成功，原根因仍未定|CURRENT、AG-83；[CI回执](../../../../../data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/ase-ci-20261117/ci-final-20261119.json)|
|20261119-013314-moving-ion-rt-tddft-source-audit-of-remote-main.md #4|refinement，有限温输入/热浴/COM及变胞image shift审查追加；仅源码及标量层证据，材料验收待做|KNOWLEDGE原审查链接；保留输入|
|20261119-123820-daily-pr8321-ci-clearance-and-suspended-referenc.md|new，收尾冻结时仅frontmatter、无条目；按并发写入保留|abacus-3原owner|

收尾三份追加正文整份均保留，已有字节冻结不授权清理新增内容；4个新增SessionEnd保留待独立覆盖。下一轮以收尾清单比较，原未决处置链继续有效。
