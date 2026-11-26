# 11月26日统一审计与整理

[冻结清单](2026-11-26-input-manifest.json)对照[11/23基线](2026-11-23-input-manifest.json)，98份pending、799个SessionEnd；7份delta、44个marker变化，846个对象未变。2份缺席与上次已归档记录对应。未变未决处置复用[上轮报告](2026-11-23-unified-project-memory-audit.md)。变化marker路径为{'可读': 7, '未提供路径': 37}，本轮没有独立完整会话覆盖，全部保留。

|源文件|条目与分类|核证处置和目标|
|---|---|---|
|20261117-163624-bto-biased-relaxed-structure-package-review.md|20 refinement：构型尺度与粗细谱敏感性；21、25 new/supersession：.025fs原始构型四谱；22、26 supersession：55086完整弱谱；23–24 new/refinement：55177/8和44e9版本；27–32 conflict/refinement：追加构型异常、原坐标/平移/全k对照及网格力；33–35 supersession/new：官方修正回移、3dfda6和55204；36–38 conflict：强力未验收、235三档失败和rank RSS；39–40 new：235 ILP64构建及重跑、55214。|CURRENT、AG-90、C-114/C-113补充、RUNS、VERSION_LINEAGE、TEST_FAMILIES。光谱独立复算通过；短对照及构建沿原回执，原坐标修复后验证和在途轨迹仍缺，整份保留。|
|20261120-142749-alas-gap-primitive-force-propagation-threshold-s.md|25 new静态Born对照；26–28 new零初速/冻结/热初速续算；29 supersession主线集成；30–32 new/refinement零/热初速85fs完整；33 new制备释放矩阵。|CURRENT、RUNS、VERSION_LINEAGE、TEST_FAMILIES。已核两份result各1251续算端点/10次checkpoint及接缝误差，零初速CSV2127点0–85.04fs；跨温度观察限两轨迹。734310–327未全部验收，整份保留。|
|20261123-124724-daily-bto-mobile-progress-and-mos2-deliveries.md|1 refinement：BTO当时进展；2 duplicate：上轮.05fs初猜光谱已核；3 refinement：暂停跟进时留跑产物。|复用11/23处置及后继完成记录，CURRENT/RUNS按新结果更新；历史暂停指令范围仍保留，整份未独立核全。|
|20261123-141805-rt-task-board-desktop-launcher-and-evidence-view.md|1 new看板入口和来源；2 refinement刷新/队列覆盖；3 refinement远端分析字段校正。|KNOWLEDGE引用原README；本轮4项test_board_refresh回归通过、检查离线入口和来源文档。未重开桌面服务核三来源实时状态，完整使用交付沿原作者证据，输入保留。|
|20261123-221056-tbg-thz-layer-energy-plan.md|1 new方案；2 conflict/refinement小模型未过选层判据。|IDEAS、CURRENT、AUDIT_GAPS。读取reach/summary与移动/独立层/加密原始结果族及报告，保留插值和谱平移失败；未独立全文核文献模型及重算全部动力学，科学接受限停止判断，输入保留。|
|20261124-123336-daily-bto-weak-spectrum-and-mos2-full-trajectory.md|1 supersession：55086交付；2 refinement：55177/8当时在途；3 supersession：两初速85.04fs交付；4 refinement：新.025fs对照。|CURRENT、RUNS、C-114。55086所有metrics独立重算一致，MoS2CSV谱差复算一致；历史源和后继事实按观察时点分列。整份保留未全覆盖的远端核验记录。|
|20261125-115235-daily-bto-terminal-review-and-mos2-release-resul.md|1 conflict：55177/8新失败；2 conflict：235 OOM/节点中断；3 refinement：.016V/Å三路释放、.1力门跳过；4 duplicate：TBG负结果。|AG-90、RUNS、CURRENT、IDEAS。核原PLAN及abacus-3失败键已派且原owner实际诊断；新构建重跑已登记，无重复通知。E016交付CSV可读、范围有界；全批验收仍缺，保留输入。|

实际整理和核证

- 更新8个配置中央入口，新增16条运行/批次索引，更新5条既有运行状态，14列TSV不变。正文继续引用原分析和PLAN，新增的不同参照构型及步长条件写入C-114补充。
- BTO55086从归档原生时序在系统临时目录执行已有verify_spectra.py，完整metrics与既有JSON逐项相同，3–10eV跨窗/展宽差0.43–0.51%。[唯一结果](../../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/weak-bias-55086/REPORT.md)
- MoS₂新.025fs四条run.exit均0；从CSV复算16fs后窗1–8eV相对L2为0.004665828617335299，匹配原JSON。原.05fs/.0322%对应初猜参照，时间步敏感性仍限制定量归因。[新旧对照](../../../../../analysis/excitation-spectra/history/mos2-strong-bias-20261120/REPORT.md)
- MoS₂两份85fs续算回执均有1251帧、10个checkpoint且列明接缝误差；零初速CSV有2127端点、0–85.04fs。释放三路的沿场改善不外推面外运动。原batch完整验收未关闭。[运行矩阵](../../../../../submissions/primitive-force-threshold-screen-20261120/mos2-finite-t-ey-ramp/bias-preparation-20261124/submission.json)
- 看板4项刷新/结果证据测试通过，桌面现场和全部来源实时连通本轮未重验。TBG停止判断限原模型，未将12–13%可达比例写成跃迁概率或泵后选层成功。

未决及下次触发

55177追加构型初始异常由原owner诊断并回移修正，55212原坐标短段待验；55178强构型未过门，55214补测；55204原始/已验力构型谱在途。235733803/4 OOM与733805节点中断已有原owner接办，734333/4/5使用正式ILP64重跑并保存逐rank RSS，尚待20fs/WFC/接缝。原失败键（作业号+status或原生日志+owner01a1ac3e）已派及有后继，故不重复通知。R04/GPU暂停沿用原决定。

检查新增Markdown链接、TSV列数/ID、diff和代表检索；本轮仅只读核证与轻量复算，无科学作业动作。7份变化delta均含未完整独立覆盖或未决项，本轮不归档清理；所有SessionEnd保留。
