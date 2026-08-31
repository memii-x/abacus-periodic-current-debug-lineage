# 2026-08-31 跨任务项目记忆统一审计

状态：可核实部分合并；仍有证据覆盖阻塞。未提交、重提、取消或重跑任何科学作业。

## 输入与审计边界

- 仓库：`git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`。
- 固定账本：`work/research-ledger`；分支 `docs/research-dialogue-ledger-20260805`。
- 起始HEAD与GitHub完整SHA均为 `784324e61b63f3ddea450b9d12479df882e46310`，工作树clean；6份delta的base均相同，无旧base冲突。
- 6份pending delta、11个SessionEnd marker，原始输入哈希、完整marker内容与重点资产哈希见 [输入清单](2026-08-31-input-manifest.json)。采集时间为2026-08-31 11:36 +08:00。
- 仅按当前队列审计，不重扫全部历史对话。已审计过的任务以8月25日/28日报告作为先前覆盖，重点核对后续增量；首次进入本轮的导入历史不被这些报告自动覆盖。
- 原根 `FIELD_METRICS_KNOWLEDGE_BASE.md` 已迁为项目根下 `studies/field-design/README.md`。归档delta保留当时路径；当前入口与学习文件使用现路径。

## 证据核验

### 运行状态和版本

2026-08-31 11:16:55 +08:00，仅执行125的 `sacct -X` 与指定Job的 `squeue`：

| Job | scheduler state | ExitCode | 解释 |
|---|---|---|---|
| 48422 | COMPLETED | 0:0 | 2026-08-16 18:55:16结束，匹配负场 |
| 48423 | COMPLETED | 0:0 | 2026-08-16 07:07:28结束，但只有5 fs |
| 49028 | RUNNING | 0:0（未终态） | 2026-08-30 01:46:31开始；不能把暂存ExitCode写成成功完成 |
| 49118 | PENDING (Priority) | 0:0（未终态） | 未开始，无科学结果 |
| 49119 | PENDING (Priority) | 0:0（未终态） | 未开始，无科学结果 |
| 49120 | PENDING (Priority) | 0:0（未终态） | 未开始，无科学结果 |

另外只读复核48743–48746、48784–48790均为COMPLETED 0:0；不据这些已结束批次盲目重提。

GitHub标准SSH22本轮可用。`ls-remote`核对endpoint-H/S tip为 `da4918481ee7ad1589ebe644eae74318974eff5c`，projection tip为 `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4`；本地 `merge-base --is-ancestor de6c49f... cadbc5ca...` 返回0。125的projection source HEAD为 `de6c49fe1fde02409c638f8415f19f41120f4a7f` 且clean；旧服务器Git不支持 `-C`，改用固定目录内只读检查成功。

二进制SHA-256实测：

- WS₂ executable：`/public/home/hlx/zya/opt/abacus-patched/beta7-occupied-midphase-endpoint-hs-da4918481-20260804/bin/abacus_beta7_occMid_endpointHS_da4918481_125`；`1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`。
- MoS₂ executable：`/public/home/hlx/zya/opt/abacus-patched/td-projection-active-mask-de6c49f-20260823/bin/abacus_td_projection_de6c49f_125`；`4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`。

INPUT完整SHA已登记RUNS.tsv。49118/19/20本地和远端逐一一致，依次为 `a618ed28447f85497f7e7f8b634521fb405a4cfc0817f2ab126c0220ce53cfc5`、`5d1e959b0703855a24270025aeadbd73527eebd7c928d3c50e3d480f0a1fe243`、`64d3c8cccc1b319a18db4a32290050caf2dc985101a5bd80c9561e7b2d5e987b`。49028远端SHA为 `538cf8df94b13de08b75f83be64e5fde7b9e649a6a5014f2af0df80e28806d36`；与48423的INPUT diff只有 `estep_per_md:500 -> 2500`。

### 本地可复现结果

- WS₂现有分析脚本依赖本环境未装的matplotlib/scipy；没有运行绘图main或改写产物。通过AST抽取原脚本未修改的数值函数，并复用tddft-polarization已有loader/read_stru，使用明确常数复核数值。晚期偶电流 `3.311186444331672e-7 au`、相位半差 `2.4832829568064853e-9 au`、电导率 `209.40995266310927 µA·Å/V²` 与summary一致。
- 前5 fs只有4个完整周期窗口，偶电流 `6.686547260565738e-8 au`、估计42.28785；短窗正场步长差max/RMS与summary一致。48423远端current为501行，现有loader末端为5.00 fs；不按行数自行增加一传播步。
- 历史对话另提到短窗正场均值差0.137%；用当前脚本的共同过零窗口，`.05/.01 fs` 均值为 `2.844586207792353e-7/2.84828596169025e-7 au`，约0.130%。该未固定窗口的历史百分比不进入claim；保留“不能判断晚期DC收敛”的边界，不人为修饰成一致。
- `analysis/field-metrics-audit-20260830/check_interval_metrics.py`直接运行通过：二次函数MSE、固定c/kh缩放、2048/4096积分细化、erf曲率界、FFT复谱中点相位、DC总阶跃。对应TF-FIELD-METRICS；不属于科学作业。
- 只采纳已核验的指标定义，不整体认证草案。草案§1把总步数写成 `estep_per_md*(md_nstep-1)` 并称md_nstep=1只有初态，与da491谱系的48422/48423实测冲突。该未限定版本的推广被拒绝，AUDIT_GAPS-16保持open。
- 所有局部脚本与产物哈希见输入清单；它们位于项目工作资产中，不因记入账本而获得正式源码身份。

### 文件和会话证据

根当前仅有 `.project-memory.yaml`、AGENTS.md、PROJECT_MAP.md三个普通文件；两处studies入口和10份archive/docs文档存在。源码与账本起始工作树均clean。公式政策以当前AGENTS“优先美元分隔符、不强制改写历史”替代早期禁止规则。

本轮不把历史搬迁前后的文件数/字节数、公式批改统计、预览器版本或重启后UI归属提升为重新核实的事实；它们只保留在原文，非持久审计结论。没有为此再移动或删除项目资产。

额外核实的保护点：f086缓存中存在完整对象 `b7ddf1a1ad8fa55570458cafd4f394817fe2a92e`；metric-capture bundle存在且SHA为 `8bce41c37a1bcb12a53123817a1962b774b185866a48e8ea4f5de7b0047e8e1b`。本轮未证实其GitHub覆盖，保留不删。MoS₂ k20/k24原始目录存在；HfO₂ legacy-staging的INPUT_dt015实为first-order，不能当原始基准输入。

SessionEnd transcript按首条session_meta核对自身ID；部分文件包含fork继承的其他session_meta，不能因最后一条是父任务就判身份错误。3个无路径marker在sessions/archived_sessions按完整ID文件名查找仍无匹配；不推断其对应任何重命名任务。

## Delta逐条分类

item按原文bullet顺序。`merged`表示各条已被覆盖或明确排除，不表示所有历史描述获得科学背书。

### A — 20260828-214546-repair-imported-codex-task-assignments

| item | 分类 | 处理 |
|---:|---|---|
| 1 | conflict | 两个任务transcript存在，但本轮缺双索引及重启后归属验证；不认定修复闭合，外部delta保留pending。 |
| 2 | refinement | 保存“运行中应用状态可能与持久记录不同，最终需重启验证”的未决交接，不修改应用状态；见KNOWLEDGE/AUDIT_GAPS-17。 |

### B — 20260828-222055-ws2-2-80ev-dt-and-matched-field-results

| item | 分类 | 处理 |
|---:|---|---|
| 1 | refinement | 48422/48423终态、INPUT和本地产物再次核实，更新RUNS。 |
| 2 | new | 晚期偶响应复现，进入C-031；保留零场/幅值/步长边界。 |
| 3 | conflict + supersession | 排除48423作为25 fs控制的旧解读，进入C-032；不否认作业成功完成。 |
| 4 | new | max/RMS复现，只记录5 fs共同窗口，不当晚期收敛。 |
| 5 | new | 4窗口早期偶响应复现，只作瞬态估计。 |
| 6 | refinement | 49028正式INPUT/binary/branch核实；PD快照由当前RUNNING细化，进入RUNS/I-015。 |

### C — 20260830-164314-unified-electric-field-metrics-knowledge-base

| item | 分类 | 处理 |
|---:|---|---|
| 1 | duplicate | 跨任务发送本身不持久记录；共同入口覆盖其用途。 |
| 2 | refinement | field card的时间窗、参考谱、相位、测度和投影参考约束进入KNOWLEDGE/learning。 |
| 3 | new | c/q1、驻点误差、Gh积分、I2、Wp幅值与投影口径经过脚本/定义核对，进入learning。 |
| 4 | supersession | 原根路径已被studies入口取代；原文不改，当前引用更新。草案时长公式不获通用认证。 |
| 5 | refinement | W2/W3只作线性响应代理；不作为电子数或总电子百分比。 |
| 6 | refinement | 接受指标分层；收紧“最终激发验证”为有条件投影诊断，dt²须独立阶数证据。 |
| 7 | duplicate | 不同slow分母边界已由C-030和8月28日核验覆盖；补用户可读学习说明。 |

### D — 20260830-165435-checkpoint

| item | 分类 | 处理 |
|---:|---|---|
| 1 | new | 独立脚本6类测试通过；进入TF-FIELD-METRICS/learning。 |
| 2 | refinement | 明确FFT(slopes)与增量求和的h及相位口径；旧幅值CSV不升级为复谱误差。 |
| 3 | refinement | 各谱参照与Nexc/W限制纳入learning；未验证的跨版本时长公式进入open gap。 |
| 4 | supersession | v0.2统一入口的定义采用，但现路径是studies/field-design/README.md，非根文件。 |

### E — 20260830-174705-markdown-math-compatibility-policy

| item | 分类 | 处理 |
|---:|---|---|
| 1 | supersession | 早期强制公式转换政策由item7替代；机械转换计数仅归档，不作为当前规则/本轮复核。 |
| 2 | refinement | 根配置/入口、studies与archive结构核实；历史行数不作持久结论。 |
| 3 | duplicate | 阅读器限制为版本相关历史说明，不在科学账本新增当前产品能力结论。 |
| 4 | duplicate | 用户级扩展/关联设置不在本轮修改或重新认证，仅保留原文。 |
| 5 | refinement | root-imports/root-loose现目录核实；19文件搬迁历史与计数不重述为本轮无损证明。 |
| 6 | refinement | 文件落点和必要provenance规则以当前AGENTS/PROJECT_MAP为准。 |
| 7 | supersession | 采用当前宽松分隔符规则；不继续机械改写历史文档。 |
| 8 | duplicate | 当前AGENTS已是权威入口；编辑行数和压缩过程不再成为账本内容。 |
| 9 | refinement | 当前归位入口/关键保留资产进入KNOWLEDGE与gap；789文件及548374387 bytes只留原文，不替代哈希provenance。 |

### F — 20260831-010431-mos2-kpoint-ramp-validation-submission-20260831

| item | 分类 | 处理 |
|---:|---|---|
| 1 | duplicate + refinement | 已知旧Job终态再次只读核实；不盲目重提。 |
| 2 | new | 三组INPUT本地/远端哈希、KPT/STRU/脚本及manifest核对；进入RUNS/测试族。 |
| 3 | refinement | 真实Job ID和binary核实，当前仍Priority排队；只记提交/身份，不提升结果。 |
| 4 | refinement | 历史CRLF失败作为提交脚本行尾注意事项归档；本轮不提交来复现实验，不产生Job。 |
| 5 | new | k/ramp对照下一步进入CURRENT/I-025；无匹配零场时只作投影诊断，不提前接受二阶假设。 |

## SessionEnd分类与清理范围

| 完整session ID | 分类 | 覆盖与动作 |
|---|---|---|
| 019fe233-ef48-7112-8825-a31527d5ce8f | refinement | 8月25日先前审计、B及本轮目录保护覆盖；短窗0.137%不提升。远端提交核对后可清。 |
| 019ff511-371e-70f2-ad60-16132d6d96b2 | refinement | 8月25日审计已覆盖旧科学内容；新增目录认领由E与gap18覆盖，可清。 |
| 019ffa67-5285-7502-afdb-d6f707d8b833 | refinement | 8月25日审计覆盖旧内容；f086对象/bundle等保护边界已记录，可清。 |
| 01a00404-38ae-7533-bfb1-32e9ff233009 | conflict | transcript缺失；保留pending-review。 |
| 01a00414-9929-7df1-a13b-9a830a79ec1d | conflict | transcript缺失；保留pending-review。 |
| 01a004fc-81fc-7e43-83e5-e6e208d0326c | conflict + refinement | 新增目录认领和legacy-staging输入风险已覆盖；导入历史的预测器/HfO₂科学内容尚缺逐项版本/输出复核，保留marker。 |
| 01a00afd-22b5-70c0-99f6-174950ea3086 | conflict + refinement | C/D和目录认领已覆盖；早期HfO₂扫描科学provenance未全部核实，不因一个新delta清全任务marker。 |
| 01a00c0f-8859-7691-94d4-f376548ce624 | duplicate | 内容是8月25日统一审计，报告与commit552d3f1已存在；可清。 |
| 01a01f8d-c5c0-7891-bcd3-6e9bf2487c68 | conflict + refinement | C/F及新对照已覆盖；早期HfO₂投影/扫描历史尚需精确运行身份审计，保留marker。 |
| 01a04816-a786-77a0-b389-ee13fc2327df | supersession + refinement | 8月28日审计由既有报告覆盖；后续E和资产保护已覆盖，未决marker保留；可清。 |
| 01a04df2-e181-7e11-9b14-0e3cac7be98d | conflict | 新增无路径marker，按完整ID未找到transcript；不猜任务归属，保留。 |

## 合并、检查和阻塞

- B–F五份delta正文原样归档到inbox，仅status改merged；A继续外部pending。尚未核实的历史内容不以归档动作冒充确认。
- 更新CURRENT/CLAIMS/RUNS/IDEAS/AUDIT_GAPS/KNOWLEDGE/VERSION_LINEAGE/TEST_FAMILIES与一份learning；没有修改科学源码、INPUT或结果。
- 仅在格式、14字段TSV、ID唯一性、链接、diff检查通过，commit/push及远端完整SHA一致后，清理上述5份delta和5个已覆盖marker；删除前复核输入SHA未变化。marker原文可从输入manifest恢复，delta可从Git归档恢复。
- 最终保留1份delta与6个marker：缺transcript、导入历史科学provenance未完整覆盖、任务最终归属证据不足。它们不是新的科学作业失败；恢复原始证据/逐项只读审计或获得明确人工处置决定之前不清除。
- 草案时长公式、迁移输入身份和小场投影可分辨性保持open，不猜结论。GitHub推送若失败，本轮外部队列全部保留。
- 提交后的完整SHA、远端核对结果和最终工作树状态由本轮交付与automation memory记录，避免自引用提交哈希。

提交前实测检查：5份归档delta通过skill validator，正文与输入仅status不同（换行标准化比较）；45条RUNS均14字段；26个inbox ID及claim/idea/test-family ID无重复；16个变更文件中3处Markdown本地链接、12张表列数、数学块分隔与UTF-8检查通过；输入/重点资产哈希保持不变；`git diff --check`通过。
