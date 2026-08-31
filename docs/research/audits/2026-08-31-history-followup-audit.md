# 2026-08-31 历史会话补充审计与人工处置

状态：本批会话候选内容已分类；科学未决项转为明确的账本缺口，不等于所有计算已通过科学验收。没有提交、重提、取消或重跑科学作业。

## 用户决定与覆盖范围

- 用户明确要求放弃三个无 transcript 的标记：`01a00404-38ae-7533-bfb1-32e9ff233009`、`01a00414-9929-7df1-a13b-9a830a79ec1d`、`01a04df2-e181-7e11-9b14-0e3cac7be98d`。处置为 **abandoned-by-user**，不是“找回记录”或“审计通过”。原始 marker 保存在本报告的输入清单，可恢复。
- 用户确认任务归属问题已经修复。`20260828-214546-repair-imported-codex-task-assignments` 两条内容以 **user-confirmed** 合并；本轮没有退出应用、修改索引或独立复验重启后的 UI。
- 继续审计 `01a004fc...`、`01a00afd...`、`01a01f8d...` 的8月28日前科学历史。三份 transcript 首条 session ID 匹配；分别提取27、112、89条 final，按内容 SHA 去除继承重复后136条，全部映射到下方19个主题组。逐条索引、时间、哈希与重复关系见 [清单](2026-08-31-history-input-manifest.json)。8月28日后的增量由同日首轮报告覆盖，不重复合并。
- 起始账本 HEAD `32ab9bad6ec82bca24f7819f0a3eb6abf32ddbf7`；旧 delta base `784324e61b63f3ddea450b9d12479df882e46310` 与此次用户确认不冲突。

## 只读证据

2026-08-31 12:06–12:17 +08:00，按已知 Job ID 查询125。67条历史调度记录中55条 `COMPLETED 0:0`，12条 `CANCELLED by 32029`：错误 tend 的48544–48549，以及被完整输出版本替代的48671–48676。取消是历史状态，不是本轮动作。另核实48699和48778四个数组子任务均完成。

- [调度、INPUT与J/P日志哈希](2026-08-31-history-remote-evidence.txt)
- [提交脚本中的 executable 路径](2026-08-31-history-submit-scripts.txt)
- [力、电场、结构及KPT哈希](2026-08-31-history-force-input-hashes.txt)

共389项远端文件哈希，其中359项在当前目标资产树找到字节相同副本。未匹配项不是自动证明文件损坏：一些只下载过力/电场而没有日志；k扫描的 INPUT/KPT 也不全在本地。清单逐项保留空匹配，不用摘要填充缺失的原始证据。对已取消且复用目录的48671–48676，当前目录 INPUT 属替代作业，不能据此复原被取消版本。

### 版本身份

- k扫描的提交脚本指定 endpoint-H/S `da4918481ee7ad1589ebe644eae74318974eff5c`，binary SHA-256为 `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`（同日首轮已实测）。
- HfO₂强/弱场、截断及MoS₂ stable dt提交脚本指定 d862 stable executable。本轮SHA-256仍为 `96373b8455ac0e0855219b5d53c862f40ccb697103d3fe4e288a55b209e22f9e`。正式已运行源码为 `d862dd86693234f7e3bbf51e2961cbaa44702fb3`，GitHub stable tip `8c887b6f6e1185201b7d5c0e4eaab66683a6910b`，祖先关系通过。
- **旧 stable 目录的 source checkout 已推进**：`/public/home/hlx/zya/opt/abacus-patched/beta7-insulator-stable-d862dd866-20260815/source` 当前clean HEAD为探索性 `c94d250cc3a18754a6a60bbfcc5003b09a8f25f3`，父提交 `971b1eb85010d9693516d693cba5d00b16bd3767`，再父为d862。不能把目录名、当前HEAD和当年binary混为同一版本。未将c94认作GitHub正式版本。
- HfO₂投影48743–48746使用正式 `de6c49fe1fde02409c638f8415f19f41120f4a7f`，binary SHA-256 `4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`；独立de6 source目录的clean身份由同日首轮核实。
- Berry打印精度烟雾48699只记探索性验证：源码 `971b1eb85010d9693516d693cba5d00b16bd3767`，verify binary实测SHA-256 `7768c5673aa9ff7792b84ab9d5961a58a992c873939a4374f6eb96f64ed9451a`。不是正式科学扫描。
- 本地投影后处理脚本与 `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4` 对应文件900行在换行标准化后完全相同；原始 blob 不同，不能宣称字节相同。GitHub projection tip保持cadbc。

### 函数级复现

复用原脚本的数值函数，排除绘图入口；未覆盖现有结果。验证脚本见 [只读复核](2026-08-31-verify-history.py)。环境为bundled Python3.12、NumPy2.3.5；投影5项合成测试所需SciPy1.18.1仅装入系统临时目录。

1. MoS₂ k扫描四个比例与12行收敛指标逐项复现：k12/16/20/24的过原点斜率为 `0.9526380892/0.9484795171/0.9454071215/0.9438837352`。k20对k24的J、P、dP/dt相对RMS分别 `0.00855%/0.16066%/0.16178%`；加密k未消除约5%的幅值差。旧脚本实际选取500个共同样本，标签0.05–25 fs；物理初态时间偏移尚须统一，不能把此复现等同严格端点积分验收。
2. MoS₂预测器比较的16行标量、6行逐点差异全部复现。后来的 `all_dt_scalar_metrics.csv` 使用 `(step-1)*dt`；早期 `dt_scalar_metrics.csv` 的部分积分/平台数值存在时间轴旧口径，当前优先使用前者。二阶拟合或某步长“可用”只限已测场/版本/观测量，不推广成通用步长上限，也不据此宣布寄生模态根因已定位。
3. HfO₂ `c=1e-4` 的 `.05/.10/.15 fs` 原始J/dPdt斜率复现为 `1.266634/2.091412/3.510446`。先对J和P曲线作 `.05/.10` 二阶外推，再比较，得到斜率 `0.7939127604`、积分比 `0.8103372049`、峰值归一残差RMS `11.42332687%`。比值型标量的漂亮外推不能替代完整曲线收敛。截断独立性与时间步独立性是两项不同验收。
4. 投影后处理5项合成测试通过。HfO₂现存汇总中 `.01 fs` 的残差约 `3.70–3.73e-12`、`.02 fs` 约 `1.03–1.22e-11`；本轮不重跑1521-k完整投影。没有匹配零场及E²标度时，只登记未校准数值泄漏诊断，不能称真实激发数或严格物理上界。

## 历史主题逐组处置

索引前缀F=`01a004fc`，A=`01a00afd`，B=`01a01f8d`。继承重复项通过清单指向首次出现处。

| 组 | final索引 | 分类与持久处理 |
|---|---|---|
| H01 | F1–2 | refinement；两个独立脚本 `multi_erf_temp.py`、`direct_erf_temp.py` 存在，brentq反解与直接参数模式分开；不恢复旧mode开关或旧默认值。 |
| H02 | F3–10 | refinement/unsupported；早期力拟合由C-026覆盖。局部ΔF/ΔE及二次拟合的线性系数不是严格零场证明；图形剪裁不构成物理证据。 |
| H03 | F11–17 | new/provisional；48440–48443完成、INPUT哈希记录；强场力资产可定位，极弱场原始力未在目标树匹配，历史CSV仅保留为未独立复现。声学求和小不约束各原子误差。 |
| H04 | F18–23 | duplicate/unsupported；GUI操作、临时GitHub可达性不进科学账本；寄生模态解释只保留hypothesis。 |
| H05 | F24–25 | duplicate；HSE历史相位讨论由C-001/C-024和现有谱系覆盖，不掩盖后来发现的history frame缺陷。 |
| H06 | F26–27 | refinement；Richardson依赖相同物理场与渐近阶数，不能由两个点自证二阶。 |
| H07 | A28–30 | new；k20/k24产物和数值确已处理，新增C-033，撤销“尚未下载/处理”的过时待办。 |
| H08 | A31–43 | refinement；stable dt身份登记；PyATB W2/W3/场参数只作谱代理，相关定义由field learning覆盖，不推广为激发电子数。 |
| H09 | A44–56 | new/supersession；预测器与加密dt数值复现；48544–49已取消，48550–55为tendfix替代。修正后的时间轴覆盖早期积分口径。 |
| H10 | A57–65 | new/provisional；48556–61、48590–93完成，强/弱场及预测器分组登记；泛化的DFPT效率倍数和最优dt未独立证实，不提升为结论。 |
| H11 | A66–78 | refinement/unsupported；连续高斯谱、因果截断、FOH频谱及候选场比较归入现有learning；“Gaussian通用最优”不作为已证明的项目结论。 |
| H12 | A79–91 | new/supersession；48684–92及48697/98已完成；c1e-4为该历史扫描保守选择，c1e-3仅有条件通过。C-034保存完整曲线外推失败；旧绝对时间平台均值被统一u窗方法替代。 |
| H13 | A92–94 | refinement；971b Berry精度烟雾仍是探索性；frozen-SCF参考是讨论方案，不与已实现的冻结H/S投影混写；HSE设计文档不代表生产修复。 |
| H14 | A95–105 | new/refinement；active mask/同frame/残差投影后处理及测试有代码依据；HfO₂结果不能当可分辨激发或严格上界，新增C-035及明确缺口。 |
| H15 | A106–112 | duplicate/unsupported；PyATB物理量与W2/W3边界由既有field learning覆盖；一般半导体解释不变成新增科学事实。 |
| H16 | B66–68 | new/supersession；累计墙钟估计不升级成本基准；48671–76取消、48678–83替代的事实进入RUNS，禁止复用现目录INPUT冒充被取消输入。 |
| H17 | B69–81 | refinement/provisional；打印量化不等于数值振荡唯一来源；固定离子预测器和求和规则不证明零误差。HfO₂大步长、平台及截断结论保持条件性。 |
| H18 | B82–86 | new/provisional；48743–46及离线48778数组已完成；源/二进制/输入明确。力、Berry振荡和平台窗敏感性保留现存表，不挑单一窗口声称介电高精度。 |
| H19 | B87–89 | supersession/duplicate；提出的HfO₂验证矩阵未作为已运行事实登记；后来改为MoS₂，48784–90及其零场/E²结论由C-029/C-030覆盖。 |

每条候选均已有保留、排除或未证实处置。因此三个有记录marker可以在推送核对后结束本次会话审计；未决科学问题继续由AUDIT_GAPS-2/6/12/19跟踪，不再留一个含糊的“整段历史未审计”标记。

## 合并与清理条件

- delta原文仅status改merged归档；报告清楚区分用户确认与本轮独立验证。
- 更新CURRENT、CLAIMS、RUNS、TEST_FAMILIES、KNOWLEDGE、VERSION_LINEAGE、AUDIT_GAPS及学习材料。正式源码、INPUT和结果保持不变。
- 只有验证、commit、push和GitHub完整SHA一致后，才按清单SHA检查并删除1份外部delta及6个marker。3个marker属于用户放弃，另3个属于已分类审计；不可合称六个“科学审计通过”。恢复来源是Git归档delta和本报告输入清单。
- 剩余科学缺口不是本次队列清理的遗漏：严格J/P一致性、HfO₂零场Born、投影噪声基线和部分历史原始文件关联仍开放。没有据此自动追加计算。

提交前验证：100条RUNS均14字段且run key无重复；27份inbox ID无重复；claim/idea/test-family ID检查通过；15个变更文件的9处Markdown文件链接存在，表格列数、UTF-8与数学块检查通过；84份登记资产、7个队列输入哈希不变；归档delta正文仅status不同。数值复核及5项投影合成测试通过，`git diff --check`通过，正式源码工作树clean。账本分支为 `docs/research-dialogue-ledger-20260805`；提交后完整SHA与远端核对结果由交付及automation memory记录，避免自引用提交SHA。
