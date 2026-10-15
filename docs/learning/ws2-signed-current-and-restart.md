# WS₂ 符号分解、时间平均与续跑

维护正文在项目 `analysis/ws2_shift_current_summary_20261013/`：`TEST_INTENTS.md` 按六个科学意图组织，`RUN_INVENTORY.md`区别19个RT主作业、工程重试与PyATB。48283是eta-only PyATB控制；老80Ry/W9-S7零场不能替代100Ry/W10-S10的新系列零场。

## 平滑与标量提取分开

rise展示用完整窗centered T/2T/3T积分，不零填充、不拟合单调；Dojo2.80eV T=1.477023fs，2T为展示主窗并保留raw/1T/3T敏感性。晚窗标量需相位锁定完整周期并报告2/3/5周期敏感性；两者不是同一问题。±E偶投影只去奇响应，保留2omega。SG15/user-W单+E主要残余是omega，不能只滤2omega再叫DC；T随后T/2只是额外平滑。

同频+E代理SG15 174.35与Dojo166.00不隔离赝势；Dojo2.80eV ±E五周期209.41也未证明时间收敛。各自实测T±.01fs检验显示Dojo稳而SG15振荡，不能称趋势一致。SG15缺匹配-E/zero及RT/PyATB二维单位归一化，见C-100、AG-69。

## 续跑失败链

| 作业 | 已记录事实 | 后继/尚需检查 |
|---|---|---|
| 54064–54066 | explicit restart找不到STRU_MD_0，exit127 | 私有restart目录修正→54071–54073；不改原25fs输出 |
| 54071–54073 | 报告exit0但仅step501/25fs一行，checkpoint仍500 | 正常结束不代表50fs完成；estep_shift % estep_per_md=0且md_nstep1导致循环停住 |
| 54089–54091 | 仅estep_per_md改1000后重新提交 | 本审SSH关闭，当前未核；先查step>501、完整25–50fs、Restart_td1000与576份g1001及续接缝 |
| 54067 | SG15 -E从头50fs，与continuation分开 | 保留提交/历史running快照，不当作今日状态 |

原25fs远端报告有step500及1152个WFC文件，局部snapshot缺文件不证明远端无法续跑；仍须兼容INPUT/STRU/KPT/binary。布局目录名mp2op32/mp32op2误导，按日志64MPI×1OMP/32MPI×2OMP认定；取消的partial计时不是完整生产benchmark。原始资源、输出和重试来源不覆盖。
