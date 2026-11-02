"""One-run organization; never executes scientific programs or edits frozen inputs."""
import pathlib,json,os,collections,re,csv,hashlib
R=pathlib.Path(__file__).resolve().parents[5];L=R/'work/research-ledger';D=L/'docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,s):p.write_text(s.rstrip()+'\n',encoding='utf-8')
def add(p,s):write(p,p.read_text(encoding='utf-8-sig').rstrip()+'\n\n'+s)
m=read(A/'2026-11-02-input-manifest.json');items=read(pathlib.Path(os.environ['TEMP'])/'abacus-20261102-items.json');ev=read(A/'2026-11-02-artifact-evidence.json');assert not ev['mismatches'] and not ev['missing_artifact_paths']
groups={'20260924':('R04','AUDIT_GAPS.md#AG-86','补偿/PT工程、负门和暂停'),'20261014':('R02','AUDIT_GAPS.md#AG-83','HSE RI候选与配对作业'),'20261017':('R07/E01','IDEAS.md#I-062','偏置探针、源码候选与方法边界'),'20261028-165252':('E03','PROJECT_MEMORY_PROTOCOL.md','续办与后台排障'),'20261028-192848':('R05','CLAIMS.md#C-112','AlAs六轨迹'),'20261029-154627':('E03/R02','CLAIMS.md#C-112','Note采用、ASR和图件版本'),'20261029-174444':('R05','KNOWLEDGE.md#alas-periodic-force','周期力敏感性'),'20261030-175845':('R07','IDEAS.md#I-062','固定离子偏置机制范围'),'20261030-194038':('R07','AUDIT_GAPS.md#AG-90','谱窗口与异常终止'),'20261030-215733':('R03/R07','CLAIMS.md#C-113','BTO网格/子群与原始背景')}
sup={'20260924':{473,477,478,484,488,491,500,507,508,514,515,517,522,524,526,533,535,536,537,539,542,543},'20261017':{97,98,100,102,105,106,109,110,112,113,114,115,116,117,119,120,121,122,123,124,125,128,129,132,134,135,138,139,140,141,143,144,145,146,148,149,153,160,161},'20261028-165252':{11,12,13,14,15,16,19,21,22,23,24},'20261028-192848':{3,4,5},'20261029-154627':set(range(1,4))|set(range(6,17))|set(range(18,26)),'20261030-215733':{1,2,4,5,6,10,11,12,14,16,17,20,21,22,24,25,27,28,30,31,32}}
conf={'20260924':{474,480,485,487,489,492,541},'20261017':{136,152,155,156,157,158,159},'20261030-194038':{5,6,7},'20261030-215733':{13}}
for x in items:
 k=next(k for k in groups if x['input'].startswith(k));topic,dest,title=groups[k];i=x['item'];cl='conflict' if i in conf.get(k,set()) else 'supersession' if i in sup.get(k,set()) else 'new' if k in ('20261030-175845','20261029-174444') or (k=='20261017' and i in (96,104,107,130,133,147,150,151,154)) else 'refinement'
 support='provisional/open';verification='定向审阅原文与相关产物；不独立认证全部历史测试、拟合、外部文献或实时状态。'
 if k=='20260924' and i in (531,534,540,541,543):support='supported-engineering/open-material';verification='原native/MPI日志和记录commit源blob核对，当前65b03 clean实查；不重跑测试，材料门未过、暂停有效。'
 if k=='20261028-165252':support='supported-policy/scoped';verification='现行根AGENTS与唯一research-ops入口匹配；本审启动已确认iWAN恢复125；01:00-10:00已取代旧窗口。'
 if k=='20261028-192848' and i>=5:support='supported-artifact/conditional-fit';verification='44文件collection与当前summary/series身份核对；保持h²假设及缺四符号/零场边界。'
 if k=='20261029-154627':support='supported-current-artifacts/historical-revisions';verification='三材料ASR源hash核对，当前图/包记录读取；旧样式为被取代历史，A/B尚待选择；本审未重新渲染。'
 if k=='20261029-174444':support='supported-scoped-reproduction';verification='series SHA匹配，独立复算8组给定频率最小二乘常数/方差/周期，差0；不重新选频或替换正式系数。'
 if k=='20261030-175845':support='supported-design-scope';verification='既有plan/candidate-review一致；为研究策略，不是机制验证或新增执行授权。'
 if k=='20261030-215733' and i in (24,25,30,31,33):support='supported-snapshot/open-convergence';verification='1501行快照、INPUT/STRU/KPT/runtime与程序收尾核对，平台统计复算一致；14³最新仅核程序终态，未宣布k收敛。'
 if k=='20261014' and i>=109:support='supported-submission/open-paired-result';verification='只读scheduler+应用日志：A54626已编译但check-input Bus error exit7，B54627正常收尾，配对结果未成立。'
 x.update(classification=cl,support=support,verification=verification,topic=topic,group=title,destination=dest,coverage='represented-with-explicit-boundary',classification_basis='相反证据或未决不一致' if cl=='conflict' else '后继结果或决策取代旧状态，原条件保留' if cl=='supersession' else '新增检索记录' if cl=='new' else '同问题条件、身份或方法补充')
counts=collections.Counter(x['classification'] for x in items)
write(A/'2026-11-02-item-classification.json',json.dumps(dict(audit='2026-11-02',baseline='2026-10-29-input-manifest.json',changed_item_count=len(items),classification_counts=counts,reuse_rule='Unchanged body hashes reuse 10/29 classification chain, not acceptance or cleanup. Author-normalized legacy kinds were reviewed by changed body.',unchanged_body_count=sum(x.get('items',0) for x in m['pending_inputs'])-len(items),items=items),ensure_ascii=False,indent=2))
lines=['# 逐条分类与覆盖','完整原文、hash、分类、证据处置及主归属见[JSON](2026-11-02-item-classification.json)。','| 输入/条目 | 分类 | 证据 | 主归属 |','|---|---|---|---|']
for x in items:lines.append(f"| {x['input']}:{x['item']} | {x['classification']} | {x['support']} | {x['destination']} |")
write(A/'2026-11-02-item-classification.md','\n\n'.join(lines[:2])+'\n\n'+'\n'.join(lines[2:]))
# Preserve old current narration before refreshing only affected paragraphs.
p=D/'CURRENT.md';write(D/'history/CURRENT-before-2026-11-02.md',p.read_text(encoding='utf8'));s=p.read_text(encoding='utf8').replace('更新：2026-10-29。','更新：2026-11-02。').replace('audits/2026-10-29-unified-project-memory-audit.md','audits/2026-11-02-unified-project-memory-audit.md')
s=s.replace('独立output-density试探HR及实际Gint工程fixture已有后继提交；9f6实际接线已发布，零场增长与causal-history负结果使稳定性门未过；本地bc76 adaptive候选领先远端，未验收精度（AG-86）。','PT候选已进入实际producer/GeneralAmbient工程fixture，最终本地65b03处于用户暂停；旧history材料负结果保留，最终整版/FalseTrue caller与材料门未过（AG-86）。')
s=s.replace('补偿develop远端9f6ea682与本地bc76f806分开','补偿旧远端9f6ea682与本地65b03暂停节点分开；集成候选cf44已发布但未进入main')
s=s.replace('AlAs 零场匹配分析及新工具','AlAs缺四符号/零场与h²假设、BTO网格/光谱及新工具')
s=s.replace('AlAs六轨迹分析交付及TZDP短窗条件预测仍open（AG-88/89）。','AlAs六轨迹已交付，χ²有符号−83.3919pm/V；Note力采用逐阶ASR、raw保留，TZDP短窗预测仍open（C-112、AG-88）。')
s=s.replace('**当前调度核查**：10/29六项125查询因SSH连接关闭均unverified，10/26快照保留[历史](history/CURRENT-before-2026-10-29.md)。不从旧完成状态推断今天的输出或科学接受。','**当前调度核查**：本审启动已确认iWAN后125可达；BTO54610/11/12/24本地完整快照及54625远端程序终态已核。HSE A54626在check-input Bus error，B54627正常收尾，尚无配对科学结论（AG-83/90）。')
s=s.replace('补偿develop远端9f6已实际接线，本地bc76 adaptive领先远端，零场增长与causal-history红门待解（AG-86）','补偿65b03保持暂停，GeneralAmbient为显式域扩展而非精度修复，Strict负门及最终整版/材料门仍open（AG-86）')
s=s.replace('**R07规划**：InSe与BTO均回到条件机制预研，四入口继续，不以旧InSe-first当当前优先级；同carrier+energy参考及新颖性待核（I-062）。','**R07规划**：BTO/MoS2固定离子bias→probe已有pilot；先收敛原始dark电流与匹配谱再裁决机制，制备历史作对照、偏置弛豫不作前置。同carrier+energy及新颖性待核（I-062、C-113、AG-90）。')
s=s.replace('**E03续办**：F3已落实，F1原因未定，F2由原负责人接回；本审不重复派发（AG-89）。','**E03续办**：F3已落实、F2 AlAs产物及来源已核，F1原因未定；本审不重复派发。Note ASR采用及图件A/B选择见C-112。')
write(p,s)
add(D/'CLAIMS.md','''<a id="C-112"></a>

| ID | 状态 | 记录 | 证据 | 边界与下一步 |
|---|---|---|---|---|
| C-112 | supported-artifacts / conditional-fit | AlAs匹配六轨迹25–33fs、三幅值E²+E⁴及.01/.02fs假设h²外推：χ²xyz=−83.3919pm/V，Note显示幅值83.4；raw κ₂Al/As=+.52699319/−.52709606e Å/V。Note对Li/AlP/AlAs的C2/C4逐阶减完整原胞均值，位于外推后、平台/同种均值前，AlAs约±.5270446。 | [唯一分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/README.md)；[ASR采用](../../../../analysis/systematic-rt-manuscript-20261021/nonlinear-force-asr.json)；[核验](audits/2026-11-02-artifact-evidence.json) | 原始力/未投影系数/极化不变；三幅值不独立认证模型截断，双步长不证明阶数，缺零场/四符号。周期力敏感性不替换正式系数。C-111旧无ASR采用仅为历史。 |

<a id="C-113"></a>

| ID | 状态 | 记录 | 证据 | 边界与下一步 |
|---|---|---|---|---|
| C-113 | supported-scoped-reproduction / k-convergence-open | BTO同9d50源、PBE/DZP100Ry、E.001V/Å、dt.01fs、15fs：8³full/12³full/12³子群完整1501行，8.4–10fs加权Jz均值−1.3687668e−8/−2.9453249e−10/−2.9452720e−10au；同12³平台差5.28738e−15、全程最大差8.24923e−13。13³子群同窗+2.1338275e−10，残余变号。 | [唯一入口](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)；[12³完整比较](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/final-20261101-2330/REPORT.md)；[13³完整尾窗](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/k13-final-20261102-0129/REPORT.md) | 本审复算现有平台统计与身份hash；子群一致性不等于k收敛。14³54625本审只核远端1501行/exit0/正常收尾，尚无新增平台分析或网格选择；raw背景保留，不平滑/扣均值。 |
''')
p=D/'AUDIT_GAPS.md';s=p.read_text(encoding='utf8');start=s.index('86. **');end=s.index('<a id="AG-87">',start)
s=s[:start]+'''86. **补偿/PT暂停与材料门。** 本地clean `65b03e335241e67284850c07983fff2396a493c3`保持用户10/31暂停；旧bc76/9f6/adaptive启动叙述仅属历史。实际producer General原native55+5skip/MPI2每rank60日志及42源blob身份本审核对；它是vnl0工程种子/两步/重建，不是KS基态、MoS2含Nonlocal、最终False/True caller或材料F/J/P精度。Strict order2 raw moment4.32438e−12>2e−12拒绝保留；GeneralAmbient显式扩展数学域，不修D/S、不放宽generator门或隐式fallback。全D合成Q/P~4但两rho细pair低于预设floor，22/24 resolved不等于全量通过。split/sign解释已被独立projector/顺序oracle取代，不当确证history/X bug；旧材料零场增长负结果保留。唯一正文为[frontier §17](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)，[逐条历史](audits/2026-11-02-item-classification.json)。恢复先解除暂停/认领，再最终源码发布、同SHA clean整版/CLI，后材料；本审不恢复。

'''+s[end:]
start=s.index('89. **');s=s[:start]+'''89. **续办与独立会话覆盖。** [唯一登记](../../../../studies/research-ops/followup-pilot-20261028.md)：F1历史signal9根因未定；F2 AlAs交付及44来源已核(C-112)，F3既有交付保留。轻量单线程复算未因他人预留停止，未修改资源登记。VPN首次no_saved_server后启动已确认iWAN恢复125，不混淆iKuuu或改未知网络。335markers逐个记录路径/ID/hash/可读状态；仅10/29自身审计会话独立完整覆盖，不能以相关delta清理其他会话。见[marker覆盖](audits/2026-11-02-marker-review.json)。旧F2未分析/125不可达为被取代状态，原文留10/29报告。

<a id="AG-90"></a>
90. **偏置谱与网格门。** MoS2 early/mid/late native剩余窗不同，共同4fs/1–11eV采样alpha差<.041%、mid/half归一sigma差<.01%仅是该分辨率pilot。BTO旧8³ probe/half在24.25/25.42fs日志SIGTERM，run.exit0为shell trap，不认证完整30.28fs；zero_probe730025与729748重试关联保留，最新PBS状态未本审核实。C-113支持同12³子群恢复及明显网格依赖，13³残余变号；14³虽本审核程序完成，仍需原负责人按compare_bias_current.py/compare_subgroup_meshes.py形成完整匹配比较再定谱网格。不提前验收吸收或k收敛，不建另一套分析。
'''
pos=s.index('<a id="AG-84">');s=s[:pos]+'''本审补充AG-83：RI mesh twist、RT EXX force skip带缺失贡献warning及对象编译均为有范围的工程记录，不支持总力验收。11/2私有A/B回执已核；A54626构建成功后在`--check-input` Bus error，scheduler FAILED7:0；B54627正常收尾exit0，不构成配对改善。缺A有效同窗轨迹及完整产物比较，由原负责人排障；本审不重提。[只读原始日志](audits/2026-11-02-remote-terminal.txt)。

'''+s[pos:];write(p,s)
p=D/'IDEAS.md';s=p.read_text(encoding='utf8');s=re.sub(r'^\| I-062 .*$', '| I-062 | fixed-ion-pilot / mechanism-open | BTO/MoS2先固定离子偏置态→匹配探针谱，再检模式投影力如何改变光学响应；制备历史为对照，偏置弛豫非前置。 | [唯一候选审查](../../../../analysis/autonomous-rt-research/candidate-review.md)；[既有机制分解](../../../../analysis/autonomous-rt-research/bias-field-literature-20261030/mechanism-decomposition-20261030.md) | 接受版Gu/Tangney PDF身份已核，原作者阅读范围不外推为普遍文献空白；VoR/SI与新颖性未本审复核。固定光子能与同carrier+energy比较回答不同问题；C-113/AG-90网格/谱门优先。 |',s,flags=re.M);write(p,s)
add(D/'KNOWLEDGE.md','''<a id="alas-periodic-force"></a>

## 匹配系数、周期力与偏置谱

[统一方法入口](../learning/bias-probe-and-coefficient-boundaries.md)导航原脚本与适用条件，结果正文留原分析。AlAs给定频率八组统计已复算；全窗选频/平移窗是敏感性，不是held-out验证，不替换Note系数。当前逐阶ASR见C-112；BTO原dark与paired response分开，网格、窗长、线性和程序终态分别核验。''')
write(L/'docs/learning/bias-probe-and-coefficient-boundaries.md','''# 偏置探针与系数采用边界

- [AlAs唯一分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/README.md)：own initial、匹配双步长、三幅值E²+E⁴；h²是假设，四符号/零场仍缺。[周期力脚本](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/probe_periodic_force.py)按场幅共享频率，各dt/species独立常数和相位；2E/3E约1.00/.67fs，全窗选频不是交叉验证。本审不执行会覆盖原结果的writer。
- [Note采用](../../../../analysis/systematic-rt-manuscript-20261021/nonlinear-force-asr.json)：匹配h²外推后完整原胞C2/C4分别减atom mean，再平台/同种均值；raw与polarization不变。投影是采用规则，不证明瞬时raw force应满足约束。C-111旧表为历史，C-112指当前；图件A/B预览尚待选择，数值曲线与样式分开。
- [BTO匹配电流](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/compare_bias_current.py)及[网格入口](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/compare_subgroup_meshes.py)：先同源binary/INPUT/STRU/KPT及连续step/共同窗；保留raw xyz，不平滑/减均值，分开检subgroup−full与12full−8full。8.4–10fs平台与9–15fs尾窗不混用；代表点数缩减与总耗时分别记录。
- [原谱实现](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/REPORT.md)：paired dark subtraction、实际probe clock、共同窗和half-amplitude。短时间不等于弱幅度；不同剩余窗峰形差可能来自分辨率。run.exit0不代替应用收尾，SIGTERM保留；zero_probe/网格不足时不推bias-versus-zero吸收。
- [模式与光谱知识](../../../../studies/rt-tddft-dialogue-knowledge/11-photoinduced-forces-soft-modes-and-bias-relaxation.md)：力与刚度、模式投影与电子通道、峰与band/k权重分开。HSE校准/PBE内部对照是策略，不扩大执行授权。
- 后台排障正文仅在[research-ops](../../../../studies/research-ops/README.md)：API/CLI→后台控件→必要前台，自行读取结果；发送成功不代表生效。轻量单线程读/拟合/绘图不因科学核数登记满停止；VPN已连接不盲目重连。静默窗口按根AGENTS现行01:00–10:00。

证据：[逐项状态](../research/audits/2026-11-02-item-classification.json)、[本审核验](../research/audits/2026-11-02-artifact-evidence.json)。
''')
add(D/'VERSION_LINEAGE.md','''## 当前候选与暂停节点

补偿本地clean `65b03e335241e67284850c07983fff2396a493c3`暂停。旧19c350de整版binary `91fab8d9c0f321c0ee2bc52f530e30fb9dfb487c7e4a51e64179dbb8a282cd5f`不含最终runtime/caller，不能绑定为65b最终binary；PT当前态导数链与旧history路线分开。恢复顺序/负门见AG-86和frontier §17。

main本审SSH22 ref `06e679f01ca1727939663c2da08d580c960c60b4`；子群集成候选 `cf44aa3690d7311e25eb9fc74916c46086854f61`已发布，Draft PR4未合入。完整PBE/HSE构建为GNU14，不称严格C++11；本地focused/MPI不替代因账户额度未启动的云matrix。角色及main→9c→8000→9d→0017见[唯一导览](../../../../studies/rt-code-maintenance/source-baselines-20261029.md)，其他分支不删除。

HSE RI私有A `5f25e4cfc979c1fa5ff9fb8ec54d343552fa6518`、B `aa98c730d83429f0983c4f1860a11a1b6c6c423b`对应54626/27；build-provenance/binary SHA见[终态日志](audits/2026-11-02-remote-terminal.txt)，A parser崩溃不冒作RT结果。
''')
add(D/'TEST_FAMILIES.md','''## 本次涉及测试门

- TF-BTO-BIAS-PROBE：固定离子PBE/SG15-DZP100Ry、9d50、dt.01fs，dark/probe/half/zero同结构网格；8³/12³full与12³subgroup分开检网格/实现，13³/14³原始背景/尾窗之后再定谱网格（C-113/AG-90）。
- TF-PT-CURRENT-STAGE：65b暂停；Strict与显式General各留门，vnl0实际producer种子不作KS/material。22/24合成阶数分辨、旧材料红门、最终远端clean整版和False/True caller分开验收。
- TF-HSE-RI-REVIEW：54626/27同窗A/B，A parser Bus error、B正常终态，配对门仍缺；force缺EXX贡献warning时不验收总力。
''')
add(D/'PROJECT_MEMORY_PROTOCOL.md','''## 现行续办与审计范围

跨项目习惯正文在用户级personal-workflow-learning，项目排障正文在research-ops，不复制点击/凭据/临时PID。日常非生产≤24h测试和已登记无人值守动作按根AGENTS身份/资源/重试门；>6CPU静默窗口现行Asia/Shanghai01:00–10:00，23:00–08:00仅历史。本记忆审计显式禁止科学submit/resubmit/rerun/cancel，不能套用一般自动化动作授权。

轻量单线程拟合/绘图可继续，不以他人预留满停止。网络失败核目标及客户端，已配置用途确认的iWAN可启动/后台连接，恢复后继续原任务，凭据/验证码才求助。用户暂停不随审计恢复。v1和未标注delta继续兼容；作者规范化kind改变hash时核body/后继关系，不为schema批改队列。目标归属不等于整份完成，SessionEnd独立核会话覆盖。
''')
# RUNS: append exact receipt-backed jobs; old 443 rows and 14 columns stay intact.
p=D/'RUNS.tsv';rows=list(csv.reader(p.read_text(encoding='utf8').splitlines(),delimiter='\t'));oldcount=len(rows)-1;newruns=[]
def run(job,system,variant,dt,source,binary,inp,host,state,level,directory,receipt,purpose,params='',retry=''):
 key='AUDIT-20261102-'+str(host)+'-'+str(job);assert key not in {r[0] for r in rows}
 notes=f'purpose={purpose}; parameters={params}; receipt={receipt}; observed=2026-11-02; science=unassessed'+('; retry-of='+retry if retry else '')
 row=[key,'TF-BTO-BIAS-PROBE' if system=='BTO' else 'TF-HSE-RI-REVIEW',system,variant,str(dt),source or 'unverified',binary or 'unverified',inp or 'unverified',str(host),str(job),state,level,directory,notes];assert all('\t' not in s and '\n' not in s for s in row);rows.append(row);newruns.append(dict(job=job,host=host,receipt=receipt,run_key=key))
for rel in ['submissions/bto-kpoint-symmetry-20261030/native9d50-125/submission-receipt.json','submissions/bto-kpoint-symmetry-20261030/native9d50-125-k13k14/submission-receipt.json']:
 j=read(R/rel)
 for c in j['cases']:run(c['job_id'],'BTO',c['case_id'],.01,j['source_commit'],j['binary_sha256'],c['hashes']['INPUT'],'125','program-finished-current-analysis-open' if c['job_id']=='54625' else 'program-finished-snapshot-reproduced','terminal-only' if c['job_id']=='54625' else 'input-raw-statistics-verified',c['run_dir'],rel,j.get('purpose','bias-dark mesh/subgroup comparison'),'PBE/DZP100Ry;'+c['case_id']+';E.001V/A;15fs;8MPIx8OMP')
rel='submissions/hse-bvk-mos2-comparison-20261019/review-20261102/submission-receipt.json';j=read(R/rel);text=(A/'2026-11-02-remote-terminal.txt').read_text()
for c in j['jobs']:
 v=c['variant'];inp=hashlib.sha256((R/rel).parent.joinpath(v,'INPUT').read_bytes()).hexdigest();part=text.split('VARIANT='+v)[1].split('VARIANT=')[0];binary=re.search(r'([0-9a-f]{64})  /public/.*/abacus_std_para',part).group(1)
 run(c['job_id'],'MoS2-HSE',v,.04,j['identity'][v]['commit'],binary,inp,'125','check-input-bus-error-exit7' if v=='a' else 'program-finished-unassessed','source-build-terminal-verified',c['run_dir'],rel,j['purpose'],'DZP/HSE;K12;scf1e-7;4MPIx16OMP;14-15fs')
for sub in ['dzp-relax-235','scf-dzp-235-20261030','scf-dzp-235-20261030-clean']:
 rel=f'submissions/bto-bias-probe-20261029/{sub}/submission-receipt.json';j=read(R/rel);run(j['job_id'],'BTO',sub,'n/a',j['source_commit'],j['binary_sha256'],j.get('input_sha256'),'235','reported-parser-failed' if sub=='scf-dzp-235-20261030' else 'receipt-reported-complete','local-receipt-not-current-PBS',j['remote_run_dir'],rel,j['purpose'],'PBE/DZP;K8;100Ry',j.get('supersedes_job_id',''))
rel='submissions/bto-bias-probe-20261029/rt-dzp-235-20261030-clean/submission-receipt.json';j=read(R/rel)
for c in j['cases']:
 state='current-PBS-unverified' if 'zero' in c['case_id'] else 'reported-normal-dark' if c['case_id'].endswith('bias_dark') else 'SIGTERM-incomplete-shell-exit0'
 run(c['job_id'],'BTO',c['case_id'],.01,j['source_commit'],j['binary_sha256'],c['prepared_input_sha256'],'235',state,'receipt-and-local-report',c['remote_run_dir'],rel,j['purpose'],'PBE/DZP;K8;100Ry;30.28fs;probe.0002/.0001',c.get('superseded_job_id',''))
 if c.get('superseded_job_id'):run(c['superseded_job_id'],'BTO',c['case_id']+'-old',.01,j['source_commit'],j['binary_sha256'],c['prepared_input_sha256'],'235','reported-dispatch-stuck-cancelled','historical-retry-receipt',c['remote_run_dir'],rel,'zero-probe original dispatch','same input as730025;superseded-by730025')
write(p,'\n'.join('\t'.join(r) for r in rows));write(A/'2026-11-02-run-coverage.json',json.dumps(dict(old_rows_unchanged=oldcount,new_rows=newruns),ensure_ascii=False,indent=2))
# One bounded diagnostic has complete scoped coverage. Mixed inputs remain pending.
name='20261029-174444-alas-periodic-force-diagnostic-and-estimator-sen.md';p=pathlib.Path(m['pending_root'])/name;raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()==next(x['sha256'] for x in m['pending_inputs'] if x['name']==name);q=D/'inbox'/name;assert not q.exists();q.write_bytes(raw.replace(b'status: pending',b'status: merged',1));assert raw.split(b'---',2)[2]==q.read_bytes().split(b'---',2)[2]
print(json.dumps(dict(items=len(items),counts=counts,new_runs=len(newruns),archive_candidate=name),ensure_ascii=False))
