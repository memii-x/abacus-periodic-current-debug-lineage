"""One-run organization script; consumes frozen local snapshot, no remote mutations."""
import pathlib,json,os,re,collections,hashlib,subprocess,datetime
R=pathlib.Path(__file__).resolve().parents[5];L=R/'work/research-ledger';D=L/'docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,s):p.write_text(s.rstrip()+'\n',encoding='utf-8')
def add(p,s):write(p,p.read_text(encoding='utf-8-sig').rstrip()+'\n\n'+s)
items=read(pathlib.Path(os.environ['TEMP'])/'abacus-20261029-items.json');m=read(A/'2026-10-29-input-manifest.json')
groups={
'20260924':('R04','AG-86','补偿实际接线、零场负结果与后继候选'),
'20260929':('R01/R05/E03','C-111','匹配非线性、初值与稿件采用历史'),
'20261017':('R07','I-062','候选降级及研究问题边界'),
'20261026':('R02','C-110','PBE严格J/P与交付'),
'20261028-004835':('R01','AG-87','PYATB匹配设置与截断'),
'20261028-155039':('R01/R05','AG-88','TZDP单幅值和失败短窗'),
'20261028-163543':('R05','AG-88','AlAs条件外推'),
'20261028-165252':('E03','AG-89','三任务试点与责任交接'),
'20261028-192848':('R05','AG-89','AlAs接缝与六轨迹交付缺口')}
sup={
'20260924':{4,7,10,14,18,21,24,25,26,438,440,443,445,446,452,453,455,459,461,462,468,470,471},
'20260929':{101,106,109,110,119,121,124,126,128,129,132,133,135,136,138,141,142,143,144,145,146,147,149,150},
'20261017':{83,86,89,93},'20261028-004835':{4,7,9,13,15,18,23,25,26},'20261028-165252':{4,6,7,8,9}}
conf={'20260924':{442,448,450,454,463,464,465},'20260929':{104,151}}
new={'20261028-004835':{1,2,6,8,12,14,17,20,22,24},'20261028-165252':{1},'20261028-163543':{1}}
for x in items:
 key=next(k for k in groups if x['input'].startswith(k));topic,rec,title=groups[key];i=x['item']
 cls='supersession' if i in sup.get(key,set()) else 'conflict' if i in conf.get(key,set()) else 'new' if i in new.get(key,set()) or key=='20261026' else 'refinement'
 support='provisional/open';verification='正文/依赖已定向审阅；未独立重现全部测试、拟合、远端产物或文献原件；原条件和负结果保留。'
 if key=='20261026':support='supported-scoped';verification='12源hash匹配，强场377点raw独立复算；当前英/双语正文与六交付文件hash核对，替换已落实。'
 if key=='20260929' and i in (110,149):support='supported-artifacts/provisional-estimate';verification='AlP collection与Li provenance共154源hash匹配；summary与报告数值一致，未独立全量拟合，不验收收敛。'
 if key=='20261028-004835' and i==26:support='supported-delivery';verification='当前TeX/PDF/ZIP五hash匹配；不等于PYATB参数收敛。'
 x.update(classification=cls,classification_basis='显式后继取代旧状态/采用' if cls=='supersession' else '保留相反证据及未决归因' if cls=='conflict' else '首次记录的运行/方法事实' if cls=='new' else '同一问题的新条件、证据或交接补充',support=support,verification=verification,topic=topic,destination=('IDEAS.md#' if rec.startswith('I-') else 'CLAIMS.md#' if rec.startswith('C-') else 'AUDIT_GAPS.md#')+rec,coverage='represented-open' if 'provisional' in support else 'represented-scoped',group=title)
counts=collections.Counter(x['classification'] for x in items)
write(A/'2026-10-29-item-classification.json',json.dumps(dict(audit='2026-10-29',baseline='2026-10-26-input-manifest.json',changed_item_count=len(items),classification_counts=counts,unchanged_body_count=sum(x.get('items',0) for x in m['pending_inputs'])-len(items),reuse_rule='Exact body hashes reuse 10/26 and its prior baseline chain; unchanged unresolved evidence stays open.',items=items),ensure_ascii=False,indent=2))
lines=['# 逐条审计覆盖','完整原文、hash、五类分类、证据处置与主归属见[JSON](2026-10-29-item-classification.json)。','| 输入/条目 | 分类 | 证据 | 主归属 |','|---|---|---|---|']
for x in items:lines.append(f"| {x['input']}:{x['item']} | {x['classification']} | {x['support']} | {x['destination']} |")
write(A/'2026-10-29-item-classification.md','\n\n'.join(lines[:2])+'\n\n'+'\n'.join(lines[2:]))
# Preserve prior entry before changing only affected current paragraphs.
write(D/'history/CURRENT-before-2026-10-29.md',(D/'CURRENT.md').read_text(encoding='utf-8-sig'))
s=(D/'CURRENT.md').read_text(encoding='utf-8-sig').replace('更新：2026-10-26。','更新：2026-10-29。').replace('audits/2026-10-26-unified-project-memory-audit.md','audits/2026-10-29-unified-project-memory-audit.md')
s=s.replace('当前97fd74c仍未发布、误差界与材料caller验收仍缺（AG-85）','后继9f6实际接线已发布，但零场增长与causal-history负结果使稳定性门未过；本地bc76 adaptive候选领先远端，未验收精度（AG-86）')
s=s.replace('新补偿develop36741仅本地，Hartree probe四文件dirty保留。','补偿develop远端9f6ea682与本地bc76f806分开，旧36741/97fd状态仅属历史快照。')
addtext='''## 本次涉及主题的当前入口

- **R01/R05 非线性与初值**：LiNbO3匹配18签名轨迹与AlP完整六轨迹已有派生产物和身份hash；Li二阶64.8077 pm/V、AlP有符号−51.4452 pm/V仍带双步长、幅值和平台条件。线性改用own native Q0；旧mean3与旧采用保留历史（C-111）。AlAs六轨迹交付未由本审确认（AG-89）。
- **R01 PYATB**：HfO2同矩阵10/40eV截断对比显著改变epsilon，不能把旧差异直接归为RT误差；40eV更高上限收敛及原参考身份仍open（AG-87）。
- **R02 J/P与Note**：377点PBE/SG15/TZDP强场raw复算及英/双语示例替换已核实，C-110；旧HSE产物保留。
- **R04 补偿**：实际SCF/AA接线进展与零场失败分开；r3主动取消的exit1不当自发SCF失败，adaptive仅为未验收候选。使用AG-86的唯一工程/科学边界。
- **R07 候选**：InSe和BTO均回到有条件机制预研，四入口继续开放；不再把旧InSe-first当当前优先级（I-062）。
- **E03 续办**：三任务试点F3已落实，F1故障原因未定，F2由原负责人接回；本次审计不重复派发或启动watchdog（AG-89）。
'''
write(D/'CURRENT.md',s+'\n'+addtext)
add(D/'CLAIMS.md','''<a id="C-110"></a>

| ID | 状态 | 记录 | 证据 | 边界与下一步 |
|---|---|---|---|---|
| C-110 | supported-scoped-reproduction/delivery | PBE/SG15/TZDP MoS2 +Ey .016V/Å、K12²、dt.04fs、377点0–15.04fs：严格raw midpoint J/dPdt峰差−.100372%、RMS.431481%、积分−.054443%；当前Note英/双语均已采用。 | [复算与hash](audits/2026-10-29-artifact-evidence.json)；[唯一分析](../../../../analysis/current-polarization-consistency/dojo-tzdp-jp/SG15_stronger_README.md) | 无平滑/缩放/移时；弱场x/K24/order1不是单变量场强对照；旧.001V/Å候选为DZP，不能冒作TZDP。 |

<a id="C-111"></a>

| ID | 状态 | 记录 | 证据 | 边界与下一步 |
|---|---|---|---|---|
| C-111 | supported-artifacts/provisional-estimate | 匹配Li18签名轨迹派生chi2=64.8077168pm/V；AlP六条23–31fs双步长派生有符号chi2=−51.445208pm/V，Al1/P1力系数+.264808/−.264843eÅ/V。当前Note采用有据，替代C-109相应旧估计；线性采用own Q0。 | [唯一方法与条件](../learning/matched-response-and-causal-history-boundaries.md)；[hash核对](audits/2026-10-29-artifact-evidence.json) | 本审验证原始来源hash与已有结果，不独立全量重拟合；两步长不证明阶数，三幅值不排除更高阶，时间SD不是误差条。AlAs未据此接受。C-109保留为10/26旧交付快照。 |''')
add(D/'AUDIT_GAPS.md','''<a id="AG-86"></a>
86. **实际补偿接线不等于稳定性。** 远端develop完整SHA `9f6ea6828f96c7c5f900c093ca53cdfc829eeba4` 已核；本地clean `bc76f80644fc8c6d7086f1cd988e1d6ba59dac1d` 领先远端。GS joint H/rho接受修复后r3进入TD，但零场F/J增长，主动取消exit1与自发失败分开。因果history合成回归保留红门；phase alignment、改stencil、冻结trial-H和缩放未证明物理稳定。adaptive/history35节点与小步长局部阶数只属条件工程证据；最新材料记录不完整且含非标准`[run/open]`尾段，保留原delta。当前方法/负结果唯一正文见[补偿入口](../../../../analysis/quasistatic-defect-theory/scf-tight-reassessment-20261023.md)，原事件/条件见[逐条覆盖](audits/2026-10-29-item-classification.json)。AG-85的97fd状态只保留为旧时点，不再作为当前阻塞描述。

<a id="AG-87"></a>
87. **PYATB参照与截断。** HfO2同矩阵1.1.2/K13/eta.1的10eV/.01结果xx/zz=4.448131/4.051542，40eV/.01=5.132643/4.751867；细步长和版本对比不能替代上限收敛。当前Note K35结果5.132619/4.751847的文件hash已核；旧参考的实际Input/矩阵未知，其他材料SCF1e-7、Li K10对RT K12、MoS2真空约定继续保留。见[唯一参照分析](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/hfo2-pyatb-matched/README.md)、[光学方法](../../../../studies/rt-tddft-dialogue-knowledge/10-pyatb-optical-convergence.md)。本轮125 SSH关闭，未更新作业终态。

<a id="AG-88"></a>
88. **TZDP短窗不补成平台。** LiNbO3单幅值signed有效64.378635pm/V含高偶次且两个初态独立；AlP54381/AlAs54382失败短窗原因未核。AlAs9.99fs/6.87%平台场的TZDP/DZP比.919574只支持条件预测−77.6656pm/V，不是实测平台或误差区间；设置、阈值、k和binary差异保留。原始链接和hash见[逐条覆盖](audits/2026-10-29-item-classification.json)。

<a id="AG-89"></a>
89. **续办试点与会话覆盖。** [唯一当前登记](../../../../studies/research-ops/followup-pilot-20261028.md)：F1 54373历史signal9不确定根因；F3六交付文件及PBE正文已核；F2原负责人接回不等于分析交付完成，restart endpoint一致不替代全时域影响检查。本审6项125查询unverified，未派发重复任务、改自动化或触发科学恢复。304 markers逐个记录路径/ID/hash，可读10、null256、missing38；未独立完整覆盖的全部保留，不能凭相关delta清理。''')
# Rewrite only the single affected idea row.
p=D/'IDEAS.md';s=p.read_text(encoding='utf-8-sig');s=re.sub(r'^\| I-062 \|.*$', '| I-062 | conditional-mechanism-prestudy / no-run-authority | InSe与BTO均不再作为默认优先题目；并行保留机制、实验未解、活跃材料、既有体系加bias四入口。 | [唯一候选审查](../../../../analysis/autonomous-rt-research/candidate-review.md)；[变化来源](audits/2026-10-29-item-classification.json) | 文献重叠是原任务报告，本审未重新全文核新颖性；BTO需决定理论/实验目标及同carrier+energy参照，短固定离子力不裁决ps松弛。 |',s,flags=re.M);write(p,s)
add(D/'KNOWLEDGE.md','''## 匹配响应、初值与因果history

[维护入口](../learning/matched-response-and-causal-history-boundaries.md)集中导航own-Q0、签名/三幅值拟合、PYATB截断和补偿负结果。正文保留在原分析；逐条科学状态由C-110/111、AG-86–89限定。旧C-109为历史交付，不覆盖当前Note；初值、方法、采用和物理接受分别记录。''')
add(D/'VERSION_LINEAGE.md','''## 补偿实际接线与本地后继边界

10/29 GitHub HTTPS完整ref：main `06e679f01ca1727939663c2da08d580c960c60b4`；compensation develop `9f6ea6828f96c7c5f900c093ca53cdfc829eeba4`。该线实际joint-acceptance科学binary按历史回执为`1efcefedb05bbaf397bb3a9d5a5d5c284d637a292d2da239451bf8e863c0cea2`，本审未重新hash WSL executable。当前本地clean `bc76f80644fc8c6d7086f1cd988e1d6ba59dac1d`及adaptive binary仅本地报告，不能冒作远端正式版本；1370412/34159c/8df39b/bc76及C++11/gnu++14区分见AG-86和逐条分类。原97fd/36741叙述仅属历史，负结果不删除。''')
add(D/'TEST_FAMILIES.md','''## 匹配分析与负门的后继范围

- TF-LINBO3-SIGNED-TIGHT：18轨迹、native .1fs共同网格、own-Q0、每时刻E²+E⁴及odd 1+3/1+3+5再Richardson；.05只作一致性检查，三点三参数不是独立验证。
- TF-ALP-ALAS-TIGHT-PLATFORM：AlP六轨迹23–31fs已形成条件估计，重试身份仍逐run保存；AlAs25–33fs交付不由本审推断完成。
- TF-COMPENSATION-CAUSAL-HISTORY：raw/comp匹配zero、GS joint acceptance、跨步反馈、实际F/J稳定和局部kernel阶数分门；synthetic retry成功不代替material精度。详AG-86。''')
write(L/'docs/learning/matched-response-and-causal-history-boundaries.md','''# 匹配响应与因果history的证据边界

本文只集中方法入口；结果正文在既有分析中维护。

- 初值采用本轨迹native Q0；旧三点均值结果保留在[baseline sensitivity](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/baseline-sensitivity/report.html)，不能把确定性早期变化称独立噪声。
- [Li匹配分析](../../../../analysis/linbo3-sg15-dojo-field-zero-20260929/nonlinear-parity/dt-convergence/report.html)：own-Q0后正负半和/差，每native共同时间跨幅值拟合，再作匹配h²外推与窗口统计。chi3的9.87(11.48)×10⁻²¹m²/V²是1+3+5与1+3两种模型，不是统计误差；三幅值拟合三系数是插值，高R²不验证模型截断。
- [AlP完整六轨迹](../../../../analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/complete-series-20261028/README.md)：23–31fs、81帧、正号yz三幅值，原始响应先(4Q.01−Q.02)/3再拟合；保留符号与逐原子值，不做ASR。两步长假定h²而非证明，endpoint接缝一致只属必要检查。
- [PYATB匹配参照](../../../../analysis/linear-response-convergence/bec-materials/dojo-235/hfo2-pyatb-matched/README.md)：固定SCF矩阵后再隔离版本、optical grid、eta、omega上限和domega；40eV不因10/40差异变小自动收敛。六材料SCF/光学网格和RT网格分别保留。
- [严格J/P脚本](../../../../analysis/current-polarization-consistency/dojo-tzdp-jp/plot_sg15_stronger.py)：native forward差分对应midpoint、端点J平均、raw梯形积分；无拟合缩放/平滑/移时。跨方向/basis/k/order不作场强单变量结论。
- [因果history负门](../../../../analysis/quasistatic-defect-theory/causal-history-zero-field-stability.md)：每步inner/H/Gram闭合不排除跨步增长；真实SCF、局部阶数、zero稳定性、驱动精度和总成本分别检验。adaptive continuation只能提供候选稳定机制，不能凭35节点或小步长kernel阶数宣称材料通过。

来源：[本轮逐条覆盖](../research/audits/2026-10-29-item-classification.json)。本轮只复算C-110，不重新执行科学轨迹或全量张量拟合。
''')
add(D/'PROJECT_MEMORY_PROTOCOL.md','''## 本次受影响的兼容说明

统一续办按原任务入口和负责窗口去重；“消息成功/负责人接回”分别不能等同产物已应用/科学交付。普通任务不运行index build重写中央索引；pending只记持久变化。v2 topic/@route为提示，不修写历史原文以迎合格式。非标准typed尾段仍显式审计并保留原件；不借parser漏项宣称全份覆盖。旧研究任务卡不作为每轮必填契约，现行根AGENTS的任务续办/交付范围优先。''')
print(json.dumps(dict(classifications=counts,items=len(items)),ensure_ascii=False))
