"""Apply bounded ledger organization; preserve external pending and other writers."""
import pathlib,json,re,collections,csv,hashlib
R=pathlib.Path(__file__).resolve().parents[5];D=R/'work/research-ledger/docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,s):p.write_text(s.rstrip()+'\n',encoding='utf8')
def add(p,s):write(p,p.read_text(encoding='utf8').rstrip()+'\n\n'+s)
items=read(A/'2026-11-05-review-items.json')
groups={'20260924':('R04','AUDIT_GAPS.md#AG-86','PT材料及求解器：短窗有条件结果，当前暂停'), '20261014':('R02','AUDIT_GAPS.md#AG-83','RI修复、撤回结构优化及新超时'), '20261016':('R03','VERSION_LINEAGE.md','子群集成尚未合入main'), '20261029':('E03','KNOWLEDGE.md','Note选择及基准文字边界'), '20261030':('R07','AUDIT_GAPS.md#AG-90','阶跃与有限脉冲分开验收'), '20261102':('E03','PROJECT_MEMORY_PROTOCOL.md','失败续办和资源观察'), '20261104':('R02','AUDIT_GAPS.md#AG-91','自旋电流/SOC边界')}
conf={'20260924':{545,549,551,552,554,556,564,594},'20261014':{120,126,133,138},'20261030':{34,41,46,53,61,65,67}}
new={'20260924':{574,581},'20261014':{135},'20261030':{58,59,70,71},'20261104':{1,2,5,6,7,8},'20261102':{1,4}}
sup={'20260924':{544,557,561,572,585,586,589,592},'20261014':{113,117,118,119,123,127,130,132,134,137,139,140},'20261030':{39,40,44,45,48,49,51,54,55,56,57,68,69},'20261102':{3},'20261104':{4}}
for x in items:
 k=next(k for k in groups if x['input'].startswith(k));t,d,g=groups[k];i=x['item']
 c='conflict' if i in conf.get(k,set()) else 'new' if i in new.get(k,set()) else 'supersession' if i in sup.get(k,set()) else 'refinement'
 support='provisional/open; historical author evidence retained, not independently rerun'
 if (k=='20261014' and i in (111,113,114,117,118)) or (k=='20260924' and i in (586,592,593,594)) or (k=='20261030' and i in (39,40,61)) or (k=='20261104' and i in (4,7)):
  support='supported-artifact-identity/scoped; 2026-11-05-artifact-evidence.json; no general scientific acceptance'
 if k=='20261102':support='supported-policy/scoped; owner outcome checked; new reservation recurrence recorded separately'
 x.update(classification=c,evidence_disposition=support,topic=t,destination=d,coverage='represented with explicit boundary',group=g)
# Literal PowerShell `n malformed bullet was attached to item 5; give it explicit coverage without rewriting input.
extras=[{'input':'20261102-134900-failure-owner-follow-through-rule.md','record':'literal-backtick-n-observation-authorization','classification':'new','evidence_disposition':'supported-user-authorization','destination':'PROJECT_MEMORY_PROTOCOL.md','coverage':'three-round trial is tracked only in automation memory; contained verbatim in frozen item 5'}]
write(A/'2026-11-05-item-classification.json',json.dumps({'baseline':'2026-11-02-input-manifest.json','reuse':'unchanged item hashes reuse prior classification chain; not acceptance or cleanup','counts':collections.Counter(x['classification'] for x in items),'items':items,'nonstandard_records':extras},ensure_ascii=False,indent=2))
write(A/'2026-11-05-item-classification.md','# 逐条分类\n\n原文、hash、证据处置和目标见[JSON](2026-11-05-item-classification.json)。另显式覆盖一条被字面量`n前缀遮住的观察授权；不修写外部原件。\n\n| 输入/条目 | 分类 | 目标 |\n|---|---|---|\n'+'\n'.join(f"| {x['input']}:{x['item']} | {x['classification']} | {x['destination']} |" for x in items))
p=D/'CURRENT.md';s=p.read_text(encoding='utf8');write(D/'history/CURRENT-before-2026-11-05.md',s)
s=s.replace('更新：2026-11-02。','更新：2026-11-05。').replace('audits/2026-11-02-unified-project-memory-audit.md','audits/2026-11-05-unified-project-memory-audit.md')
s=s.replace('PT候选已进入实际producer/GeneralAmbient工程fixture，最终本地65b03处于用户暂停；旧history材料负结果保留，最终整版/FalseTrue caller与材料门未过（AG-86）。','用户恢复后，PT已发布aa13并取得MoS2同INPUT 1.12fs材料对照，随后再次暂停；旧history负结果保留，Si后段Hermitian门失败及闭环预测精度/成本仍open（AG-86）。')
s=s.replace('补偿旧远端9f6ea682与本地65b03暂停节点分开','补偿旧65b暂停快照与后继aa13材料结果分开，当前仍暂停')
s=re.sub(r'- \*\*当前调度核查\*\*：.*', '- **本轮运行核查**：HSE54628/54627配对已交付，54637结构优化无明显提速且被用户撤回；新235作业731199超过24h被杀，日志停在电子125，14fs目标未完成。BTO54697/98/54717调度完成但产物待原负责人验；54699/54718运行，54719–21排队。见AG-83/90及本轮只读回执。',s)
s=s.replace('补偿65b03保持暂停，GeneralAmbient为显式域扩展而非精度修复，Strict负门及最终整版/材料门仍open（AG-86）','补偿aa13再次暂停，GeneralAmbient边界及短窗外精度/成本、Si后段拒绝仍open（AG-86）')
s=s.replace('HSE RI修复的一段1fs比较与重启接缝/移动离子力分别待验（AG-83）','HSE RI的一段1fs配对已交付；新鲜进程重启缺陷、EXX力与新731199截断分别open（AG-83）')
s=s.replace('先收敛原始dark电流与匹配谱再裁决机制','保持阶跃谱已有交付，用户要求的有限脉冲三幅值/母态分叉仍在续办；完全无场dark不再默认必需，保留raw再裁决机制')
write(p,s)
add(D/'AUDIT_GAPS.md','''## 受影响缺口的现行覆盖

- **AG-83**：54626→54628唯一修复重提与B54627的14–15fs配对已完成，37份raw哈希复核一致；共同J−dP/dt残差仍在。54637同节点结构改动仅−0.24%墙钟，用户撤回该优化，保留历史。新731199.mu01在235被PBS 86400s时限终止，日志电子125/GV2，缺应用退出回执，未完成14fs。原负责人01a1392d已收到本轮证据和用户不主动添加服务器时限的纠正；待实际处理/明确重试门。HSE/PBE0新进程restart exit139已报告8280，无有效接缝轨迹；不由CI通过关闭。证据：[HSE配对](../../../../analysis/hse-bvk-boundary-audit-20261018/review-20261102/README.md)、[结构对照](../../../../analysis/hse-bvk-boundary-audit-20261018/structure-20261102/README.md)、[超时](audits/2026-11-05-pbs-terminal.txt)。
- **AG-86**：旧65b未发布/无材料结果为历史。恢复后正式构建与本地短窗材料链推进至aa13；同INPUT r6/r7均28步1.12fs，provider1654→724，outer109不变，墙钟背景不同。短窗结果不证明普遍高阶/稳定提速；Si全PT在.68fs后被Hermitian门拒绝，.64fs误差改善只属已接受前缀，闭环预测仍未实现验收。当前目标再次暂停，不派发或恢复。正文复用[frontier](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)§26–30，负结果与所有修复链留原处。
- **AG-90**：14³15fs尾窗仍不认证k收敛。54631–36保持阶跃20fs谱已交付（有限展宽须同s转换）；用户明确原目标是脉冲回偏置，故阶跃完成不能关闭有限脉冲任务。当前有效54695母态→54717–21 first-order派生restart-view；原STRU损坏及修复条件留[PLAN](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。完全无场54696已取消不补跑，零偏置脉冲54697–99仍必需；本审scheduler终态不替代实际接点/20fs谱验收。

<a id="AG-91"></a>

- **AG-91 / spin-current**：nspin2 out_current2自旋标签交换复现1.5529%末端Jz差，issue8285；SOC nspin4短Si旋转/零场控制通过并不证明绝对电流完整或电连接项抵消。out_current1遗漏通道为源码发现，未本审数值复现。复用[自旋回归](../../../../analysis/hse-bvk-boundary-audit-20261018/spin-current-20261104/README.md)与[SOC](../../../../analysis/hse-bvk-boundary-audit-20261018/soc-current-20261104/README.md)；此前“无SOC runtime”仅历史，不能据nspin2缺陷外推SOC。
''')
add(D/'KNOWLEDGE.md',r'''## 当前方法入口补充

- 保持阶跃的离散Laplace电导转介电采用同一$s=\gamma-i\omega$：$\epsilon(s)=1+\sigma(s)/(\epsilon_0s)$；有限脉冲必须使用实际有限场分母。唯一[脚本及报告](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-k14-final-20261103-laplace/REPORT.md)，旧实频分母版本已被取代。
- 不默认追加完全无场dark或扣背景；零偏置加脉冲对照与dark不同。用户要求、first-order和14/20fs母态条件统一在BTO PLAN，不另建流程。
- PT相同候选fresh/原方程/Gram/H门与材料P/J误差分开；same-step previous-SCF猜测只作初值，跨源码比较须显式身份过渡及相同实际场。脚本和结果只维护在frontier原入口。
- Note选用MoS2图B（轴标倍率），未据此替换unsuffixed主图；benchmark文稿不能将斜场+对称重构写成逐分量相除，两个步长不证明普遍h²，O(dt⁴)余项需额外假设。复用[Note原目录](../../../../analysis/systematic-rt-manuscript-20261021/)。
- WSL独立监督与资源终态释放见[唯一方法](../../../../studies/research-ops/local-wsl-runs.md)。本轮旧6核预留消失后新4核预留再次残留，原负责人实查后释放；不能仅用消息送达证明修复有效。
''')
add(D/'IDEAS.md','''## I-062 后继范围

全文与Pro意见综合入口为[原综合稿](../../../../analysis/autonomous-rt-research/bias-field-literature-20261030/fulltext-cycle-20261104/synthesis-draft.md)：A保留待修模型干预，B优先理论基准，TPA当前重叠H1/H2停止推进。作者全文/勘误/近邻证据与Pro意见分开，13篇入库不等于本审独立完成全文科学复核；不据模型意见提交科学作业。用户要求解释论文同时交代计算方法和偏置耦合，复用现有paper-evidence约定。
''')
add(D/'VERSION_LINEAGE.md','''## 后继版本与被撤回候选

私有baf201aed结构整理经54637后由用户撤回，aa98配对及历史结果保留；公开PR8170后继96a1统一direct Center2镜像、0cb2修两自旋HR/hRS2存储、55a099样式更新。更晚7c4头仅原负责人报告；本审不宣称当前CI全绿。新731199绑定96a1，不追认后来spin修复。

PT：65b→ecb overlap support→438诊断→01d repeat→37ce frozen-gap→1a632 fresh Y→fb383显式内阈值→4e288原方程残差→7479猜测core→aa13 same-step猜测。完整SHA/二进制/INPUT沿原[frontier](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)及回执；本审独立重哈aa13 binary f0ec885fe891e1ecafb774892c8a6c4a7e8562934b59e8230918e21e7acf6acf一致。当前暂停。

main远端仍06e679f01ca1727939663c2da08d580c960c60b4。本地子群集成候选未合并，普通路径计时参数、HSE构建中断、续算接缝比较仍未完成；负责人已确认暂停并释放资源。唯一[候选入口](../../../../analysis/full-field-subgroup/main-integration-20261105.md)，不以局部Si文件一致认定合并完成。
''')
add(D/'TEST_FAMILIES.md','''## 后继验收门

- TF-HSE-RI：54628/B54627为1fs实现回归，54637仅结构对照；新731199为不同fresh14fs目标且被时限截断；restart8280和spin8285分开。
- TF-PT-MATERIAL：MoS2同INPUT 1.12fs短窗、显式inner/outer阈值与same-step猜测条件；Si.68fs后拒绝保留。模型阶数不替代材料门。
- TF-BTO-BIAS-PROBE：保持阶跃谱与有限矩形脉冲分开；后者0.05fs、三幅1e-4/1e-3/1e-2、关后20fs、first-order及14/20fs母态身份，以PLAN最新协议为准。
''')
p=D/'PROJECT_MEMORY_PROTOCOL.md';s=p.read_text(encoding='utf8').replace('队列为空时静默退出；','pending与SessionEnd两队列皆空时跳过合并；用户已授权的三轮规则观察独立执行，轮次和效果仅维护在自动化memory.md；')
s+='\n\n服务器提交脚本不主动加walltime/--time等时限；仅站点强制或用户明确指定例外，省略字段仍核默认限制。预计≤24h的工程授权边界不等于调度时限。具体用户纠正及原字节保护证据见本轮审计；根AGENTS为唯一项目规则源。\n';write(p,s)
print(json.dumps(collections.Counter(x['classification'] for x in items)))
