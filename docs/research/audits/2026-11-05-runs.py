import pathlib,json,csv,hashlib
R=pathlib.Path(__file__).resolve().parents[5];D=R/'work/research-ledger/docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
p=D/'RUNS.tsv';rows=list(csv.reader(p.read_text(encoding='utf8').splitlines(),delimiter='\t'));old=[r[:] for r in rows];seen={r[0] for r in rows[1:]};coverage=[]
states={x['job']:x.get('scheduler','unverified') for x in read(A/'2026-11-05-scheduler.json')['jobs']}
def add(key,system,variant,dt,source,binary,ih,host,job,state,path,notes,receipt):
 if key in seen:return
 row=[key,'TF-BTO-BIAS-PROBE' if system=='BTO' else 'TF-HSE-RI',system,variant,str(dt),source or '未核实',binary or '未核实',ih or '见回执',host,str(job),state,'receipt/scoped-no-scientific-acceptance',path,notes+'; receipt='+str(receipt.relative_to(R)).replace('\\','/')]
 assert len(row)==14 and not any('\t' in str(v) or '\n' in str(v) for v in row)
 rows.append(row);seen.add(key);coverage.append({'run_key':key,'receipt':str(receipt),'receipt_sha256':hashlib.sha256(receipt.read_bytes()).hexdigest()})
for receipt in sorted((R/'submissions/bto-bias-probe-20261029').glob('native9d50*/*receipt*.json')):
 if receipt.name not in ('submission-receipt.json','branch-submission-receipt-firstorder-view.json'):continue
 j=read(receipt)
 for c in j.get('cases',[]):
  job=str(c.get('job_id',''))
  if not job:continue
  state=states.get(job,'historical-submission; see successor')
  note='purpose='+j.get('purpose','BTO bias/pulse protocol '+receipt.parent.name)+'; K14 dt.01 8MPIx8OMP; observed scheduler 2026-11-05 only where queried; '+('parent='+str(c['parent_job']) if c.get('parent_job') else '')
  if j.get('retry_of'):note+='; retry_of='+json.dumps(j['retry_of'],ensure_ascii=False)
  add('BTO-'+job,'BTO',c.get('case_id',''),'.01',j.get('source_commit'),j.get('binary_sha256'),c.get('hashes',{}).get('INPUT'),'125',job,state,c['run_dir'],note,receipt)
rp=R/'submissions/hse-bvk-mos2-comparison-20261019/review-20261102/a-retry1/submission.json';j=read(rp)
add('HSE-RI-54628','MoS2-HSE','A-retry1','.04',j['source_commit'],j['binary_sha256'],None,'125','54628','completed-app/local-artifacts',j['run_dir'],'retry-of=54626 limit1/1; B54627 retained; 14-15fs 26 endpoints; 4MPIx16OMP shm; physical residual remains',rp)
rp=R/'submissions/hse-bvk-mos2-comparison-20261019/structure-20261102/submission.json';j=read(rp)
for c in j['cases']:
 add('HSE-STRUCTURE-54637-'+c['variant'],'MoS2-HSE',c['variant'],'.04',c['source_commit'],c['binary_sha256'],None,'125','54637','completed-app/local-artifacts',c['run_dir'],'same-node serial 4MPIx16OMP 14-15fs; no significant speedup; refactor withdrawn',rp)
rp=R/'submissions/hse-bvk-mos2-comparison-20261019/pr8170-20261103/submission-receipt.json';j=read(rp)
add('HSE-PR8170-731199','MoS2-HSE','fresh-96a1','.04',j['source_commit'],'13f834d77e8e9590dffd3a718c9f857a1b15483be53899ea83d5b3a949f355c9',j['input_hashes']['INPUT'],'235','731199.mu01','walltime-killed/incomplete',j['run_dir'],'DZP53 K12 4MPIx7OMP 350steps/14fs intended; stdout ends electronic125 GV2; no app exit; owner contacted',rp)
assert rows[:len(old)]==old
with p.open('w',encoding='utf8',newline='') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
(A/'2026-11-05-run-coverage.json').write_text(json.dumps({'old_rows_unchanged':len(old)-1,'new_rows':len(coverage),'rows':coverage},ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(len(old)-1,len(rows)-1,len(coverage))
