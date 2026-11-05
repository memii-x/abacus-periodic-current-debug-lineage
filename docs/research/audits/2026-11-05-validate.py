import pathlib,json,csv,re,hashlib,subprocess,urllib.parse,collections
R=pathlib.Path(__file__).resolve().parents[5];L=R/'work/research-ledger';D=L/'docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
errors=[];checks={}
j=read(A/'2026-11-05-item-classification.json');items=read(A/'2026-11-05-review-items.json')
assert len(j['items'])==len(items)==140
assert {(x['input'],x['item'],x['sha256']) for x in j['items']}=={(x['input'],x['item'],x['sha256']) for x in items}
assert all(x['classification'] in ('new','refinement','duplicate','conflict','supersession') and x['evidence_disposition'] and x['destination'] for x in j['items'])
checks['classified']=140;checks['nonstandard_explicit']=len(j['nonstandard_records'])
rows=list(csv.reader((D/'RUNS.tsv').read_text(encoding='utf8').splitlines(),delimiter='\t'))
old=list(csv.reader(subprocess.check_output(['git','-C',str(L),'show','HEAD:docs/research/RUNS.tsv']).decode('utf8').splitlines(),delimiter='\t'))
assert all(len(r)==14 for r in rows) and rows[:len(old)]==old
assert len({r[0] for r in rows[1:]})==len(rows)-1
checks['runs_rows']=len(rows)-1;checks['old_rows_unchanged']=len(old)-1
for name,prefix in [('CLAIMS.md','C'),('AUDIT_GAPS.md','AG')]:
 ids=re.findall(r'<a id="('+prefix+r'-\d+)"></a>',(D/name).read_text(encoding='utf8'));assert len(ids)==len(set(ids))
checks['anchor_ids_unique']=True
files=subprocess.check_output(['git','-C',str(L),'diff','--name-only']).decode().splitlines()+['docs/research/audits/2026-11-05-unified-project-memory-audit.md','docs/research/audits/2026-11-05-item-classification.md']
links=0
for rel in files:
 p=L/rel
 if p.suffix!='.md':continue
 text=p.read_text(encoding='utf8');assert text.count('```')%2==0,(rel,'fences')
 # Check added links only: historical broken links are not migrated by this audit.
 oldtext=subprocess.run(['git','-C',str(L),'show','HEAD:'+rel],capture_output=True).stdout.decode('utf8')
 for target in re.findall(r'\]\(([^)]+)\)',text):
  if target in oldtext or '://' in target or target.startswith('#'):continue
  target=urllib.parse.unquote(target.split('#')[0]);q=p.parent/target
  if not q.exists():errors.append({'file':rel,'link':target})
  links+=1
checks['new_links_checked']=links
m=read(A/'2026-11-05-input-manifest.json');drift=[]
for kind,root,key,hkey in [('pending',m['pending_root'],'name','sha256'),('marker',m['audit_queue_root'],'marker_file','marker_sha256')]:
 for x in m['pending_inputs' if kind=='pending' else 'audit_markers']:
  p=pathlib.Path(root)/x[key];h=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
  if h!=x[hkey]:drift.append({'kind':kind,'file':x[key],'frozen':x[hkey],'current':h,'action':'retain; exclude concurrent additions from this audit'})
(A/'2026-11-05-drift-review.json').write_text(json.dumps(drift,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
checks['drift_retained']=len(drift)
result={'checks':checks,'errors':errors,'cleanup_authorized':False,'reason':'partial evidence / independent session coverage unresolved; no input cleared'}
(A/'2026-11-05-validation.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(json.dumps(result,ensure_ascii=False));assert not errors
