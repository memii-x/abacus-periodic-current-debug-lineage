"""Structural, frozen-input and coverage gates; supports published archive recovery."""
import pathlib,json,hashlib,csv,re,subprocess,collections,urllib.parse,sys
R=pathlib.Path(__file__).resolve().parents[5];L=R/'work/research-ledger';D=L/'docs/research';A=D/'audits';BASE='a6e2d1d94188560b6f6b3c158e42e5a0568bf666'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
m=read(A/'2026-11-02-input-manifest.json');v={};drift=[];recovered=[]
candidate='20261029-174444-alas-periodic-force-diagnostic-and-estimator-sen.md';covered_marker='01a185ea-b217-78a3-831b-d84745d1b1e5'
receipt=read(A/'2026-11-02-publication-receipt.json') if (A/'2026-11-02-publication-receipt.json').exists() else {}
for x in m['pending_inputs']:
 p=pathlib.Path(m['pending_root'])/x['name']
 if not p.is_file() and x['name']==candidate and receipt.get('cleaned_delta')==candidate:
  original=(D/'inbox'/candidate).read_bytes().replace(b'status: merged',b'status: pending',1);assert hashlib.sha256(original).hexdigest()==x['sha256'];recovered.append(x['name'])
 elif not p.is_file() or sha(p)!=x['sha256']:drift.append(str(p))
markers=read(A/'2026-11-02-marker-review.json')
for x in m['audit_markers']:
 p=pathlib.Path(m['audit_queue_root'])/x['marker_file']
 if not p.is_file() and x['id']==covered_marker and receipt.get('cleaned_marker')==covered_marker:recovered.append(x['id']);continue
 if not p.is_file() or sha(p)!=x['marker_sha256']:drift.append(str(p))
v['frozen_objects']=len(m['pending_inputs'])+len(m['audit_markers']);v['drift']=drift;v['published_archive_recovery']=recovered
review=read(A/'2026-11-02-drift-review.json');assert review['frozen_prefix_unchanged']
assert set(drift)=={str(pathlib.Path(m['pending_root'])/review['name'])},drift
v['drift_disposition']='one concurrent append; frozen prefix unchanged, entire external input retained'
old=subprocess.check_output(['git','-C',str(L),'show',BASE+':docs/research/RUNS.tsv']).decode('utf-8-sig');before=list(csv.reader(old.splitlines(),delimiter='\t'));after=list(csv.reader((D/'RUNS.tsv').read_text(encoding='utf8').splitlines(),delimiter='\t'));assert after[:len(before)]==before;assert all(len(x)==14 for x in after);assert len({x[0] for x in after})==len(after)
v['RUNS']={'old_rows_unchanged':len(before)-1,'rows':len(after)-1,'columns':14}
for filename,prefix in [('CLAIMS.md','C-'),('IDEAS.md','I-')]:
 ids=re.findall(r'^\| ('+prefix+r'\d+) \|',(D/filename).read_text(encoding='utf8'),re.M);assert len(ids)==len(set(ids));v[filename+'_unique_IDs']=len(ids)
anchors=re.findall(r'<a id="(AG-\d+)"',(D/'AUDIT_GAPS.md').read_text(encoding='utf8'));assert len(anchors)==len(set(anchors))
ids=[]
for p in (D/'inbox').glob('*.md'):ids+=re.findall(r'^id:\s*(.+)$',p.read_text(encoding='utf-8-sig'),re.M)
assert len(ids)==len(set(ids));v['inbox_unique_IDs']=len(ids)
p=pathlib.Path(m['pending_root'])/candidate;q=D/'inbox'/candidate
if p.is_file():assert p.read_bytes().split(b'---',2)[2]==q.read_bytes().split(b'---',2)[2]
else:assert candidate in recovered
v['archive_body_equal']=True
c=read(A/'2026-11-02-item-classification.json');items=c['items'];assert len(items)==235;assert len({(x['input'],x['item']) for x in items})==235
assert all(x['classification'] in ('new','refinement','duplicate','conflict','supersession') and x['support'] and x['destination'] for x in items)
v['classified']=len(items);v['classification_counts']=c['classification_counts']
# Confirm every changed body hash independently against the baseline, without broad transcripts.
o={x['name']:x for x in read(A/'2026-10-29-input-manifest.json')['pending_inputs']};expected=[]
for x in m['pending_inputs']:
 known=set(o.get(x['name'],{}).get('item_sha256',[]))
 expected += [(x['name'],i,h) for i,h in enumerate(x.get('item_sha256',[]),1) if h not in known]
assert set(expected)=={(x['input'],x['item'],x['sha256']) for x in items};v['all_changed_bodies_covered']=True
changed=subprocess.check_output(['git','-C',str(L),'diff',BASE,'--name-only'],text=True).splitlines();untracked=subprocess.check_output(['git','-C',str(L),'ls-files','--others','--exclude-standard'],text=True).splitlines();files=[L/n for n in set(changed+untracked) if n.endswith('.md')];links=[];bad=[];tables=0;legacy=[]
for p in files:
 s=p.read_text(encoding='utf-8-sig');assert '\x00' not in s and '\ufffd' not in s;assert len(re.findall(r'^```',s,re.M))%2==0,str(p)
 for target in re.findall(r'\]\(([^)]+)\)',s):
  if re.match(r'\w+://|#',target):continue
  target=urllib.parse.unquote(target.split('#')[0].strip('<>'));q=p.parent/target;links.append(dict(source=str(p.relative_to(L)),target=target,exists=q.exists()))
  if not q.exists():bad.append(links[-1])
 current=[]
 for line in s.splitlines()+['']:
  if line.startswith('|'):current.append(line)
  elif current:
   if len({z.count('|') for z in current})!=1:
    prior=subprocess.run(['git','-C',str(L),'show',BASE+':'+p.relative_to(L).as_posix()],capture_output=True).stdout.decode('utf-8-sig');odd=[z for z in current if z.count('|')!=current[0].count('|')];assert all(z in prior for z in odd),(str(p),odd);legacy.append(str(p.relative_to(L)))
   tables+=1;current=[]
assert not bad,bad;v['Markdown']={'files':len(files),'links':len(links),'missing':bad,'tables':tables,'unchanged_legacy_pipe_variations':legacy}
e=read(A/'2026-11-02-artifact-evidence.json');assert not e['mismatches'] and not e['missing_artifact_paths'];v['artifact_hash_checks']=len(e['hash_checks'])
artifact_drift=[]
for x in e['hash_checks']:
 if x['path'].startswith('git:'):continue
 p=pathlib.Path(x['path'])
 if not p.is_file() or sha(p)!=x['sha256']:artifact_drift.append(x['path'])
v['artifact_drift']=artifact_drift;assert not artifact_drift
schemas=[]
for x in m['pending_inputs']:
 p=pathlib.Path(m['pending_root'])/x['name']
 if not p.is_file() and x['name']==candidate and candidate in recovered:p=D/'inbox'/candidate
 if p.suffix=='.md' and p.is_file():
  q=subprocess.run([sys.executable,'-X','utf8','E:/CodexData/.codex/skills/checkpoint-project-memory/scripts/project_memory.py','validate',str(p)],capture_output=True,text=True,encoding='utf8');schemas.append(dict(name=x['name'],exit=q.returncode,output=q.stdout+q.stderr))
v['schema']={'checked':len(schemas),'failures':[x for x in schemas if x['exit']]};assert not v['schema']['failures']
assert len(markers)==len(m['audit_markers']);covered=next(x for x in markers if x['id']==covered_marker);assert covered['coverage'].startswith('complete-scoped');assert sha(pathlib.Path(covered['original_marker']['transcript_path']))==covered['transcript_sha256'];v['independent_marker_candidate']=covered_marker
v['diff_check']=subprocess.run(['git','-C',str(L),'diff',BASE,'--check'],capture_output=True,text=True).returncode;assert v['diff_check']==0
print(json.dumps(v,ensure_ascii=False,indent=2))
