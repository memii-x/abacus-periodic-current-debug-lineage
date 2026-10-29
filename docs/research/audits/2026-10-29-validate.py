import pathlib,json,hashlib,csv,re,subprocess,collections,urllib.parse
R=pathlib.Path(__file__).resolve().parents[5];L=R/'work/research-ledger';D=L/'docs/research';A=D/'audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
m=read(A/'2026-10-29-input-manifest.json');v={};drift=[];archived=[]
for x in m['pending_inputs']:
 p=pathlib.Path(m['pending_root'])/x['name']
 if not p.is_file():
  receipt=read(A/'2026-10-29-publication-receipt.json');q=D/'inbox'/x['name']
  if receipt.get('cleaned_delta',{}).get('name')==x['name'] and q.is_file():
   original=q.read_bytes().replace(b'status: merged',b'status: pending',1)
   assert hashlib.sha256(original).hexdigest()==x['sha256'];archived.append(x['name']);continue
  drift.append(str(p))
 elif sha(p)!=x['sha256']:drift.append(str(p))
for x in m['audit_markers']:
 p=pathlib.Path(m['audit_queue_root'])/x['marker_file']
 if not p.is_file() or sha(p)!=x['marker_sha256']:drift.append(str(p))
v['frozen_objects']=len(m['pending_inputs'])+len(m['audit_markers']);v['drift']=drift;v['published_archive_reconstructed_exactly']=archived
old=subprocess.check_output(['git','-C',str(L),'show','56aa9cb294e7b4c21b36e78b0bd39b87250ff200:docs/research/RUNS.tsv']).decode('utf-8-sig')
before=list(csv.reader(old.splitlines(),delimiter='\t'));after=list(csv.reader((D/'RUNS.tsv').read_text(encoding='utf-8-sig').splitlines(),delimiter='\t'))
assert after[:len(before)]==before
assert all(len(x)==14 for x in after)
assert len({x[0] for x in after[1:]})==len(after)-1
v['RUNS']={'old_rows_unchanged':len(before)-1,'rows':len(after)-1,'columns':14}
for filename,prefix in [('CLAIMS.md','C-'),('IDEAS.md','I-')]:
 ids=re.findall(r'^\| ('+prefix+r'\d+) \|',(D/filename).read_text(encoding='utf-8'),re.M);assert len(ids)==len(set(ids));v[filename+'_IDs']=len(ids)
ids=[]
for p in (D/'inbox').glob('*.md'):
 hits=re.findall(r'^id:\s*(.+)$',p.read_text(encoding='utf-8-sig'),re.M);ids+=hits
assert len(ids)==len(set(ids));v['inbox_unique_ids']=len(ids)
name='20261026-155914-mos2-pbe-sg15-tzdp-stronger-field-strict-closure.md';p=pathlib.Path(m['pending_root'])/name
if p.is_file():assert p.read_text(encoding='utf-8').split('---',2)[2]==(D/'inbox'/name).read_text(encoding='utf-8').split('---',2)[2]
else:assert name in archived
v['archive_body_equal']=True
items=read(A/'2026-10-29-item-classification.json')['items'];assert len(items)==171;assert len({(x['input'],x['item']) for x in items})==171
assert all(x['classification'] in ('new','refinement','duplicate','conflict','supersession') and x['support'] and x['destination'] for x in items)
v['classified']=171
changed=subprocess.check_output(['git','-C',str(L),'diff','--name-only'],text=True).splitlines()
untracked=subprocess.check_output(['git','-C',str(L),'ls-files','--others','--exclude-standard'],text=True).splitlines()
files=[L/n for n in changed+untracked if n.endswith('.md')];links=[];bad=[];tables=0;inherited=[]
for p in files:
 s=p.read_text(encoding='utf-8-sig');assert '\x00' not in s and '\ufffd' not in s
 assert len(re.findall(r'^```',s,re.M))%2==0,str(p)
 for target in re.findall(r'\]\(([^)]+)\)',s):
  if re.match(r'\w+://|#',target):continue
  target=urllib.parse.unquote(target.split('#')[0].strip('<>'));q=p.parent/target
  links.append(dict(source=str(p.relative_to(L)),target=target,exists=q.exists()))
  if not q.exists():bad.append(links[-1])
 current=[]
 for line in s.splitlines()+['']:
  if line.startswith('|'):current.append(line)
  elif current:
   if len({z.count('|') for z in current})!=1:
    prior=subprocess.run(['git','-C',str(L),'show','56aa9cb294e7b4c21b36e78b0bd39b87250ff200:'+p.relative_to(L).as_posix()],capture_output=True).stdout.decode('utf-8-sig')
    expected=current[0].count('|');odd=[z for z in current if z.count('|')!=expected]
    assert all(z in prior for z in odd),(str(p),odd)
    inherited.append(str(p.relative_to(L)))
   tables+=1;current=[]
v['Markdown']={'files':len(files),'links':len(links),'missing':bad,'tables':tables,'unchanged_legacy_pipe_variations':inherited};assert not bad,bad
e=read(A/'2026-10-29-artifact-evidence.json');assert not e['mismatches'];v['artifact_hash_checks']=len(e['hash_checks'])
schema=read(A/'2026-10-29-schema-validation.json');v['schema_failures']=[x for x in schema if x['exit']]
assert len(v['schema_failures'])==1 and 'run/open' in v['schema_failures'][0]['output']
v['schema_disposition']='retained external file, manual tail coverage AG-86; no whole-input completion'
v['diff_check']=subprocess.run(['git','-C',str(L),'diff','--check'],capture_output=True,text=True).returncode;assert v['diff_check']==0
print(json.dumps(v,ensure_ascii=False,indent=2))
