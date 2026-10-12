import ast,json,re,hashlib
from pathlib import Path
import numpy as np
root=Path.cwd();out=root/'work/research-ledger/docs/research/audits'
src=root/'analysis/full-field-subgroup/analyze_observable_grid_20261011.py'
tree=ast.parse(src.read_text(encoding='utf8'))
funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ('load','compare')]
e={'script_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'method':'AST-selected load/compare only, no output writes/plots/ABACUS execution','comparisons':[]}
def check(a,b):
 if isinstance(a,dict):return all(check(v,b[k]) for k,v in a.items())
 if isinstance(a,list):return len(a)==len(b) and all(check(x,y) for x,y in zip(a,b))
 return abs(a-b)<=1e-12*max(abs(a),abs(b),1e-20)
for allpol in (False,True):
 name='si-observable-allpol-20261011' if allpol else 'si-observable-grid45-48-20261011'
 env={'np':np,'re':re,'RAW':root/'data/full-field-subgroup'/name,'ALLPOL':allpol,'FLOAT':r'[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?'}
 exec(compile(ast.Module(body=funcs,type_ignores=[]),str(src),'exec'),env)
 data={(g,v):env['load'](g,v) for g in (45,48) for v in ('full','reduced')}
 old=json.loads((root/'analysis/full-field-subgroup'/name/'metrics.json').read_text())
 result={}
 for key,a,b in [('sym45',(45,'full'),(45,'reduced')),('sym48',(48,'full'),(48,'reduced')),('grid_full',(45,'full'),(48,'full'))]:
  x=env['compare'](data[a],data[b]);assert check(x,old[key]),(name,key);result[key]=x
 e['comparisons'].append({'case':name,'raw_reproduction_matches':True,'samples':{f'{g}_{v}':len(d['jt']) for (g,v),d in data.items()},'results':result})
for name in ['analysis/alp-alas-cross-force-coefficients-20261009/summary.json','analysis/alp-alas-cross-force-coefficients-20261009/raw_Fx_sources.json']:
 d=json.loads((root/name).read_text());sources=d if isinstance(d,list) else d.get('sources',[])
 checks=[]
 for x in sources:
  p=Path(x['path']);p=p if p.is_absolute() else root/p
  if 'sha256' in x:checks.append({'path':x['path'],'match':hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']})
 assert all(x['match'] for x in checks)
 e.setdefault('postprocessing_sources',[]).append({'manifest':name,'checks':checks})
(out/'2026-10-12-numeric-verification.json').write_text(json.dumps(e,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print('Si raw comparisons reproduced (6); source manifest checks:',sum(len(x['checks']) for x in e['postprocessing_sources']))
