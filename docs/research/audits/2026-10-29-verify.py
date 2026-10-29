"""Read-only evidence checks; never runs ABACUS, tests or analysis writers."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
import json, pathlib, hashlib, importlib.util, sys
import numpy as np
sys.dont_write_bytecode=True
ROOT=pathlib.Path(__file__).resolve().parents[5]
checks=[]
def read(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def record(p, expected=None):
    p=pathlib.Path(p); h=hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
    checks.append(dict(path=str(p),sha256=h,expected=expected,match=(h==expected) if expected else None))
    return h
def load(p):
    spec=importlib.util.spec_from_file_location('audit_parser',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
results={}
p=ROOT/'analysis/current-polarization-consistency/dojo-tzdp-jp/SG15_stronger_metrics.json'
record(p); metrics=read(p)
for row in metrics:
    for s in row['sources']: record(ROOT/s['path'],s['sha256'])
row=metrics[1]; r=ROOT/'data/mos2-shg-metric-repair-20261006/pbe_field_dt004/run_001'
t,pol,_=load(ROOT/'analysis/mos2-main-acceptance-20261006/analyze.py').berry(r/'OUT.pbe_field_dt004/berry_pol.log',r/'STRU')
c=np.loadtxt(r/'OUT.pbe_field_dt004/current_tot.txt');assert len(t)==len(c)==377
assert np.allclose(t,(c[:,0]-1)*.04,atol=1e-10,rtol=0)
p=pol[:,1]-pol[0,1];j=c[:,2]*2.3653370109433897e18;d=np.diff(p)/np.diff(t*1e-15);jm=(j[1:]+j[:-1])/2
calc=dict(peak_bias_percent=100*(max(abs(jm))/max(abs(d))-1),relative_RMS_percent=100*np.linalg.norm(jm-d)/np.linalg.norm(d),integral_bias_percent=100*(sum(jm*np.diff(t*1e-15))/p[-1]-1))
for k,v in calc.items():assert abs(v-row[k])<1e-8
results['SG15_raw_reproduction']=calc
r=ROOT/'data/mos2-pseudopotential-comparison-20260917/mo_pbe12_s_pbe10_field1e6';out=next(r.glob('OUT.*'))
pol=load(ROOT/'analysis/research-presentations/group_meeting_20260911_ppt/tzdp/analysis-tools/analyze_j_dpdt.py').parse_polarization(out/'running_md.log')*1.602176634e-19/(5.29177210903e-11**2)
c=np.loadtxt(out/'current_tot.txt');t=(c[:,0]-1)*.02;assert len(c)==len(pol)==721
p=pol[:,0]-pol[0,0];j=c[:,1]*2.3653370109433897e18;d=np.diff(p)/np.diff(t*1e-15);jm=(j[1:]+j[:-1])/2
calc=dict(peak_bias_percent=100*(max(abs(jm))/max(abs(d))-1),relative_RMS_percent=100*np.linalg.norm(jm-d)/np.linalg.norm(d),integral_bias_percent=100*(sum(jm*np.diff(t*1e-15))/p[-1]-1))
for k,v in calc.items():assert abs(v-metrics[0][k])<1e-8
results['SG15_weak_raw_reproduction']=calc
p=ROOT/'data/mos2_stable_dt_results/dt0050/running_md.log';record(p)
text=p.read_text(encoding='utf-8',errors='replace');assert 'zeta' in text.lower()
results['old_candidate_basis_excerpt']=[z for z in text.splitlines() if 'zeta' in z.lower()][:20]
p=ROOT/'data/alp-alas-dzp-tight-platform-20261024/AlP-complete-20261028/collection.json';record(p)
for x in read(p)['files']:record(p.parent/x['name'],x['sha256'])
p=ROOT/'analysis/linbo3-sg15-dojo-field-zero-20260929/nonlinear-parity/dt-convergence/provenance.json';record(p)
for n,h in read(p)['source_sha256'].items(): record(ROOT/n,h)
for rel in ['analysis/systematic-rt-manuscript-20261021/pyatb-note-update-20261028.json','data/research-ops/followup-pilot-20261028/note-delivery-evidence.json','analysis/quasistatic-defect-theory/history/mos2-strict-scf-20261028-stage1/zero-raw-vs-comp-r3-cancelled-summary.json','analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/closed-history-feedback/verification.json','analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/adaptive-order-regression-r2/verification.json','analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/complete-series-20261028/summary.json','analysis/linear-response-convergence/bec-materials/dojo-235/hfo2-pyatb-matched/pyatb112-frequency/summary.json']:
    p=ROOT/rel;record(p);x=read(p)
    for n,h in x.get('files_sha256',{}).items():record(p.parent/n,h)
    for z in ('artifacts','logs'):
        v=x.get(z,[])
        if isinstance(v,list):
            for a in v:
                if isinstance(a,dict) and 'path' in a and 'sha256' in a:
                    q=pathlib.Path(a['path'])
                    if q.is_absolute():record(q,a['sha256'])
base=ROOT/'submissions/dojo-bec-chi-235-20261022/hfo2-pyatb-20261028'
for folder in ('','retry1','retry2','pyatb112-kmesh','pyatb112-frequency','pyatb112-kmesh/k35-domega001'):
    p=base/folder/'submission-receipt.json';record(p);x=read(p)
    for field in ('files_sha256','hashes','input_sha256'):
        for n,h in x.get(field,{}).items():record(p.parent/n,h)
for rel in ('analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/closed-history-feedback/verification.json','data/research-ops/followup-pilot-20261028/note-delivery-evidence.json'):
    p=ROOT/rel;v=read(p)['files']
    for n,h in (v.items() if isinstance(v,dict) else ((z['path'],z['sha256']) for z in v)):
        record(p.parent/n if isinstance(v,dict) else ROOT/n,h)
results['hash_checks']=checks
results['mismatches']=[x for x in checks if x['match'] is False]
print(json.dumps(results,ensure_ascii=False,indent=2))
