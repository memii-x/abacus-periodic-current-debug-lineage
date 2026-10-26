import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import sys,json,pathlib,hashlib,importlib.util,numpy as np,zipfile,subprocess,re,collections
sys.dont_write_bytecode=True
root=pathlib.Path(__file__).resolve().parents[5]; out=root/'work/research-ledger/docs/research/audits'; evidence={}; checks=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def record(p,expected=None):
 p=pathlib.Path(p); h=sha(p); checks.append(dict(path=str(p.relative_to(root)),sha256=h,expected=expected,match=(h==expected) if expected else None));return h
coll=root/'data/dojo-bec-chi-235-20261022/collection.json'
c=read(coll); bad=[]
for x in c['files']:
 p=coll.parent/x['path'];h=record(p,x['sha256']);
 if h!=x['sha256']:bad.append(str(p))
assert not bad,bad
evidence['dojo_collection']={'files':len(c['files']),'all_hashes_match':True}
s=read(root/'analysis/linear-response-convergence/bec-materials/dojo-235/summary.json'); stats={}
for n,x in s['materials'].items():
 r=root/'data/dojo-bec-chi-235-20261022'/n/'run';e=read(r/'execution-result.json');assert e['state']=='completed_unassessed' and not e['errors'] and e['cleanup']=='complete';assert len(e['branches'])==2 and all(b['exit_code']==0 for b in e['branches'])
 raw=np.array(x['bec_raw']); z=np.array(x['bec_asr']); assert np.allclose(z,raw-raw.mean(axis=0),rtol=0,atol=1e-12);assert np.allclose(np.array(x['epsilon']),np.array(x['chi'])+np.eye(3),rtol=0,atol=1e-12)
 assert all(b['force_samples']==10 and b['berry_samples']==10 and b['max_final_drho']<=1e-10 for b in x['branches'])
 stats[n]={'job':x['job'],'elapsed_seconds':e['elapsed_seconds'],'asr_max_correction_e':x['asr_max_correction_e'],'raw_asr_sum_max_e':x['raw_asr_sum_max_e'],'scientific_acceptance':'unassessed'}
evidence['dojo_summary_algebra_and_local_terminal']=stats
hp=root/'analysis/current-polarization-consistency/dojo-tzdp-jp/HSE_51895_metrics.json';h=read(hp)
for p,v in h['source_sha256'].items(): assert record(root/p,v)==v
p=root/'analysis/research-presentations/group_meeting_20260911_ppt/tzdp/analysis-tools/analyze_j_dpdt.py';spec=importlib.util.spec_from_file_location('audit_parser',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
r=root/'data/mos2_hse_tzdp_rt_20260916/4x16/raw';cur=np.loadtxt(r/'current_tot_comm.txt');pol=m.parse_polarization(r/'running_md.log');assert len(cur)==len(pol)==615
j=cur[:,1]*2.3653370109433897e18;p=(pol[:,0]-pol[0,0])*1.602176634e-19/(5.29177210903e-11**2);t=cur[:,0]*.04e-15;d=np.diff(p)/np.diff(t);jm=(j[1:]+j[:-1])/2
recalc={'peak_bias_percent':100*(max(abs(jm))/max(abs(d))-1),'endpoint_integral_bias_percent':100*(np.sum(jm*np.diff(t))/p[-1]-1),'relative_rms_percent':100*np.linalg.norm(jm-d)/np.linalg.norm(d)}
for k,v in recalc.items():assert abs(v-h[k])<1e-9,(k,v,h[k])
evidence['HSE51895_raw_reproduced']=recalc
# Independently reparse MoS2 complete raw with existing read-only native parser.
sys.path.insert(0,str(root/'worktrees/linbo3-nonlinear-sweep-20261021/tools/rt_response_solver/src'))
from rt_response_solver.material import read_material
from rt_response_solver.observations import _native_berry
r=root/'data/jp-consistency-dojo-tzdp/MoS2-728467';h=read(root/'analysis/current-polarization-consistency/dojo-tzdp-jp/MoS2_complete_metrics.json')
for n,v in h['hashes'].items():assert record(r/n,v)==v
cur=np.loadtxt(r/'current_tot.txt');t=(cur[:,0]-1)*.02; b,info=_native_berry(r/'berry_pol.log',read_material(r/'STRU').lattice,.02,t,.25);p=b['polarization_C_m2'];j=cur[:,1:]*(1.602176634e-19/(5.29177210903e-11**2*2.4188843265864e-17));jm=(j[1:]+j[:-1])/2;d=np.diff(p,axis=0)/(np.diff(t)[:,None]*1e-15)
recalc={'peak_error_percent':100*(max(abs(jm[:,1]))/max(abs(d[:,1]))-1),'integral_error_percent':100*(np.sum(jm[:,1]*np.diff(t)*1e-15)/(p[-1,1]-p[0,1])-1),'relative_rms_percent':100*np.linalg.norm(jm[:,1]-d[:,1])/np.linalg.norm(d[:,1])}
for k,v in recalc.items():assert abs(v-h[k])<1e-8,(k,v,h[k])
evidence['MoS2728467_raw_reproduced']=recalc
p=root/'analysis/rt-response-solver/two-materials-235-20261020/Nb2O5/cancellation-20261022.json';x=read(p);record(p);assert x['command_exit']==0 and x['state_before']=='Q' and x['state_after']=='C' and x['started_before_cancellation']==False
evidence['728265_cancellation']='dated local receipt verified; no new cancellation performed'
# Material ZIP contents and recorded checksums, no extraction.
z=root/'submissions/linear-materials-bec-handoff-20261022.zip';record(z,'af0243bfd3f49df372c35615b3df9738fa044322b5bc05d7966447531486cd5b')
with zipfile.ZipFile(z) as f:
 assert f.testzip() is None
 sums=[n for n in f.namelist() if n.endswith('SHA256SUMS')];counts=0
 for n in sums:
  for line in f.read(n).decode('utf-8-sig').splitlines():
   if not line.strip():continue
   v,name=line.split(maxsplit=1);name=name.lstrip('*');cand=str(pathlib.PurePosixPath(n).parent/name)
   if cand not in f.namelist():cand=name
   assert hashlib.sha256(f.read(cand)).hexdigest()==v,cand;counts+=1
 evidence['material_zip']={'entries':len(f.namelist()),'checksums_verified':counts,'CRC':'pass'}
# Current report hashes can differ from a dated export; record rather than overwrite.
p=root/'analysis/zstar-finite-difference-20261008/final-submission-audit-20261024.json';x=read(p)
for n,v in x['sha256'].items():record(p.parent/n,v)
rows=list(__import__('csv').DictReader((root/'analysis/alp-alas-cross-force-coefficients-20261009/force-extrapolation/delivery-table.csv').open(encoding='utf-8-sig',newline='')));assert len(rows)==18 and set(r['material'] for r in rows)=={'AlP','LiNbO3'} and all(float(r['dt_fs'])==.01 for r in rows)
evidence['force_delivery']={'rows':18,'materials':['AlP','LiNbO3'],'dt_fs':.01,'no_AlAs_or_timestep_extrapolates':True}
# Record only selected worktree identity; no source modification, tests or build.
evidence['worktrees']=[]
for n in ['berry-integration-20261006','rt-response-bec-occupation-backport-20261022','linbo3-nonlinear-sweep-20261021','linbo3-covariance-fix-20261023','platform-recovery-20261024','develop-compensation-coupled-20261009']:
 p=root/'worktrees'/n
 def git(*a):return subprocess.check_output(['git','-C',str(p),*a],text=True,encoding='utf-8').strip()
 evidence['worktrees'].append(dict(path=str(p.relative_to(root)),head=git('rev-parse','HEAD'),status=git('status','--porcelain')))
evidence['artifact_checks']=checks
# Read-only verifier: print results without replacing the audit snapshot.
print(json.dumps({k:v for k,v in evidence.items() if k not in ('artifact_checks','worktrees')},ensure_ascii=False));print('hashes',len(checks),'mismatches',sum(x['match'] is False for x in checks))
