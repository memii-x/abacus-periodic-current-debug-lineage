"""Read-only audit reproduction. No scientific executables or original writers run."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import pathlib,json,hashlib,subprocess,collections,re,ast,importlib.util,sys
import numpy as np
sys.dont_write_bytecode=True
R=pathlib.Path(__file__).resolve().parents[5]; A=R/'work/research-ledger/docs/research/audits'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]; results={}
def record(p,expected=None,scope='artifact'):
 p=pathlib.Path(p);h=sha(p) if p.is_file() else None
 checks.append(dict(path=str(p),sha256=h,expected=expected,match=None if expected is None else h==expected,scope=scope));return h
rels=[
'analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/actual-producer-general-20261031/root-verification.json',
'analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/joint-pbe-validation-20261031/root-verification.json',
'analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/pt-general-analytic-order-20261031/verification.json',
'analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/pt-input-observer-full-build-20261031/cli-verification.json',
'analysis/quasistatic-defect-theory/history/pt-midpoint-20261031/import-manifest.json',
'analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md',
'analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/summary.json',
'analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029/periodic-force-probe.json',
'data/alp-alas-dzp-tight-platform-20261024/AlAs-complete-20261029/collection.json',
'analysis/systematic-rt-manuscript-20261021/nonlinear-force-asr.json',
'analysis/systematic-rt-manuscript-20261021/nonlinear-asr-note-checks.json',
'analysis/systematic-rt-manuscript-20261021/images/MoS2-ramp-polarization-current-checks.json',
'analysis/systematic-rt-manuscript-20261021/Note-English-TeX-PDF-20261031.zip',
'analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/final-20261101-2330/comparison.json',
'analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/k13-final-20261102-0129/comparison.json',
'analysis/excitation-spectra/mos2-bias-platform-20261030/results/common4fs/common4fs_summary.json',
'analysis/excitation-spectra/bto-bias-probe-20261030/REPORT.md',
'analysis/autonomous-rt-research/candidate-review.md',
'analysis/autonomous-rt-research/candidate-review-sources.json',
'analysis/autonomous-rt-research/bias-field-literature-20261030/mechanism-decomposition-20261030.md',
'packages/reference-literature/gu-tangney-2024-bto-accepted.pdf',
'data/subgroup-main-review-20261030/verification.json',
'data/subgroup-main-review-20261030/pr-checks.json',
'studies/rt-code-maintenance/source-baselines-20261029.md',
'submissions/hse-bvk-mos2-comparison-20261019/review-20261102/submission-receipt.json',
'submissions/bto-kpoint-symmetry-20261030/native9d50-125/submission-receipt.json',
'submissions/bto-kpoint-symmetry-20261030/native9d50-125-k13k14/submission-receipt.json',
'submissions/bto-bias-probe-20261029/rt-dzp-235-20261030-clean/submission-receipt.json',
'tmp/ri-image-twist-20261101/production-compile-receipt.json',
'studies/research-ops/README.md','tools/research_ops/campus_vpn.py',
'E:/CodexData/.codex/skills/personal-workflow-learning/SKILL.md']
# Expected hashes are checked only where their path semantics resolve unambiguously.
def walk(obj,base):
 if isinstance(obj,dict):
  path=obj.get('path') or obj.get('name');expected=obj.get('sha256')
  if isinstance(path,str) and isinstance(expected,str) and re.fullmatch('[0-9a-f]{64}',expected):
   candidates=[base/path,R/path];q=next((p for p in candidates if p.is_file()),None)
   if q:record(q,expected)
  if 'log' in obj and 'log_sha256' in obj:record(base/obj['log'],obj['log_sha256'],'command-log')
  for k,v in obj.items():
   if isinstance(v,str) and re.fullmatch('[0-9a-f]{64}',v) and (('/' in k or '.' in k) and not k.endswith('sha256')):
    q=next((p for p in (base/k,R/k) if p.is_file()),None)
    if q:record(q,v)
   if isinstance(v,(dict,list)):walk(v,base)
 elif isinstance(obj,list):
  for v in obj:walk(v,base)
for rel in rels:
 p=R/rel;record(p)
 if p.suffix=='.json' and p.is_file():walk(read(p),p.parent)
# Verify final compensated source blobs at their recorded commit, separately from current HEAD.
p=R/rels[0];j=read(p);wt=R/'worktrees/develop-compensation-coupled-20261009'
for row in j['sources']:
 data=subprocess.check_output(['git','-C',str(wt),'show',j['source_commit']+':'+row['path']]);got=hashlib.sha256(data).hexdigest();checks.append(dict(path='git:'+j['source_commit']+':'+row['path'],sha256=got,expected=row['sha256'],match=got==row['sha256'],scope='recorded-source-blob'))
results['compensation_current']={'head':subprocess.check_output(['git','-C',str(wt),'rev-parse','HEAD'],text=True).strip(),'status':subprocess.check_output(['git','-C',str(wt),'status','--porcelain'],text=True),'scope':j['scope'],'native_mpi_log_receipts':j['commands']}
# Recompute bounded harmonic model, without importing its top-level plotting/writing code.
p=R/'analysis/alp-alas-cross-force-coefficients-20261009/tight-dzp-platform/AlAs-complete-20261029';j=read(p/'periodic-force-probe.json');record(p/'series.npz',j['source_sha256']);z=np.load(p/'series.npz');t=z['time_fs'];force=z['force_eV_A'];errors=[]
for row in j['records']:
 h=0 if row['dt_fs']==.01 else 1;m=row['amplitude']-1;g=0 if row['species']=='Al' else 4;y=force[h,m,:,g:g+4].mean(axis=1);f=row['frequency_fs_inv'];x=t-t.mean();design=np.column_stack([np.ones(len(t)),np.cos(2*np.pi*f*x),np.sin(2*np.pi*f*x)]);coef=np.linalg.lstsq(design,y,rcond=None)[0];pred=design@coef
 vals={'period_fs':1/f,'direct_mean_eV_A':float(y.mean()),'harmonic_constant_eV_A':float(coef[0]),'explained_temporal_variance':float(1-np.var(y-pred)/np.var(y))}
 for k,v in vals.items():errors.append(abs(v-row[k]));assert abs(v-row[k])<1e-12
results['AlAs_harmonic_reproduction']={'records':len(j['records']),'maximum_numeric_difference':max(errors),'limitation':j['limitation'],'scope':j['scope']}
# Existing current statistics on frozen BTO snapshots; no new plot or analysis product.
spec=importlib.util.spec_from_file_location('diagnostics','E:/CodexData/.codex/skills/abacus-rt-analysis/scripts/response_diagnostics.py');diag=importlib.util.module_from_spec(spec);spec.loader.exec_module(diag)
comparisons=[]
for rel in rels[13:15]:
 p=R/rel;j=read(p);rows=j['records'];records=list(rows.values()) if isinstance(rows,dict) else rows
 for row in records:
  folder=R/row['folder'];cur=folder/'OUT.BTO/current_tot.txt';record(cur,row.get('current_sha256',row.get('sha256')));data=np.loadtxt(cur);assert data.shape==(1501,4);assert np.array_equal(data[:,0],np.arange(1,1502));t=(data[:,0]-1)*.01
  label=row.get('label');case=row.get('case_id');key=label if label else next(k for k,v in rows.items() if v is row);computed=diag.series_metrics(t,data[:,1:],(8.4,10),unit='native current a.u.');expected=j['metrics'][key];assert np.max(np.abs(np.array(computed['mean'])-expected['mean']))<1e-20
  receipt=read(R/(row.get('receipt') or 'submissions/bto-kpoint-symmetry-20261030/native9d50-125/submission-receipt.json'));c=next(c for c in receipt['cases'] if c['job_id']==row['job'])
  for name in ('INPUT','STRU','KPT'):record(folder/name,c['hashes'][name])
  assert receipt['binary_sha256'] in (folder/'runtime.sha256').read_text();assert (folder/'run.exit').read_text().strip()=='0';assert 'FINISH' in (folder/'program.log').read_text(errors='replace')
  comparisons.append(dict(job=row['job'],rows=len(data),platform_Jz=computed['mean'][2],slope_Jz=computed['slope_per_fs'][2]))
results['BTO_existing_snapshot_reproduction']=comparisons
# AlAs/ASR source identities and adoption remain distinct from convergence.
p=R/'analysis/systematic-rt-manuscript-20261021/nonlinear-force-asr.json';j=read(p)
for name,row in j['materials'].items():record(R/row['source'],row['source_sha256']);assert row['corrected_max_atom_sum_B2']<1e-12
record(R/'packages/reference-literature/gu-tangney-2024-bto-accepted.pdf','76293e77ff1b147028fc67794be3407c51b26b5a2972e0e50da43d83f1552e86','archived-paper-identity-only')
results['hash_checks']=checks;results['mismatches']=[x for x in checks if x['match'] is False];results['missing_artifact_paths']=[x['path'] for x in checks if x['sha256'] is None]
print(json.dumps(results,ensure_ascii=False,indent=2))
