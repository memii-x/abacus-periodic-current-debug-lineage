"""Bounded read-only evidence audit; does not run scientific programs."""
import pathlib, json, hashlib, re, subprocess, datetime
R=pathlib.Path(__file__).resolve().parents[5]
A=R/'work/research-ledger/docs/research/audits'
def read(p): return json.loads(p.read_text(encoding='utf-8-sig'))
checks=[]; unresolved=[]
def record(p,expected=None):
    p=pathlib.Path(p)
    h=hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
    checks.append(dict(path=str(p),sha256=h,expected=expected,match=h==expected if expected else None))
def walk(o,base):
    if isinstance(o,dict):
        path=o.get('path'); expected=o.get('sha256')
        if isinstance(path,str) and isinstance(expected,str) and re.fullmatch('[a-f0-9]{64}',expected):
            candidates=[base/path,R/path]; p=next((p for p in candidates if p.is_file()),None)
            if p:record(p,expected)
            else:unresolved.append(path)
        for k,v in o.items():
            if isinstance(v,str) and re.fullmatch('[a-f0-9]{64}',v) and ('/' in k or '\\' in k or '.' in k):
                p=next((p for p in [base/k,R/k] if p.is_file()),None)
                if p:record(p,v)
            if isinstance(v,(dict,list)):walk(v,base)
    elif isinstance(o,list):
        for v in o:walk(v,base)
paths=[
'analysis/hse-bvk-boundary-audit-20261018/review-20261102/metrics.json',
'analysis/hse-bvk-boundary-audit-20261018/structure-20261102/metrics.json',
'analysis/hse-bvk-boundary-audit-20261018/spin-current-20261104/comparison.json',
'data/hse-bvk-boundary-audit-20261018/spin-current-20261104/receipt.json',
'analysis/hse-bvk-boundary-audit-20261018/soc-current-20261104/comparison.json',
'data/hse-bvk-boundary-audit-20261018/soc-current-20261104/receipt.json',
'data/hse-bvk-boundary-audit-20261018/spin-storage-20261104/receipt.json',
'data/hse-bvk-boundary-audit-20261018/review-style-20261104/receipt.json',
'analysis/hse-original-restart-check-20261018/unified-20261103/README.md',
'analysis/quasistatic-defect-theory/history/pt-material-20261104/guess-source-cost-complete-1p12.json',
'analysis/quasistatic-defect-theory/history/pt-material-20261104/comp-guess-source-complete-1p12.json',
'analysis/quasistatic-defect-theory/history/pt-material-20261104/guess-vs-raw001-1p12-summary.json',
'analysis/quasistatic-defect-theory/history/pt-material-20261104/threshold-summary-complete-1p12.json',
'analysis/quasistatic-defect-theory/history/pt-si-20261105/si-controls-and-shadow.json',
'analysis/quasistatic-defect-theory/cpp-hbar-provider-20261028/pt-initial-guess-20261104/verification.json',
'data/quasistatic-compensation-mos2/pt-20261104/comp_dt004_scf1e10-thr1e13-guess-r7/background_launch.json',
'data/quasistatic-compensation-mos2/pt-20261104/comp_dt004_scf1e10-thr1e13-guess-r7/run.exit',
'analysis/excitation-spectra/bto-bias-probe-20261030/history/matched-k14-final-20261103-laplace/artifact-hashes.json',
'analysis/excitation-spectra/bto-bias-probe-20261030/history/bias-parent-final-20261104/check.json',
'analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/k12-k13-k14-final-20261102/REPORT.md',
'analysis/systematic-rt-manuscript-20261021/images/MoS2-ramp-polarization-current-B-checks.json',
'analysis/autonomous-rt-research/bias-field-literature-20261030/fulltext-cycle-20261104/README.md',
'analysis/autonomous-rt-research/bias-field-literature-20261030/fulltext-cycle-20261104/synthesis-draft.md',
'analysis/autonomous-rt-research/bias-field-literature-20261030/fulltext-cycle-20261104/pro-meta-review/direct-recovery-20261104.json',
'analysis/research-ops/local-wsl-background/job-close-control-r2/verification.json',
'data/full-field-subgroup/accepted-endpoint-20261105/candidate-ordinary/background_launch.json',
'data/full-field-subgroup/accepted-endpoint-20261105/candidate-fixed-full/background_launch.json',
]
for rel in paths:
    p=R/rel;record(p)
    if p.is_file() and p.suffix=='.json':walk(read(p),p.parent)
markers=[];m=read(A/'2026-11-05-input-manifest.json')
for x in m['audit_markers']:
    p=pathlib.Path(m['audit_queue_root'])/x['marker_file'];o=read(p)
    t=o.get('transcript_path');exists=bool(t and pathlib.Path(t).is_file())
    markers.append(dict(**x,marker=o,transcript_exists=exists,disposition='retain: independent full session coverage not established'))
(A/'2026-11-05-marker-review.json').write_text(json.dumps(markers,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
result={'observed_at':datetime.datetime.now().astimezone().isoformat(),'checks':checks,'missing':[x for x in checks if not x['sha256']],'mismatches':[x for x in checks if x['match'] is False],'unresolved_embedded_paths':sorted(set(unresolved)), 'scope':'Artifact identity and recorded results only; no material acceptance or all-history test rerun.'}
(A/'2026-11-05-artifact-evidence.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(json.dumps({k:v if k!='checks' else len(v) for k,v in result.items()},ensure_ascii=False))
