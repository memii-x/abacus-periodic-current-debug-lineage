"""Read-only, bounded artifact verification for the 2026-10-15 memory audit."""
from pathlib import Path
import hashlib,json,re,csv,subprocess,collections
ROOT=Path(__file__).resolve().parents[5]
OUT=Path(__file__).resolve().parent

def load(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'),parse_constant=lambda s:(_ for _ in ()).throw(ValueError(s)))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def verify():
    checks=[]
    def check(path,expected=None,label='artifact'):
        p=Path(path);p=p if p.is_absolute() else ROOT/p
        exists=p.is_file(); actual=sha(p) if exists else None
        checks.append(dict(path=str(p),exists=exists,sha256=actual,expected=expected,ok=exists and (not expected or actual.lower()==expected.lower()),label=label))
        return checks[-1]['ok']
    atlas=ROOT/'analysis/dojo-linear-raw-by-dt-20261014';m=load(atlas/'manifest.json')
    for x in load(atlas/'figure_manifest.json'):check(atlas/x['path'],x['sha256'],'atlas-figure')
    for v in m['runs'].values():
        check(atlas/v['npz'],v['npz_sha256'],'atlas-normalized')
        for key in ['INPUT','KPT','STRU']:
            check(v['input_paths'][key],v[key.lower()+'_sha256'],'atlas-input')
        raw=Path(v['raw_root']);outdirs=list(raw.glob('OUT.*'))
        for fn,h in v['raw_sha256'].items():
            candidates=[raw/fn]+[d/fn for d in outdirs]; p=next((p for p in candidates if p.is_file()),candidates[0]);check(p,h,'atlas-source')
    ws=load(ROOT/'analysis/ws2_shift_current_summary_20261013/intent_figures/provenance.json')
    for p,h in ws['sources_sha256'].items():check(p,h,'ws2-source')
    dojo=[]
    for row in csv.DictReader((ROOT/'submissions/dojo-linear-dt005-dt010-20261007/submitted_jobs.tsv').open(encoding='utf-8'),delimiter='\t'):
        d=ROOT/'data/dojo-linear-dt005-dt010-20261007/raw'/row['case_id']
        matched=[]
        for line in (d/'RUN_SHA256SUMS').read_text(encoding='utf-8').splitlines():
            h,name=line.split(maxsplit=1)
            if name in ['INPUT','STRU','KPT']:matched.append(check(d/name,h,'dojo-input')); matched.append(check(ROOT/'submissions/dojo-linear-dt005-dt010-20261007'/row['case_id']/name,h,'dojo-staging'))
        exittext=(d/'ABACUS_RUN_EXIT.txt').read_text(encoding='utf-8');finish=(d/'RT_PROCESS_COMPLETE.txt').read_text(encoding='utf-8')
        cur=list(d.glob('OUT.*/current_tot.txt'));marker=bool(re.search(r'(?:code|exit_code)\s*[=:]\s*0|ABACUS_RUN_EXIT\s*[=:]\s*0',exittext))
        dojo.append({**row,'input_hashes_ok':all(matched),'exit_record':exittext.strip(),'completion_record':finish.strip(),'current_rows':sum(1 for l in cur[0].open() if l.strip() and not l.startswith('#')) if cur else 0})
    timing=load(ROOT/'analysis/full-field-subgroup/mos2-clean-timing-20261013.json');native={}
    for d in (ROOT/'data/full-field-subgroup/mos2-clean-timing-20261013').iterdir():
        for line in (d/'run-hashes.txt').read_text(encoding='utf-8').splitlines():
            h,name=line.split(maxsplit=1)
            if name in ['INPUT','STRU','KPT']:check(d/name,h,'timing-input')
        text=(d/'run.log').read_text(encoding='utf-8');native[d.name]=float(re.findall(r'WALL_SECONDS=([\d.]+)',text)[-1]);assert (d/'exit_code.txt').read_text().strip()=='ABACUS_RUN_EXIT=0'
        assert len(re.findall(r'STEP OF ELECTRON EVOLVE\s*:',text))==17
    ratio=(native['full-first']+native['full-after-reduced'])/(native['reduced-first']+native['reduced-after-full']);assert abs(ratio-timing['ratio_of_mean_wall'])<1e-12
    pr=load(ROOT/'data/pr8145-ref-update-20261014/identity.json');suites={}
    for name,folder in [('4mpi','suite'),('2mpi','suite2mpi')]:
        for case,v in pr['inputs'].items():
            for fn,h in v.items():check(ROOT/'data/pr8145-ref-update-20261014'/folder/'tests'/'05_rtTDDFT'/case/fn,h,'pr-suite-input')
        status=load(ROOT/f'data/pr8145-ref-update-20261014/after_reference_update_{name}-status.json');log=(ROOT/f'data/pr8145-ref-update-20261014/after_reference_update_{name}.log').read_text(encoding='utf-8'); suites[name]={'exit':status['exit'],'115_checks_passed':bool(re.search(r'115 test cases passed',log))}
    # Hash only the evidence documents linked from changed records, not unrelated history.
    names=['analysis/full-field-subgroup/mos2-clean-timing-20261013.md','analysis/full-field-subgroup/empty-row-engineering-20261013.md','analysis/full-field-subgroup/mos2-overlap-force-audit-20261013.json','analysis/full-field-subgroup/mos2-overlap-accepted-state-20261013.json','analysis/full-field-subgroup/mos2-scc-pair-oracle-20261013.json','analysis/hfo2-ez-scf1e10-20261014/comparison.json','analysis/hfo2-ez-scf1e10-20261014/build_report.py','analysis/alp-alas-nonlinear-sign-audit-20261014/summary.json','analysis/alp-alas-nonlinear-sign-audit-20261014/audit_sign.py','analysis/mos2-eg175-eta1e3-15fs-20261015/metrics.json','analysis/mos2-eg175-eta1e3-15fs-20261015/matrix_audit.json','analysis/mos2-eg175-eta1e3-15fs-20261015/scc_audit.json','analysis/mos2-eg175-eta1e3-15fs-20261015/diagnostic-cleanup-receipt.json','analysis/upstream-pr-review-20261014/ci-audit/README.md','data/pr8145-ref-update-20261014/unit-tests.log','analysis/ws2_shift_current_summary_20261013/TEST_INTENTS.md','analysis/ws2_shift_current_summary_20261013/RUN_INVENTORY.md']
    for p in names:check(p,label='scoped-document')
    for p in ['analysis/mos2-shg-metric-repair-20261006/hse53971_53972_curve_summary.json','submissions/mos2-shg-metric-repair-20261006/hse-submission-receipt.json']:check(p,label='hse-receipt')
    markers=load(OUT/'2026-10-15-marker-review.json');target=next(x for x in markers if x['id']=='01a12e1d-97be-7861-99bc-f8b8e80aa1bf');trans=Path(target['marker']['transcript_path']);messages=[]
    for line in trans.open(encoding='utf-8'):
        o=json.loads(line);z=o.get('payload',{})
        if o.get('type')=='response_item' and z.get('type')=='message' and (z.get('role')=='user' or z.get('phase')=='final_answer'):messages.append(z)
    coverage={'id':target['id'],'marker_sha256':target['marker_sha256'],'transcript':str(trans),'transcript_sha256':sha(trans),'message_count':len(messages),'messages':messages,'coverage':'Previous unified-audit session only; its final report and remotely published 436fcbc SHA match current ledger ancestry. No separate scientific work. Eligible after this audit publication and hash recheck.'}
    write('2026-10-15-session-coverage.json',coverage)
    result={'root':str(ROOT),'checks':checks,'totals':dict(collections.Counter(x['label'] for x in checks)),'failed':[x for x in checks if not x['ok']],'dojo_70':dojo,'atlas':{'pairs':len(m['cases']),'runs':len(m['runs']),'figures':len(load(atlas/'figure_manifest.json')),'branch_adjusted_samples':sum(x['branch_adjusted_samples'] for x in m['runs'].values())},'timing':{'native_wall_seconds':native,'ratio':ratio,'reduction_percent':100*(1-1/ratio)},'pr_suites':suites,'limits':['No build/test/scientific trajectory rerun','No current scheduler acceptance; 27 queries returned SSH connection closed','Numeric oracle reports except wall-clock ratio not independently recomputed in this artifact verifier','WSL/remote binary hashes are retained run receipts, not live binary rehashes']}
    write('2026-10-15-artifact-evidence.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['checks','dojo_70','failed']},ensure_ascii=False))
if __name__=='__main__':verify()

