"""Read-only structural/coverage checks for the 2026-09-03 audit."""
import csv
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from urllib.parse import unquote

LEDGER=Path(__file__).resolve().parents[3]
ROOT=LEDGER.parent.parent
AUDIT=Path(__file__).resolve().parent

def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def check():
    manifest=json.loads((AUDIT/'2026-09-03-input-manifest.json').read_text(encoding='utf-8'))
    with (LEDGER/'docs/research/RUNS.tsv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    assert all(len(row)==14 for row in rows)
    assert len({r[0] for r in rows[1:]})==len(rows)-1
    inbox=[]
    for p in (LEDGER/'docs/research/inbox').glob('*.md'):
        text=p.read_text(encoding='utf-8-sig')
        match=re.search(r'^id: (.+)$',text,re.M)
        if match: inbox.append(match[1])
    assert len(inbox)==len(set(inbox))
    for name,pattern in [('CLAIMS.md',r'C-\d+'),('IDEAS.md',r'I-\d+'),('TEST_FAMILIES.md',r'TF-[A-Z0-9-]+')]:
        text=(LEDGER/'docs/research'/name).read_text(encoding='utf-8')
        ids=re.findall(r'^\| ('+pattern+r') \|',text,re.M)
        assert len(ids)==len(set(ids)),name
    count=Counter()
    classification=(AUDIT/'2026-09-03-item-classification.md').read_text(encoding='utf-8')
    for c in re.findall(r'^\| \d+ \| (new|refinement|duplicate|conflict|supersession) \|',classification,re.M): count[c]+=1
    assert sum(count.values())==185
    retained_drift=[]
    for entry in manifest['deltas']:
        p=Path(entry['path'])
        if digest(p)!=entry['sha256']:
            assert entry['disposition']=='retain-pending',f'Merged input changed: {p}'
            retained_drift.append({'path':str(p),'snapshot_sha256':entry['sha256'],'current_sha256':digest(p),
                                   'disposition':'Keep external file; new content outside frozen audit'})
        if entry['disposition'].startswith('merged'):
            archived=LEDGER/'docs/research/inbox'/p.name
            expected=entry['original'].replace('status: pending','status: merged',1)
            assert archived.read_text(encoding='utf-8')==expected, p.name
    for entry in manifest['markers']:
        p=Path(entry['path'])
        if digest(p)!=entry['sha256']:
            assert entry['disposition']=='retain-pending-review',f'Clearable marker changed: {p}'
            retained_drift.append({'path':str(p),'snapshot_sha256':entry['sha256'],'current_sha256':digest(p),
                                   'disposition':'Keep marker; updated by concurrent task'})
    evidence=json.loads((AUDIT/'2026-09-03-artifact-evidence.json').read_text(encoding='utf-8'))
    for entry in evidence['artifacts']:
        assert digest(ROOT/entry['path'])==entry['sha256'],entry['path']
    files=[LEDGER/'docs/research'/name for name in ['CURRENT.md','CLAIMS.md','IDEAS.md','AUDIT_GAPS.md','KNOWLEDGE.md','VERSION_LINEAGE.md','TEST_FAMILIES.md']]
    files+=list(AUDIT.glob('2026-09-03-*.md'))
    files+=[LEDGER/'docs/learning/rt-field-frame-and-validation-boundaries.md']
    links=0
    tables=0
    for p in files:
        text=p.read_text(encoding='utf-8')
        assert '\ufffd' not in text,p
        assert text.count('$$')%2==0,p
        assert len(re.findall(r'^```',text,re.M))%2==0,p
        table_width=None
        for i,line in enumerate(text.splitlines()):
            if line.startswith('|'):
                width=len(re.split(r'(?<!\\)\|',line))
                if table_width is None: table_width=width; tables+=1
                assert width==table_width,(str(p),i+1,width,table_width)
            else: table_width=None
        for match in re.finditer(r'\[[^\]\n]+\]\(([^)\n]+)\)',text):
            url=unquote(match[1].strip('<>'))
            if url.startswith(('http:','https:','#','mailto:')): continue
            target=url.split('#',1)[0]
            assert (p.parent/target).exists(),(p,target)
            links+=1
    subprocess.run(['git','-C',str(LEDGER),'diff','--check'],check=True)
    subprocess.run(['git','-C',str(LEDGER),'diff','--cached','--check'],check=True)
    return {'runs':len(rows)-1,'run_fields':14,'inbox_ids':len(inbox),'delta_items':dict(count),
            'input_hashes_checked':len(manifest['deltas'])+len(manifest['markers']),
            'artifacts_checked':len(evidence['artifacts']),'markdown_links':links,'markdown_tables':tables,
            'retained_input_drift':retained_drift,
            'status':'PASS_WITH_RETAINED_DRIFT' if retained_drift else 'PASS',
            'scope':'Pre-cleanup; no writes, no scientific runs; drift allowed only for retained inputs'}

if __name__=='__main__': print(json.dumps(check(),ensure_ascii=False,indent=2))
