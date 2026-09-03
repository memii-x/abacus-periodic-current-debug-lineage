"""Read-only audit of existing artifacts; never invokes ABACUS or a scheduler."""
import hashlib
import json
import re
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[5]


def numeric(path, skip_k=False):
    rows = []
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        if not line.strip() or line.startswith('#') or (skip_k and line.startswith('k ')):
            continue
        rows.append([float(x) for x in line.split()])
    return np.asarray(rows)


def verify():
    paths = set()
    roots = [
        'studies/field-design', 'studies/rt-tddft-dialogue-knowledge',
        'results/mos2_kpoint_ramp_validation_20260831',
        'results/mos2_td_export_ab_gate_20260901',
        'results/mos2_e1e3_k_sweep_wsl_20260902',
        'results/shg_symmetry_current_validation_20260902',
        'analysis/mos2_current_berry_unit_audit_20260902',
        'submissions/mos2_td_export_ab_gate_20260901',
        'submissions/mos2_kpoint_ramp_validation_20260831',
        'submissions/mos2_s_antisymmetric_dt_inputs_20260902',
    ]
    for name in roots:
        for p in (ROOT/name).rglob('*'):
            if p.is_file() and (p.suffix in {'.md','.json','.csv','.tsv','.py'} or p.name in {'INPUT','KPT','STRU','MD_dump','current_tot.txt','efield_0.txt','td_excitation_total.csv'}):
                paths.add(p)
    extra = [
        'packages/td-active-mask-no-projection/abacus-td-active-mask-no-projection-5e619d3a76.zip',
        'packages/field-design/chatgpt-share-exports/ramp-6a96fdde/ramp-6a96fdde.md',
        'submissions/mos2_s_antisymmetric_dt_inputs_20260902.zip',
        'analysis/field-response-utils/td_projection_excitation.py',
        'analysis/field-response-utils/test_td_projection_excitation.py',
        'worktrees/td-active-mask-no-projection/build-no-projection/Testing/Temporary/LastTest.log',
    ]
    paths.update(ROOT/p for p in extra)
    scratch=ROOT/'.scratch/shg-symmetry-current-c760633-20260903'
    for name in ['final14_full','final14_static_reduced','forensic_explicit','forensic_full_self2']:
        for p in (scratch/name).rglob('*'):
            if p.is_file() and (p.name in {'INPUT','KPT','STRU','current_tot.txt'} or 'forensic' in p.name):
                paths.add(p)
    records=[]
    for p in sorted(paths):
        records.append({'path':str(p.relative_to(ROOT)).replace('\\','/'), 'bytes':p.stat().st_size,
                        'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
    def out(case, file): return next((scratch/case).glob('OUT.*/'+file))
    full=numeric(out('final14_full','current_tot.txt'))
    reduced=numeric(out('final14_static_reduced','current_tot.txt'))
    assert full.shape == reduced.shape == (11,4)
    assert np.array_equal(full[:,0],reduced[:,0])
    full_d=numeric(out('final14_full','td_symmetry_forensic_dmk_step2.dat'),True)
    reduced_d=numeric(out('final14_static_reduced','td_symmetry_forensic_dmk_step2.dat'),True)
    a=full_d[:,0]+1j*full_d[:,1]
    b=reduced_d[:,0]+1j*reduced_d[:,1]
    result={'full14_current_max_abs_diff':np.max(np.abs(full[:,1:]-reduced[:,1:]),axis=0).tolist(),
            'full14_dmk_max_abs_diff':float(np.max(np.abs(a-b))),
            'full14_dmk_relative_fro':float(np.linalg.norm(a-b)/np.linalg.norm(a))}
    assert max(result['full14_current_max_abs_diff'])<2e-17
    assert result['full14_dmk_relative_fro']<3e-14
    z=ROOT/extra[0]
    with zipfile.ZipFile(z) as archive:
        result['active_mask_zip_entries']=len(archive.infolist())
        assert result['active_mask_zip_entries']==7492
        assert not any('td_projection' in p for p in archive.namelist())
    with zipfile.ZipFile(ROOT/extra[2]) as archive:
        names=[p for p in archive.namelist() if not p.endswith('/')]
        assert len(names)==20
        assert all(Path(p).name in {'INPUT','KPT','STRU','MD_dump'} for p in names)
        result['antisymmetric_zip_files']=20
    validation=json.loads((ROOT/'studies/rt-tddft-dialogue-knowledge/VALIDATION.json').read_text(encoding='utf-8'))
    for row in validation['archive_hashes']:
        p=ROOT/'studies/rt-tddft-dialogue-knowledge'/row['path']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
    result['archive_hash_matches']=len(validation['archive_hashes'])
    return {'scope':'existing artifacts and arithmetic only; no scientific rerun', 'metrics':result,'artifacts':records}


if __name__=='__main__':
    print(json.dumps(verify(),ensure_ascii=False,indent=2))
