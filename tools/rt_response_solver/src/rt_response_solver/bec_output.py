"""Explicit static BEC neutrality projection and ZStar-style tensor tables."""
import json
from pathlib import Path

import numpy as np


def finalize_bec(tensors, material, orbits, policy):
    """Preserve the symmetry reconstruction; attach a separately named final tensor."""
    if policy not in ('uniform', 'none'):
        raise ValueError('BEC ASR policy must be uniform or none')
    if 'bec' not in tensors:
        return
    bec = tensors['bec']
    raw = np.asarray(bec['symmetry_reconstructed_tensor'], dtype=float)
    if raw.shape != (len(material.types), 3, 3) or not np.isfinite(raw).all():
        raise ValueError('ASR requires finite complete atom-resolved 3x3 BEC tensors')
    correction = -raw.mean(axis=0) if policy == 'uniform' else np.zeros((3, 3))
    final = raw + correction
    for orbit in orbits:
        ids = orbit['indices']
        basis = np.asarray(orbit['basis'], dtype=float).reshape(len(ids) * 9, -1)
        values = final[ids].ravel()
        coefficients = np.linalg.lstsq(basis, values, rcond=None)[0]
        residual = float(np.max(np.abs(basis @ coefficients - values)))
        tolerance = 128 * np.finfo(float).eps * max(basis.shape) * max(1.0, float(np.max(np.abs(values))))
        if residual > tolerance:
            raise ValueError('uniform ASR is incompatible with supplied static symmetry basis')
    bec['final_tensor'] = final.tolist()
    bec['neutrality_or_acoustic_sum_rule_enforced'] = policy == 'uniform'
    bec['asr'] = {
        'method': policy, 'stage': 'after_static_tensor_reconstruction',
        'correction_added_to_each_atom_e': correction.tolist(),
        'raw_sum_e': raw.sum(axis=0).tolist(), 'final_sum_e': final.sum(axis=0).tolist(),
        'maximum_atom_component_correction_e': float(np.max(np.abs(correction))),
        'raw_tensor_field': 'symmetry_reconstructed_tensor',
        'final_tensor_field': 'final_tensor',
        'force_trajectories_modified': False,
        'accuracy_caveat': 'Satisfying ASR does not certify atomwise accuracy.',
    }
    bec['atoms'] = [
        {'index': i + 1, 'label': label, 'species': kind.split('|')[0],
         'representative': any(i == orbit['indices'][0] for orbit in orbits)}
        for i, (label, kind) in enumerate(zip(material.labels, material.types))]
    bec['table_convention'] = 'rows=displacement_or_force; columns=polarization_or_field; units=e'


def export_bec(report, output_dir):
    """Write a new output directory, never overwrite an earlier analysis product."""
    bec = report.get('tensors', {}).get('bec')
    if bec is None:
        raise ValueError('BEC export requires a fully reconstructed BEC report')
    atoms = bec['atoms']
    raw = np.asarray(bec['symmetry_reconstructed_tensor'], dtype=float)
    final = np.asarray(bec['final_tensor'], dtype=float)
    if raw.shape != (len(atoms), 3, 3) or final.shape != raw.shape:
        raise ValueError('BEC export requires all atoms and all nine components')
    if not np.isfinite(raw).all() or not np.isfinite(final).all():
        raise ValueError('BEC export refuses nonfinite tensors')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)
    header = 'No. Atom ' + ' '.join(i + j for i in 'xyz' for j in 'xyz') + '\n'
    paths = []
    for name, values, representatives in (
            ('BEC.raw.dat', raw, False), ('BEC.dat', final, False),
            ('BEC.rep.raw.dat', raw, True), ('BEC.rep.dat', final, True)):
        lines = [header]
        for atom, tensor in zip(atoms, values):
            if representatives and not atom['representative']:
                continue
            mark = '*' if atom['representative'] else ' '
            prefix = f"{mark}{atom['index']:5d} {atom['species']:<3} "
            lines.append(prefix + ' '.join(f'{v: .12f}' for v in tensor.ravel()) + '\n')
        (output_dir / name).write_text(''.join(lines), encoding='utf-8')
        paths.append(name)
    metadata = {
        'schema': 'abacus.rt-response.bec-output.v1',
        'source_identity': report['tensors']['identity'], 'atoms': atoms,
        'tensor_convention': bec['table_convention'], 'asr': bec['asr'],
        'raw_table_meaning': 'static_symmetry_reconstructed_before_ASR',
        'estimator': report.get('estimator', 'trajectory_field_fit'),
        'scientific_acceptance': 'unassessed',
    }
    (output_dir / 'BEC.metadata.json').write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')
    return {'directory': str(output_dir.resolve()), 'files': paths + ['BEC.metadata.json']}
