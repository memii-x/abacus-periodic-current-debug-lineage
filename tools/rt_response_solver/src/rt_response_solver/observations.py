"""Versioned native-clock observations, with no implicit ABACUS file conventions.

This is a numerical interchange format, not a ground-state restart format.  The
backend must declare the actual force and polarization conventions and provide
accepted-state identities.  Loading a bundle never certifies those declarations.
"""
from dataclasses import dataclass
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np


SCHEMA = 'abacus.rt-response.observations.v1'
UNITS = {
    'field_time_fs': 'fs', 'field_V_A': 'V/angstrom',
    'force_time_fs': 'fs', 'force_eV_A': 'eV/angstrom',
    'polarization_time_fs': 'fs', 'polarization_C_m2': 'C/m^2',
    'initial_force_eV_A': 'eV/angstrom',
    'initial_polarization_C_m2': 'C/m^2',
}
IDENTITIES = ('source', 'backend', 'binary', 'material', 'snapshot', 'branch',
              'field_profile', 'layout', 'physics')


@dataclass(frozen=True)
class ObservationBundle:
    metadata: dict
    arrays: dict

    def __post_init__(self):
        object.__setattr__(self, 'metadata', copy.deepcopy(self.metadata))
        arrays = {name: np.array(value, dtype=float, copy=True)
                  for name, value in self.arrays.items()}
        for value in arrays.values():
            value.setflags(write=False)
        object.__setattr__(self, 'arrays', arrays)


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)


def field_profile_values(profile, time_fs):
    """ABACUS normalized shifted-erf; parameters are physical fs, never steps."""
    if profile.get('kind') != 'normalized_shifted_erf':
        raise ValueError('only normalized_shifted_erf continuous profiles are supported')
    rate = float(profile['rate_fs_inv'])
    center = float(profile['t0_fs'])
    amplitude = np.asarray(profile['amplitude_V_A'], dtype=float)
    if (not np.isfinite([rate, center]).all() or rate <= 0 or center < 0
            or amplitude.shape != (3,) or not np.isfinite(amplitude).all()):
        raise ValueError('invalid physical shifted-erf parameters')
    time = np.asarray(time_fs, dtype=float)
    if time.ndim != 1 or not np.isfinite(time).all() or np.any(time < 0):
        raise ValueError('profile evaluation requires finite nonnegative physical times')
    initial = math.erfc(rate * center) / 2
    shape = (np.array([math.erfc(rate * (center - t)) / 2 for t in time]) - initial) / (1 - initial)
    return shape[:, None] * amplitude


def _clock(arrays, key):
    time = arrays[key]
    if time.ndim != 1 or not len(time) or np.any(time < 0) or np.any(np.diff(time) <= 0):
        raise ValueError(key + ' must be a strictly increasing nonnegative native clock')
    return time


def validate_bundle(bundle):
    metadata, arrays = bundle.metadata, bundle.arrays
    if metadata.get('schema') != SCHEMA:
        raise ValueError('unsupported observation schema')
    _json(metadata)
    timestep = float(metadata['timestep_fs'])
    if not np.isfinite(timestep) or timestep <= 0:
        raise ValueError('timestep_fs must be positive and finite')
    identities = metadata['identity']
    for key in IDENTITIES:
        value = identities.get(key)
        if not isinstance(value, (str, dict)) or not value:
            raise ValueError('missing accepted identity: ' + key)
    material = identities['material']
    if not isinstance(material, dict):
        raise ValueError('material identity must declare fingerprint and atom_labels')
    labels = material.get('atom_labels')
    if (not material.get('fingerprint') or not isinstance(labels, list) or not labels
            or any(not isinstance(v, str) or not v for v in labels) or len(set(labels)) != len(labels)):
        raise ValueError('material requires fingerprint and unique atom_labels')
    branch = identities['branch']
    if not isinstance(branch, dict) or any(not branch.get(key) for key in ('id', 'family_id', 'parent_snapshot_id')):
        raise ValueError('branch requires id, family_id and parent_snapshot_id')
    snapshot = identities['snapshot']
    snapshot_id = snapshot.get('id') if isinstance(snapshot, dict) else snapshot
    if branch['parent_snapshot_id'] != snapshot_id:
        raise ValueError('branch parent does not identify the mother snapshot')
    profile = identities['field_profile']
    if not isinstance(profile, dict) or not profile.get('id'):
        raise ValueError('field_profile requires a continuous-profile id')
    acceptance = metadata['acceptance']
    if not isinstance(acceptance, dict):
        raise ValueError('acceptance must declare the observation evidence kind')
    if acceptance.get('evidence_kind') not in ('synthetic', 'historical_offline', 'backend_observed'):
        raise ValueError('evidence_kind must distinguish synthetic, historical and backend observations')
    if acceptance.get('scientific_acceptance') != 'unassessed':
        raise ValueError('observation format cannot certify scientific acceptance')
    unknown = set(arrays) - set(UNITS)
    if unknown:
        raise ValueError('unknown observation arrays: ' + ', '.join(sorted(unknown)))
    if any(not np.isfinite(value).all() for value in arrays.values()):
        raise ValueError('nonfinite observation array')
    if 'field_time_fs' not in arrays or 'field_V_A' not in arrays:
        raise ValueError('native field time and all three Cartesian components are required')
    field_time = _clock(arrays, 'field_time_fs')
    if arrays['field_V_A'].shape != (len(field_time), 3):
        raise ValueError('field shape does not match its native clock')
    expected = field_profile_values(profile, field_time)
    # Raw output tolerances permit decimal encoding, not a different continuous
    # field or a timestep-dependent redefinition of the physical center.
    scale = max(float(np.linalg.norm(profile['amplitude_V_A'])), 1e-12)
    if not np.allclose(arrays['field_V_A'], expected, rtol=1e-8, atol=scale * 1e-10):
        raise ValueError('observed field disagrees with the declared continuous profile')
    conventions = metadata['conventions']
    if not isinstance(conventions, dict):
        raise ValueError('conventions must explicitly describe the observations')
    if conventions.get('fixed_ions') is not True:
        raise ValueError('response estimator requires explicitly fixed ions')
    has_observable = False
    for name, shape, convention in (
            ('force', (len(labels), 3), 'total_including_ionic_field'),
            ('polarization', (3,), 'cartesian_continuous_C_m2')):
        value_key = 'force_eV_A' if name == 'force' else 'polarization_C_m2'
        initial_key = 'initial_' + value_key
        time_key = name + '_time_fs'
        present = value_key in arrays or time_key in arrays
        if not present:
            if initial_key in arrays:
                raise ValueError('initial value without corresponding ' + name + ' observations')
            continue
        has_observable = True
        if value_key not in arrays or time_key not in arrays:
            raise ValueError('both values and native time are required for ' + name)
        time = _clock(arrays, time_key)
        if arrays[value_key].shape != (len(time),) + shape:
            raise ValueError(value_key + ' has wrong shape or atom count')
        if conventions.get(name) != convention:
            raise ValueError('unverified observable convention for ' + name)
        if initial_key in arrays and arrays[initial_key].shape != shape:
            raise ValueError(initial_key + ' has wrong shape')
    if not has_observable:
        raise ValueError('bundle must contain force and/or polarization observations')
    return bundle


def save_bundle(bundle, json_path):
    """Write a new JSON/NPZ pair. Existing artifacts are never overwritten."""
    validate_bundle(bundle)
    path = Path(json_path)
    array_path = path.with_suffix('.npz')
    if path == array_path or path.exists() or array_path.exists():
        raise FileExistsError('observation output already exists or is not a JSON path')
    with array_path.open('xb') as stream:
        np.savez_compressed(stream, **bundle.arrays)
    metadata = copy.deepcopy(bundle.metadata)
    metadata['arrays'] = {
        'file': array_path.name,
        'sha256': hashlib.sha256(array_path.read_bytes()).hexdigest(),
        'members': {name: {'shape': list(value.shape), 'dtype': str(value.dtype), 'unit': UNITS[name]}
                    for name, value in bundle.arrays.items()},
    }
    try:
        with path.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + '\n')
    except Exception:
        array_path.unlink()
        raise
    return path


def load_bundle(json_path):
    path = Path(json_path)
    metadata = json.loads(path.read_text(encoding='utf-8'))
    descriptor = metadata.pop('arrays')
    filename = descriptor['file']
    if Path(filename).name != filename or filename in ('.', '..') or '\\' in filename:
        raise ValueError('observation NPZ must be a sibling filename')
    array_path = path.parent / filename
    if hashlib.sha256(array_path.read_bytes()).hexdigest() != descriptor['sha256']:
        raise ValueError('observation NPZ sha256 mismatch')
    with np.load(array_path, allow_pickle=False) as raw:
        if set(raw.files) != set(descriptor['members']):
            raise ValueError('NPZ member inventory mismatch')
        arrays = {key: raw[key] for key in raw.files}
    for name, value in arrays.items():
        member = descriptor['members'][name]
        if (member['shape'] != list(value.shape) or member['dtype'] != str(value.dtype)
                or member['unit'] != UNITS.get(name)):
            raise ValueError('NPZ shape/dtype/unit descriptor mismatch: ' + name)
    bundle = ObservationBundle(metadata, arrays)
    return validate_bundle(bundle)
