"""Versioned native-clock observations, with no implicit ABACUS file conventions.

This is a numerical interchange format, not a ground-state restart format.  The
backend must declare the actual force and polarization conventions and provide
accepted-state identities.  Loading a bundle never certifies those declarations.
"""
from dataclasses import dataclass
import copy
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np


SCHEMA = 'abacus.rt-response.observations.v1'
UNITS = {
    'field_time_fs': 'fs', 'field_V_A': 'V/angstrom',
    'force_time_fs': 'fs', 'force_eV_A': 'eV/angstrom',
    'polarization_time_fs': 'fs', 'polarization_C_m2': 'C/m^2',
    'initial_force_eV_A': 'eV/angstrom',
    'initial_polarization_C_m2': 'C/m^2',
    'polarization_native_C_m2': 'C/m^2',
    'polarization_branch_shift': 'integer_lattice_quanta',
    'polarization_quantum_C_m2': 'C/m^2',
}
IDENTITIES = ('source', 'backend', 'binary', 'material', 'snapshot', 'branch',
              'field_profile', 'layout', 'physics')


@dataclass(frozen=True)
class ObservationBundle:
    metadata: dict
    arrays: dict

    def __post_init__(self):
        object.__setattr__(self, 'metadata', copy.deepcopy(self.metadata))
        if any(np.iscomplexobj(value) for value in self.arrays.values()):
            raise ValueError('observation arrays must be real, not complex')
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
        if initial_key in arrays and time[0] == 0 and not np.allclose(
                arrays[initial_key], arrays[value_key][0], rtol=1e-12, atol=1e-14):
            raise ValueError(initial_key + ' differs from its native accepted t=0 observation')
    polar_diagnostics = {'polarization_native_C_m2', 'polarization_branch_shift', 'polarization_quantum_C_m2'}
    if polar_diagnostics & set(arrays):
        if not polar_diagnostics <= set(arrays) or 'polarization_C_m2' not in arrays:
            raise ValueError('polarization branch diagnostics require raw P, shift, quanta and continuous P')
        time = arrays['polarization_time_fs']
        native = arrays['polarization_native_C_m2']
        shift = arrays['polarization_branch_shift']
        quanta = arrays['polarization_quantum_C_m2']
        if native.shape != (len(time), 3) or shift.shape != native.shape or quanta.shape != (3, 3):
            raise ValueError('invalid polarization branch diagnostic shape')
        if np.any(shift != np.rint(shift)) or np.linalg.matrix_rank(quanta) != 3:
            raise ValueError('invalid polarization integer shift or lattice quantum')
        if not np.allclose(native + shift @ quanta, arrays['polarization_C_m2'], rtol=1e-12, atol=1e-14):
            raise ValueError('continuous polarization does not close with raw P and native lattice quanta')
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


def _native_endpoints(path, atom_count, timestep_fs):
    """Exact response-worker TSV v1; never guess legacy MD_dump conventions."""
    prefix = ['electronic_step', 'time_fs', 'Ex_V_A', 'Ey_V_A', 'Ez_V_A',
              'Ax_ha', 'Ay_ha', 'Az_ha', 'energy_Ry', 'accepted_source_version']
    expected = prefix + [f'F{axis}_{atom}_eV_A' for atom in range(atom_count) for axis in 'xyz']
    with Path(path).open(encoding='utf-8', newline='') as stream:
        rows = list(csv.reader(stream, delimiter='\t'))
    if not rows or rows[0] != expected:
        raise ValueError('native endpoint TSV v1 header/atom inventory mismatch')
    rows = [row for row in rows[1:] if row]
    if not rows or any(len(row) != len(expected) for row in rows):
        raise ValueError('empty or incomplete native endpoint TSV')
    try:
        steps = [int(row[0]) for row in rows]
        versions = [int(row[9]) for row in rows]
        values = np.array([[float(value) for value in row[1:9] + row[10:]] for row in rows])
    except (TypeError, ValueError) as error:
        raise ValueError('nonnumeric native endpoint TSV') from error
    if steps != list(range(len(steps))):
        raise ValueError('native endpoints must start at step 0 and be contiguous')
    if (any(value <= 0 or value >= 2**64 for value in versions)
            or any(right <= left for left, right in zip(versions, versions[1:]))):
        raise ValueError('native accepted_source_version must be positive and increase; it is not inferred from step')
    if not np.isfinite(values).all():
        raise ValueError('nonfinite native endpoint data')
    times = values[:, 0]
    if not np.allclose(times, np.array(steps) * timestep_fs, rtol=0, atol=1e-9):
        raise ValueError('native endpoint physical times disagree with electronic_step * timestep_fs')
    arrays = {'field_time_fs': times, 'field_V_A': values[:, 1:4],
              'force_time_fs': times, 'force_eV_A': values[:, 8:].reshape(len(times), atom_count, 3),
              'initial_force_eV_A': values[0, 8:].reshape(atom_count, 3)}
    auxiliary = {'format': 'abacus.rt-response.endpoints.v1',
                 'electronic_step': steps, 'accepted_source_version': versions,
                 'energy_Ry': values[:, 7].tolist(), 'vector_potential_ha': values[:, 4:7].tolist()}
    return arrays, auxiliary


_NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?'
_SAMPLE = re.compile(r'^\s*RT_BERRY_SAMPLE electronic_step=(\d+)\s+time_fs=(' + _NUMBER
                     + r')\s+gdir=(\d+)\s+link_order=(\d+)\s*$')
_POLAR = re.compile(r'^\s*P_xyz\s*=\s*(' + _NUMBER + r')\s+(' + _NUMBER
                    + r')\s+(' + _NUMBER + r')\s+C/m\^2\s*$')
_DIRECTION = re.compile(r'^\s*The calculated polarization direction is in R([123]) direction\s*$')
_MODULUS = re.compile(r'^\s*P\s*=\s*(' + _NUMBER + r')\s*\(mod\s*(' + _NUMBER
                      + r')\)\s*\(\s*(' + _NUMBER + r')\s*,\s*(' + _NUMBER
                      + r')\s*,\s*(' + _NUMBER + r')\s*\)\s*C/m\^2\s*$')


def _native_berry(path, lattice_A, timestep_fs, endpoint_times, max_fractional_step):
    """gdir=0 full Cartesian native log, with explicit branch-continuity evidence."""
    lattice = np.asarray(lattice_A, dtype=float)
    if (lattice.shape != (3, 3) or not np.isfinite(lattice).all()
            or abs(np.linalg.det(lattice)) < 1e-10):
        raise ValueError('native Berry conversion requires the original Cartesian lattice_A')
    if not 0 < max_fractional_step < 0.5:
        raise ValueError('polarization branch step guard must be strictly between 0 and half a quantum')
    lines = Path(path).read_text(encoding='utf-8').splitlines()
    samples = []
    current = None
    direction = None
    for line in lines:
        sample = _SAMPLE.match(line)
        if sample:
            if current is not None:
                samples.append(current)
            current = {'step': int(sample[1]), 'time_fs': float(sample[2]),
                       'gdir': int(sample[3]), 'link_order': int(sample[4]), 'modulus': {}}
            direction = None
            continue
        if 'RT_BERRY_SAMPLE' in line:
            raise ValueError('unsupported or malformed native Berry sample metadata')
        if current is None:
            continue
        match = _DIRECTION.match(line)
        if match:
            direction = int(match[1])
            continue
        match = _MODULUS.match(line)
        if match:
            if direction is None or direction in current['modulus']:
                raise ValueError('duplicate or unassigned native Berry lattice quantum')
            current['modulus'][direction] = float(match[2])
            continue
        match = _POLAR.match(line)
        if match:
            if 'polarization' in current:
                raise ValueError('duplicate full Cartesian Berry polarization sample')
            current['polarization'] = [float(match[i]) for i in range(1, 4)]
    if current is not None:
        samples.append(current)
    if not samples:
        raise ValueError('native Berry log has no explicit RT samples')
    if any(sample['gdir'] != 0 or 'polarization' not in sample
           or set(sample['modulus']) != {1, 2, 3} for sample in samples):
        raise ValueError('native Berry requires gdir=0, full Cartesian XYZ and three native lattice quanta')
    times = np.array([sample['time_fs'] for sample in samples])
    steps = [sample['step'] for sample in samples]
    if (steps[0] != 0 or any(right <= left for left, right in zip(steps, steps[1:]))
            or not np.allclose(times, np.array(steps) * timestep_fs, rtol=0, atol=1e-9)
            or np.any(times < 0) or np.any(np.diff(times) <= 0)
            or any(step >= len(endpoint_times) for step in steps)
            or not np.allclose(times, endpoint_times[steps], rtol=0, atol=1e-9)):
        raise ValueError('native Berry clock/accepted endpoints are inconsistent or lack initial t=0')
    if len({sample['link_order'] for sample in samples}) != 1:
        raise ValueError('native Berry link_order changes inside one branch')
    moduli = np.array([[sample['modulus'][i] for i in (1, 2, 3)] for sample in samples])
    if (not np.isfinite(moduli).all() or np.any(moduli <= 0)
            or not np.allclose(moduli, moduli[0], rtol=1e-10, atol=1e-14)):
        raise ValueError('native Berry lattice quantum is nonpositive or changes with time')
    quanta = lattice / np.linalg.norm(lattice, axis=1)[:, None] * moduli[0, :, None]
    raw = np.array([sample['polarization'] for sample in samples])
    if not np.isfinite(raw).all():
        raise ValueError('nonfinite native Berry polarization')
    fractional = raw @ np.linalg.inv(quanta)
    increments = np.diff(fractional, axis=0)
    jumps = np.rint(increments)
    reduced = increments - jumps
    if np.any(abs(reduced) >= max_fractional_step):
        raise ValueError('native Berry branch continuity unresolved: physical increment too large for the quantum guard')
    if np.any(abs(jumps) > 1):
        raise ValueError('native Berry branch jump exceeds one lattice quantum per observed interval')
    shift = np.vstack([np.zeros(3), -np.cumsum(jumps, axis=0)])
    continuous = raw + shift @ quanta
    arrays = {'polarization_time_fs': times, 'polarization_C_m2': continuous,
              'initial_polarization_C_m2': continuous[0], 'polarization_native_C_m2': raw,
              'polarization_branch_shift': shift, 'polarization_quantum_C_m2': quanta}
    auxiliary = {'format': 'ABACUS RT_BERRY_SAMPLE gdir=0 + P_xyz C/m^2 + R1/R2/R3 moduli',
                 'electronic_step': steps, 'link_order': samples[0]['link_order'],
                 'branch_unwrap': 'nearest_integer_in_native_lattice_quantum_coordinates_anchored_at_initial_raw_P',
                 'branch_assumption': 'actual physical increment between samples is less than half a lattice quantum',
                 'maximum_fractional_step_guard': max_fractional_step,
                 'maximum_observed_reduced_fractional_step': float(np.max(abs(reduced))) if len(reduced) else 0.0,
                 'quantum_vectors_are_rows': True,
                 'unit_conversion': 'native C/m^2 preserved; no replacement of source conversion constants',
                 'continuity_does_not_certify_sampling_sufficient': True}
    return arrays, auxiliary


def bundle_from_native(tsv_path, metadata, berry_path=None, output_path=None,
                       max_polarization_fractional_step=0.25):
    """Convert only the explicit response-worker v1 endpoints/native gdir=0 Berry.

    A force-only bundle is supported when ``berry_path`` is None. Passing a
    missing, zero-byte, partial or unsupported Berry log is an error; a cached
    log or another run's polarization is never substituted. The caller supplies
    accepted identities/conventions; this parser adds raw-source hashes and
    native accepted source counters, without promoting scientific acceptance.
    """
    metadata = copy.deepcopy(metadata)
    atom_count = len(metadata['identity']['material']['atom_labels'])
    endpoint_hash = hashlib.sha256(Path(tsv_path).read_bytes()).hexdigest()
    arrays, endpoint_info = _native_endpoints(tsv_path, atom_count, metadata['timestep_fs'])
    if hashlib.sha256(Path(tsv_path).read_bytes()).hexdigest() != endpoint_hash:
        raise ValueError('native endpoint output changed while reading')
    source = {'path': str(Path(tsv_path).resolve()),
              'sha256': endpoint_hash}
    metadata['native_endpoints'] = {**endpoint_info, **source}
    if berry_path is not None:
        material = metadata['identity']['material']
        if 'lattice_A' not in material:
            raise ValueError('native Berry adapter requires identity.material.lattice_A for lattice quanta')
        berry_hash = hashlib.sha256(Path(berry_path).read_bytes()).hexdigest()
        polarization, berry_info = _native_berry(berry_path, material['lattice_A'], metadata['timestep_fs'],
                                                 arrays['field_time_fs'], max_polarization_fractional_step)
        if hashlib.sha256(Path(berry_path).read_bytes()).hexdigest() != berry_hash:
            raise ValueError('native Berry output changed while reading')
        arrays.update(polarization)
        metadata['native_berry'] = {**berry_info, 'path': str(Path(berry_path).resolve()),
                                   'sha256': berry_hash}
    bundle = validate_bundle(ObservationBundle(metadata, arrays))
    if output_path is not None:
        save_bundle(bundle, output_path)
    return bundle
