"""Native binary-WFC and field restart identities; no solver image format."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path
import re
import struct

from .material import digest


CHECKPOINT_CAPABILITY = 'abacus_native_restart_v1'
CHECKPOINT_SCHEMA = 'abacus.rt-response.native-restart.v1'
RECORD_SCHEMA = 'abacus.rt-response.native-restart-record.v1'
STORAGE = 'binary_wfc_and_Restart_td'
MARKER_NAME = 'response_restart.complete'
MARKER_KEYS = {'schema', 'source_id', 'branch_id', 'mpi_ranks',
               'electronic_step', 'backend_commit', 'storage'}
_WFC_NAME = re.compile(r'wfk([1-9][0-9]*)g([1-9][0-9]*)_nao[.]dat')


class CheckpointError(ValueError):
    """Native restart files are missing, damaged or incompatible."""


def sha256(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def physical_input(values):
    """Only duration, suffix and output switches may vary between segments."""
    allowed = {'md_nstep', 'td_tend', 'suffix', 'init_wfc', 'md_restart', 'read_file_dir'}
    return {key: value for key, value in values.items()
            if key not in allowed and not key.startswith(('out_', 'dump_'))}


def identity(manifest, branch, capability, binary_sha256, input_values, layout):
    return {'source_id': manifest['source_id'], 'branch_id': branch['id'],
            'mpi_ranks': manifest['resources']['mpi_ranks'],
            'electronic_step': branch['propagation_steps'],
            'backend_commit': capability['source_commit'],
            'binary_sha256': binary_sha256, 'timestep_fs': branch['timestep_fs'],
            'physical_input_sha256': digest(physical_input(input_values)),
            'kpoint_mode': branch['kpoint_mode'], 'field_profile': branch['field_profile'],
            'branch_layout_id': layout['branch_layout_id'],
            'native_map_sha256': digest(layout['native_map']),
            'native_k_count': layout['representative_k_count_spin_free']}


def require_capability(capability, required):
    if required and capability is not None and capability.get('checkpoint') != CHECKPOINT_CAPABILITY:
        raise CheckpointError('backend must declare checkpoint=abacus_native_restart_v1 before any SCF or continuation')


def read_marker(path):
    path = Path(path)
    if not path.is_file() or path.is_symlink() or path.stat().st_size > 65536:
        raise CheckpointError('native restart completion marker is missing or invalid: ' + str(path))
    try:
        text = path.read_bytes().decode('utf-8')
    except UnicodeError as error:
        raise CheckpointError('native restart marker is not UTF-8') from error
    if '\r' in text or not text.endswith('\n'):
        raise CheckpointError('native restart marker must use complete LF-terminated lines')
    values = {}
    for line in text.splitlines():
        if line.count('=') != 1:
            raise CheckpointError('native restart marker requires exactly one key=value per line')
        key, value = line.split('=', 1)
        if key not in MARKER_KEYS or key in values or not value or value != value.strip():
            raise CheckpointError('native restart marker has an unknown, duplicate or empty field')
        values[key] = value
    if set(values) != MARKER_KEYS:
        raise CheckpointError('native restart marker has an incomplete field inventory')
    if values['schema'] != CHECKPOINT_SCHEMA or values['storage'] != STORAGE:
        raise CheckpointError('native restart marker schema or storage is unsupported')
    for key in ('mpi_ranks', 'electronic_step'):
        if not re.fullmatch(r'[1-9][0-9]*', values[key]):
            raise CheckpointError('native restart marker requires a positive decimal ' + key)
        values[key] = int(values[key])
    return values


def _wfc_header(path, expected_step):
    """Current native complex-NAO binary header; text WFC is never accepted."""
    match = _WFC_NAME.fullmatch(path.name)
    if match is None or int(match[2]) != expected_step + 1:
        raise CheckpointError('native WFC filename must identify its absolute accepted step')
    with path.open('rb') as stream:
        header = stream.read(36)
    if len(header) != 36:
        raise CheckpointError('native binary WFC header is truncated')
    index, kx, ky, kz, bands, basis = struct.unpack('<i3d2i', header)
    if (index != int(match[1]) or bands <= 0 or basis <= 0
            or not all(math.isfinite(value) for value in (kx, ky, kz))):
        raise CheckpointError('native binary WFC k index, coordinates or dimensions are invalid')
    expected_size = 36 + bands * (20 + basis * 16)
    if path.stat().st_size != expected_size:
        raise CheckpointError('native binary WFC length differs from its header dimensions')
    return {'k_index': index, 'k_cartesian': [kx, ky, kz], 'nbands': bands, 'nbasis': basis}


def _field_restart(path, expected):
    rows = [line.split('#', 1)[0].strip() for line in path.read_text(encoding='utf-8').splitlines()]
    rows = [row.split() for row in rows if row]
    if len(rows) != 3 or [len(row) for row in rows] != [5, 3, 3]:
        raise CheckpointError('Restart_td.txt is incomplete or has extra state')
    try:
        step, left, gauge = [int(value) for value in rows[0][:3]]
        dt = float(rows[0][3])
        source = int(rows[0][4])
        vectors = [[float(value) for value in row] for row in rows[1:]]
    except ValueError as error:
        raise CheckpointError('Restart_td.txt has invalid numeric state') from error
    if (step != expected['electronic_step'] or left not in (step - 1, step)
            or gauge != 2 or source != 0 or not math.isfinite(dt) or dt <= 0
            or not all(math.isfinite(value) for row in vectors for value in row)):
        raise CheckpointError('Restart_td.txt step, gauge or field source differs from this branch')
    # Native code validates its exact physical-time conversion on restore.
    return {'electronic_step': step, 'left_step': left, 'gauge': gauge,
            'dt_au': dt, 'A_left_ha': vectors[0], 'A_right_ha': vectors[1]}


def validate_checkpoint(directory, expected, recorded=None):
    """Freeze the native inventory and bind it to the original physical branch."""
    directory = Path(directory)
    if not directory.is_absolute() or not directory.is_dir() or directory.is_symlink():
        raise CheckpointError('native restart directory must be an existing absolute directory')
    entries = list(directory.iterdir())
    if {path.name for path in entries} != {MARKER_NAME, 'Restart_td.txt', 'WFC'}:
        raise CheckpointError('native restart root contains missing or unknown files')
    if any(path.is_symlink() for path in entries) or not (directory / 'WFC').is_dir():
        raise CheckpointError('native restart paths cannot be symbolic links')
    marker_path = directory / MARKER_NAME
    marker_hash = sha256(marker_path)
    marker = read_marker(marker_path)
    for key in ('source_id', 'branch_id', 'mpi_ranks', 'electronic_step', 'backend_commit'):
        if marker[key] != expected.get(key):
            raise CheckpointError('native restart marker identity mismatch: ' + key)
    wfc_files = sorted((directory / 'WFC').iterdir())
    if not wfc_files or any(not path.is_file() or path.is_symlink() for path in wfc_files):
        raise CheckpointError('native restart WFC directory is empty or contains unsupported paths')
    headers = [{'file': path.relative_to(directory).as_posix(),
                **_wfc_header(path, expected['electronic_step'])} for path in wfc_files]
    if (len(headers) != expected['native_k_count']
            or {row['k_index'] for row in headers} != set(range(1, expected['native_k_count'] + 1))
            or len({(row['nbands'], row['nbasis']) for row in headers}) != 1):
        raise CheckpointError('native binary WFC inventory or dimensions differ from the actual k layout')
    restart = _field_restart(directory / 'Restart_td.txt', expected)
    files = [{'file': path.relative_to(directory).as_posix(), 'size_bytes': path.stat().st_size,
              'sha256': sha256(path)} for path in [directory / 'Restart_td.txt', *wfc_files]]
    if sha256(marker_path) != marker_hash:
        raise CheckpointError('native restart marker changed while reading its files')
    record = {'schema': RECORD_SCHEMA, 'directory': str(directory), 'identity': expected,
              'marker': {'file': MARKER_NAME, 'sha256': marker_hash}, 'files': files,
              'native_wfc_layout': headers, 'native_field_restart': restart,
              'continuation_kind': 'native_wfc_fixed_psi_endpoint_rebuild',
              'propagator_history_saved': False, 'scientific_acceptance': 'unassessed'}
    if recorded is not None and record != recorded:
        raise CheckpointError('native restart receipt or file hashes changed after completion')
    return record


def ensure_unused(directory):
    if Path(directory).exists():
        raise CheckpointError('native restart output directory already exists: ' + str(directory))
