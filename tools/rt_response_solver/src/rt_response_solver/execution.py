"""Native-memory worker preparation and bounded, single-node process coordination.

Only small requests and identities cross this Python layer. ABACUS owns the
distributed snapshot and all numerical arrays. Capability and runtime failures
never fall back to SCF recomputation, disk restart, or synthetic propagation.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import shutil
import subprocess
import time
import uuid

from .grid import read_kpt
from .material import digest, read_material

WORKER_SCHEMA = 'abacus.rt-response.worker.v1'
PREPARED_SCHEMA = 'abacus.rt-response.prepared.v1'
CAPABILITY_SCHEMA = 'abacus.rt-response.capabilities.v1'
READY_SCHEMA = 'abacus.rt-response.ready.v1'


class ExecutionError(ValueError):
    """A rejected or failed native execution; never a scientific acceptance."""


class BackendNotSupported(ExecutionError):
    """The selected executable does not advertise the required native contract."""


def file_sha256(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def _json(path, value):
    text = json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + '\n'
    path = Path(path)
    temporary = path.with_name(path.name + '.' + uuid.uuid4().hex + '.tmp')
    try:
        temporary.write_text(text, encoding='utf-8', newline='\n')
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def read_input(path):
    """Read unambiguous INPUT entries without silently dropping duplicates."""
    values = {}
    for number, raw in enumerate(Path(path).read_text(encoding='utf-8-sig').splitlines(), 1):
        text = raw.split('#', 1)[0].split('//', 1)[0].strip()
        if not text or text == 'INPUT_PARAMETERS':
            continue
        fields = text.split(None, 1)
        if len(fields) != 2:
            raise ExecutionError(f'INPUT line {number}: expected a key and value')
        key, value = fields
        key = key.lower()
        if key in values:
            raise ExecutionError(f'duplicate INPUT key: {key}')
        values[key] = value
    return values


def _truth(value):
    value = str(value).lower()
    if value in ('1', 'true', '.true.'):
        return True
    if value in ('0', 'false', '.false.'):
        return False
    raise ExecutionError('expected a boolean INPUT value, found ' + value)


def _require(values, key, expected, default=None):
    actual = values.get(key, default)
    if actual is None or str(actual).lower() != str(expected).lower():
        raise BackendNotSupported(f'template requires {key}={expected}; found {actual!r}')


def _number(values, key, default=None):
    try:
        result = float(values.get(key, default))
    except (TypeError, ValueError) as error:
        raise ExecutionError('a finite numeric INPUT value is required: ' + key) from error
    if not math.isfinite(result):
        raise ExecutionError('nonfinite INPUT value: ' + key)
    return result


def validate_template(values):
    """Check the first adapter's intentionally narrow physical support envelope."""
    required = {'calculation': 'md', 'esolver_type': 'tddft', 'basis_type': 'lcao',
                'nspin': '1', 'td_stype': '2', 'symmetry': '1', 'chg_extrap': 'none'}
    for key, value in required.items():
        _require(values, key, value)
    _require(values, 'device', 'cpu', 'cpu')
    _require(values, 'precision', 'double', 'double')
    _require(values, 'init_wfc', 'atomic', 'atomic')
    _require(values, 'init_chg', 'atomic', 'atomic')
    _require(values, 'kpar', '1', '1')
    _require(values, 'bndpar', '1', '1')
    _require(values, 'vdw_method', 'none', 'none')
    _require(values, 'assume_isolated', 'none', 'none')
    _require(values, 'td_propagator', '3')
    _require(values, 'td_orthonormalize_every', '1', '1')
    if values.get('ks_solver', '').lower() not in ('genelpa', 'elpa', 'scalapack_gvx', 'lapack'):
        raise BackendNotSupported('explicit supported CPU ks_solver required: genelpa, elpa, scalapack_gvx or lapack')
    if not _truth(values.get('td_orthonormalize', 'false')):
        raise BackendNotSupported('fixed-sewing propagation requires td_orthonormalize=1')
    if not _truth(values.get('td_fixed_sewing_frame', 'false')):
        raise BackendNotSupported('template requires td_fixed_sewing_frame=1')
    if _truth(values.get('td_kpoint_symmetry', 'false')):
        raise BackendNotSupported('first native snapshot adapter requires same full-BZ layout')
    functional = values.get('dft_functional', '').lower()
    if functional not in ('pbe', 'pbesol', 'lda', 'pz', 'pw'):
        raise BackendNotSupported('only explicit supported semilocal functionals are accepted')
    for key in ('md_restart', 'restart_load', 'init_vecpot_file', 'noncolin', 'lspinorb',
                'dft_plus_u', 'dft_plus_dmft', 'imp_sol', 'deepks_scf', 'ocp', 'gamma_only',
                'efield_flag', 'dip_cor_flag', 'gate_flag', 'cal_stress'):
        if _truth(values.get(key, 'false')):
            raise BackendNotSupported('native memory adapter does not support ' + key)
    for key in ('td_occupation_threshold', 'td_error_k', 'td_error_t0', 'td_error_amp'):
        if key in values:
            raise BackendNotSupported('use current canonical erf interface; unsupported template key ' + key)
    if not math.isclose(_number(values, 'scf_thr'), 1e-10, rel_tol=1e-12):
        raise BackendNotSupported('current solver baseline requires scf_thr=1e-10')
    if any(part != '5' for part in values.get('td_ttype', '').split()) or 'td_ttype' not in values:
        raise BackendNotSupported('first demo requires a common normalized shifted-erf profile')
    try:
        rates = [float(v) for v in values['td_erf_rate'].split()]
        centers = [float(v) for v in values['td_erf_t0'].split()]
    except (ValueError, KeyError) as error:
        raise ExecutionError('explicit td_erf_rate and td_erf_t0 in physical fs are required') from error
    count = len(values['td_ttype'].split())
    if len(rates) != count or len(centers) != count or not count:
        raise ExecutionError('erf profile occurrence counts do not match')
    if (not all(math.isfinite(v) and v > 0 for v in rates)
            or not all(math.isfinite(v) and v >= 0 for v in centers)):
        raise ExecutionError('erf rate must be positive and t0 nonnegative')
    if any(value != rates[0] for value in rates) or any(value != centers[0] for value in centers):
        raise BackendNotSupported('all field components must have exactly the same physical erf profile')
    return {'kind': 'normalized_shifted_erf', 'rate_fs_inv': rates[0], 't0_fs': centers[0],
            'definition': '(erfc(rate*(t0-t))-erfc(rate*t0))/(2-erfc(rate*t0))'}


@dataclass(frozen=True)
class Resources:
    mpi_ranks: int = 1
    omp_threads: int = 1
    cpu_budget: int = 12
    max_concurrent: int = 1
    memory_budget_bytes: int = 16 * 1024**3
    max_snapshot_bytes: int = 1024**3
    branch_memory_bytes: int = 4 * 1024**3

    def validate(self):
        if any(type(value) is not int or value <= 0 for value in asdict(self).values()):
            raise ExecutionError('all resource limits must be positive integers')
        worker_cpus = self.mpi_ranks * self.omp_threads
        # A producer remains alive while branches run. Its MPI/OpenMP allotment
        # stays reserved even while waiting rather than oversubscribing it.
        if worker_cpus * (self.max_concurrent + 1) > self.cpu_budget:
            raise ExecutionError('CPU budget must include resident producer and all concurrent branches')
        # A wire-size cap is not a peak-memory cap. Serialization, import and
        # shared pages can coexist with native solver storage. Budget four wire
        # copies for every resident worker group, in addition to its configured
        # solver estimate; measured native peak RSS remains a separate gate.
        required = (4 * self.mpi_ranks * self.max_snapshot_bytes * (self.max_concurrent + 1)
                    + (self.max_concurrent + 1) * self.branch_memory_bytes)
        if required > self.memory_budget_bytes:
            raise ExecutionError('memory budget does not cover snapshot cap, producer and private branches')


def probe_backend(command, *, timeout_seconds=15):
    """Read a small capability JSON; a missing feature is never inferred."""
    command = _command(command)
    try:
        completed = subprocess.run(command + ['--rt-response-capabilities'], capture_output=True,
                                   text=True, timeout=timeout_seconds, check=False,
                                   env=_environment(1))
    except (OSError, subprocess.TimeoutExpired) as error:
        raise BackendNotSupported('cannot read native-memory backend capabilities: ' + str(error)) from error
    if completed.returncode != 0:
        raise BackendNotSupported('backend capability query failed; no electronic run was started')
    try:
        capability = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise BackendNotSupported('backend capability output is not a supported JSON object') from error
    required = {'schema': CAPABILITY_SCHEMA, 'native_memory': True,
                'worker_protocol': WORKER_SCHEMA, 'transport': 'posix_shm',
                'layout_mode': 'same_full_bz', 'cleanup': True}
    if not isinstance(capability, dict) or any(capability.get(k) != v for k, v in required.items()):
        raise BackendNotSupported('backend does not support native_memory worker.v1 with same full-BZ POSIX shm')
    if capability['native_memory'] is not True or capability['cleanup'] is not True:
        raise BackendNotSupported('native_memory and cleanup capabilities must be explicit JSON booleans')
    if not isinstance(capability.get('backend_id'), str) or not capability['backend_id'].strip():
        raise BackendNotSupported('backend must advertise an explicit backend_id')
    if not isinstance(capability.get('source_commit'), str) or not capability['source_commit'].strip():
        raise BackendNotSupported('backend must declare source_commit separately from input identity')
    return capability


def _command(command):
    if isinstance(command, (str, Path)):
        command = [str(command)]
    if not command or any(not isinstance(token, str) or not token or '\x00' in token for token in command):
        raise ExecutionError('backend command must be a nonempty argument list')
    executable = shutil.which(command[0])
    if executable is None:
        raise BackendNotSupported('backend executable is not available: ' + command[0])
    # Independent worker cwd cannot change the meaning of the executable path.
    return [str(Path(executable).resolve()), *command[1:]]


def _environment(omp_threads):
    result = os.environ.copy()
    result.update({'OMP_NUM_THREADS': str(omp_threads), 'OMP_DYNAMIC': 'FALSE',
                   'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1',
                   'BLIS_NUM_THREADS': '1', 'VECLIB_MAXIMUM_THREADS': '1',
                   'NUMEXPR_NUM_THREADS': '1'})
    return result


def _input_text(original, updates):
    """Preserve every unmodified line, including the caller's scientific choices."""
    result = []
    remaining = dict(updates)
    for line in original.splitlines():
        fields = line.split('#', 1)[0].split('//', 1)[0].strip().split(None, 1)
        key = fields[0].lower() if fields else ''
        if key in remaining:
            result.append(f'{key:<26} {remaining.pop(key)}')
        else:
            result.append(line)
    result.extend(f'{key:<26} {value}' for key, value in remaining.items())
    return '\n'.join(result) + '\n'


def _relative_asset(template, name, kind, values):
    directory = Path(values.get(kind + '_dir', '.'))
    path = directory / name
    if not path.is_absolute():
        path = template / path
    path = path.resolve()
    if not path.is_file():
        raise ExecutionError('missing physical input asset: ' + str(path))
    return path


def _assets(stru, template, values):
    lines = [line.split('#', 1)[0].strip() for line in stru.read_text(encoding='utf-8').splitlines()]
    lines = [line for line in lines if line]
    try:
        start = lines.index('ATOMIC_SPECIES') + 1
        species = []
        while start < len(lines) and len(lines[start].split()) >= 3:
            fields = lines[start].split()
            species.append((fields[0], fields[2]))
            start += 1
        start = lines.index('NUMERICAL_ORBITAL') + 1
    except ValueError as error:
        raise ExecutionError('LCAO STRU requires ATOMIC_SPECIES and NUMERICAL_ORBITAL') from error
    if not species:
        raise ExecutionError('no species in STRU')
    records = []
    for index, (label, pseudo) in enumerate(species):
        for kind, name in (('pseudo', pseudo), ('orbital', lines[start + index])):
            relative = Path(name)
            if relative.is_absolute() or '..' in relative.parts:
                raise ExecutionError('STRU assets must use safe relative names for isolated input staging')
            source = _relative_asset(template, name, kind, values)
            records.append({'kind': kind, 'label': label, 'name': name,
                            'source': str(source), 'sha256': file_sha256(source)})
    return records


def _require_fixed_stru(stru):
    lines = [line.split('#', 1)[0].strip() for line in stru.read_text(encoding='utf-8').splitlines()]
    lines = [line for line in lines if line]
    try:
        index = lines.index('ATOMIC_POSITIONS') + 2
        while index < len(lines):
            count = int(lines[index + 2])
            index += 3
            for line in lines[index:index + count]:
                fields = line.split()
                if len(fields) < 6 or fields[3:6] != ['0', '0', '0']:
                    raise BackendNotSupported('all STRU atom mobility flags must explicitly be 0 0 0')
            index += count
    except BackendNotSupported:
        raise
    except (ValueError, IndexError) as error:
        raise ExecutionError('unsupported STRU atom-position records') from error


def prepare(plan_path, template_dir, output_dir, *, resources=None, backend=None,
            launcher=(), timeout_seconds=3600):
    """Create reviewable isolated inputs; this function never performs an SCF/RT."""
    resources = resources or Resources()
    resources.validate()
    if type(timeout_seconds) is not int or timeout_seconds <= 0:
        raise ExecutionError('worker timeout must be a positive integer number of seconds')
    plan_path, template, root = (Path(path).resolve() for path in (plan_path, template_dir, output_dir))
    plan = _read_json(plan_path)
    if plan.get('schema') != 'abacus.rt-response.plan.v1':
        raise ExecutionError('unsupported plan schema')
    if plan.get('plan_id') != digest({key: value for key, value in plan.items() if key != 'plan_id'}):
        raise ExecutionError('plan content does not match its plan_id')
    if plan.get('snapshot_contract', {}).get('first_layout') != 'same_full_bz':
        raise BackendNotSupported('first native-memory demo only supports a same full-BZ snapshot layout')
    values = read_input(template / 'INPUT')
    profile = validate_template(values)
    if values['ks_solver'].lower() == 'lapack' and resources.mpi_ranks != 1:
        raise BackendNotSupported('the existing LCAO lapack solver requires one MPI rank')
    stru = (template / values.get('stru_file', 'STRU')).resolve()
    kpt = (template / values.get('kpoint_file', 'KPT')).resolve()
    if file_sha256(stru) != plan.get('source', {}).get('sha256'):
        raise ExecutionError('template STRU bytes do not match the planned material')
    if read_kpt(kpt) != plan.get('grid'):
        raise ExecutionError('template KPT does not match the planned mesh')
    _require_fixed_stru(stru)
    assets = _assets(stru, template, values)
    canonical_directories = {}
    for kind in ('pseudo', 'orbital'):
        directory = Path(values.get(kind + '_dir', '.'))
        if not directory.is_absolute():
            directory = template / directory
        absolute = directory.resolve().as_posix()
        if any(character.isspace() for character in absolute):
            raise ExecutionError('canonical ' + kind + '_dir contains whitespace; provide an existing '
                                 'ABACUS-compatible canonical path alias rather than copying assets')
        canonical_directories[kind + '_dir'] = absolute
    selected = []
    names = plan.get('chosen', {}).get('fields', [])
    by_name = {row['name']: row for row in plan.get('direction_candidates', [])}
    if not names or len(names) != len(set(names)):
        raise ExecutionError('plan must select distinct field directions')
    for name in names:
        if name not in by_name:
            raise ExecutionError('chosen field is absent from plan candidates')
        direction = by_name[name]['unit_cartesian_direction']
        if (len(direction) != 3 or not all(math.isfinite(v) for v in direction)
                or not math.isclose(sum(v * v for v in direction), 1.0, rel_tol=1e-8)):
            raise ExecutionError('planned direction must be a finite Cartesian unit vector')
        selected.append(direction)
    steps = []
    for dt in plan.get('timesteps_fs', []):
        duration = plan.get('duration_fs', 0)
        if not math.isfinite(dt) or dt <= 0 or not math.isfinite(duration) or duration <= 0:
            raise ExecutionError('finite positive duration and time steps are required')
        count = round(duration / dt)
        if count < 1 or not math.isclose(count * dt, duration, rel_tol=1e-10):
            raise ExecutionError('duration must end on every native electronic grid')
        steps.append(count)
    if len(steps) != 2 or not plan['timesteps_fs'][0] < plan['timesteps_fs'][1]:
        raise ExecutionError('two increasing extrapolation time steps are required')
    amplitude = plan.get('field_amplitude_V_A', 0)
    if not math.isfinite(amplitude) or amplitude <= 0:
        raise ExecutionError('a finite positive planned field amplitude is required')
    command = _command(backend) if backend is not None else None
    capability = probe_backend(command) if command is not None else None
    if resources.mpi_ranks > 1 and not launcher:
        raise ExecutionError('MPI worker groups require an explicit launcher argument list')
    if launcher and not any('{ranks}' in part for part in launcher):
        raise ExecutionError('launcher must contain an explicit {ranks} placeholder')
    run_id = uuid.uuid4().hex
    snapshot_prefix = '/abacus_rtresponse_' + run_id
    original = (template / 'INPUT').read_text(encoding='utf-8-sig')
    source_identity = {'template_input_sha256': file_sha256(template / 'INPUT'),
                       'stru_sha256': file_sha256(stru), 'kpt_sha256': file_sha256(kpt),
                       'assets': assets, 'physical_parameters': values,
                       'material_fingerprint': plan['material_fingerprint']}
    source_id = digest(source_identity)
    # Canonicalize the executed physical model separately from template and
    # snapshot identity. Direction, native h, frame counts and output names may
    # differ within an extrapolation family; the remaining physics may not.
    varying = {'suffix', 'stru_file', 'kpoint_file', 'pseudo_dir', 'orbital_dir',
               'td_dt', 'md_dt', 'md_nstep', 'md_tfirst', 'md_type', 'estep_per_md',
               'fixed_atoms', 'td_vext', 'td_ttype', 'td_vext_dire', 'td_erf_rate',
               'td_erf_t0', 'td_erf_amp', 'td_tstart', 'td_tend', 'cal_force',
               'berry_phase', 'gdir'}
    physics = {'input': {key: value for key, value in values.items()
                         if key not in varying and not key.startswith(('out_', 'dump_'))},
               'stru_sha256': source_identity['stru_sha256'],
               'kpt_sha256': source_identity['kpt_sha256'],
               'assets': [{'kind': row['kind'], 'label': row['label'], 'sha256': row['sha256']}
                          for row in assets],
               'field_profile': profile, 'field_amplitude_V_A': amplitude,
               'duration_fs': plan['duration_fs'], 'fixed_ions': True,
               'td_tstart': 1, 'td_tend': max(steps), 'estep_per_md': 1,
               'layout_mode': 'same_full_bz'}
    material = read_material(stru)
    if material.fingerprint != plan['material_fingerprint']:
        raise ExecutionError('template material fingerprint differs from plan; regenerate an up-to-date plan')
    root.mkdir(parents=True, exist_ok=False)
    control = root / 'control'
    control.mkdir()
    branches = []
    common = {'stru_file': 'STRU', 'kpoint_file': 'KPT', 'fixed_atoms': '1',
              'estep_per_md': '1', 'td_tstart': '1', 'td_tend': str(max(steps)),
              'cal_force': '1', 'dump_force': '1', 'out_efield': '1', 'out_vecpot': '1',
              'out_current': '1', 'berry_phase': '1' if 'epsilon' in plan['targets'] else '0',
              'gdir': '0', 'md_tfirst': '0', 'md_type': 'nve', **canonical_directories}
    for direction_index, direction in enumerate(selected):
        nonzero = [(i + 1, amplitude * component) for i, component in enumerate(direction) if component != 0.0]
        for dt_index, (dt, count) in enumerate(zip(plan['timesteps_fs'], steps)):
            branch_id = f'd{direction_index:02d}_h{dt_index:02d}'
            cwd = root / 'branches' / branch_id
            cwd.mkdir(parents=True)
            updates = {**common, 'suffix': 'response_' + run_id[:12] + '_' + branch_id,
                       'td_dt': format(dt, '.17g'), 'md_nstep': str(count + 1),
                       'td_vext': '1', 'td_ttype': ' '.join('5' for _ in nonzero),
                       'td_vext_dire': ' '.join(str(i) for i, _ in nonzero),
                       'td_erf_rate': ' '.join(format(profile['rate_fs_inv'], '.17g') for _ in nonzero),
                       'td_erf_t0': ' '.join(format(profile['t0_fs'], '.17g') for _ in nonzero),
                       'td_erf_amp': ' '.join(format(v, '.17g') for _, v in nonzero)}
            (cwd / 'INPUT').write_text(_input_text(original, updates), encoding='utf-8', newline='\n')
            shutil.copyfile(stru, cwd / 'STRU')
            shutil.copyfile(kpt, cwd / 'KPT')
            field_profile = {**profile, 'amplitude_V_A': [amplitude * x for x in direction]}
            field_profile['id'] = digest(field_profile)
            branches.append({'id': branch_id, 'family_id': f'd{direction_index:02d}',
                             'cwd': cwd.relative_to(root).as_posix(), 'timestep_fs': dt,
                             'propagation_steps': count, 'field_profile': field_profile,
                             'unit_cartesian_direction': direction,
                             'requested_reduced_k_candidate': names[direction_index],
                             'execution_layout': 'same_full_bz',
                             'k_reduction_enabled': False})
    producer = root / 'producer'
    producer.mkdir()
    producer_values = read_input(root / branches[0]['cwd'] / 'INPUT')
    producer_updates = {**common, 'suffix': 'response_' + run_id[:12] + '_producer',
                        'md_nstep': '0'}
    first_input = (root / branches[0]['cwd'] / 'INPUT').read_text(encoding='utf-8')
    (producer / 'INPUT').write_text(_input_text(first_input, producer_updates), encoding='utf-8', newline='\n')
    shutil.copyfile(stru, producer / 'STRU')
    shutil.copyfile(kpt, producer / 'KPT')
    manifest = {'schema': PREPARED_SCHEMA, 'run_id': run_id, 'plan': plan,
                'plan_file_sha256': file_sha256(plan_path), 'source_identity': source_identity,
                'source_id': source_id, 'snapshot_prefix': snapshot_prefix,
                'physics_id': digest(physics), 'physics_identity': physics,
                'material': {'fingerprint': plan['material_fingerprint'],
                             'atom_labels': material.labels, 'lattice_A': material.lattice.tolist(),
                             'source': plan['source'], 'source_sha256': source_identity['stru_sha256']},
                'backend_command': command, 'capabilities': capability,
                'backend_binary_sha256': file_sha256(command[0]) if command else None,
                'launcher': list(launcher), 'resources': asdict(resources),
                'memory_estimate': {'wire_copy_factor_per_resident_worker': 4,
                                    'native_peak_measured': False,
                                    'private_solver_memory': 'user_supplied_estimate_not_OS_limit'},
                'timeout_seconds': timeout_seconds, 'branches': branches,
                'producer': {'cwd': 'producer', 'timestep_fs': float(producer_values['td_dt'])},
                'execution_layout': 'same_full_bz', 'k_reduction_enabled': False,
                'planned_k_reduction_status': 'geometric_prediction_not_enabled_in_snapshot_adapter',
                'acceptance': {'evidence_kind': 'prepared_only', 'scientific_acceptance': 'unassessed'},
                'runtime': {'state': 'prepared', 'processes_started': 0}}
    files = [*producer.glob('*'), *(root / branch['cwd'] / name for branch in branches for name in ('INPUT', 'STRU', 'KPT'))]
    manifest['staged_files'] = {path.relative_to(root).as_posix(): file_sha256(path) for path in files}
    manifest['prepared_id'] = digest(manifest)
    _json(root / 'prepared.json', manifest)
    return manifest


def explain(value):
    """Small review summary without binding or starting a backend."""
    if value.get('schema') == PREPARED_SCHEMA:
        return {'schema': 'abacus.rt-response.explanation.v1', 'run_id': value['run_id'],
                'trajectory_count': len(value['branches']), 'scf_count': 1,
                'execution_layout': value['execution_layout'], 'k_reduction_enabled': False,
                'resources': value['resources'], 'state': value['runtime']['state'],
                'scientific_acceptance': 'unassessed'}
    if value.get('schema') != 'abacus.rt-response.plan.v1':
        raise ExecutionError('explain requires a plan or prepared manifest')
    return {'schema': 'abacus.rt-response.explanation.v1', 'plan_id': value['plan_id'],
            'selection_policy': value['selection_policy'], 'chosen': value['chosen'],
            'first_execution_layout': 'same_full_bz', 'k_reduction_enabled': False,
            'planned_k_reduction_status': 'geometric_prediction_only',
            'scientific_acceptance': 'unassessed'}


def _worker_request(path, manifest, role, branch=None):
    root = Path(path).parent.parent
    branch_id = branch['id'] if branch else role
    output = root / (branch['cwd'] if branch else 'producer') / 'observations.tsv'
    fields = {'schema': WORKER_SCHEMA, 'role': role, 'snapshot_prefix': manifest['snapshot_prefix'],
              'source_id': manifest['source_id'], 'ready_path': str(root / 'control' / 'ready.json'),
              'release_path': str(root / 'control' / 'release'), 'branch_id': branch_id,
              'propagation_steps': str(branch['propagation_steps'] if branch else 0),
              'mpi_ranks': str(manifest['resources']['mpi_ranks']),
              'timeout_seconds': str(manifest['timeout_seconds']), 'output_path': str(output),
              'max_snapshot_bytes': str(manifest['resources']['max_snapshot_bytes'])}
    if any('\n' in value or '\r' in value or '\x00' in value for value in fields.values()):
        raise ExecutionError('worker request fields cannot contain newlines or NUL')
    Path(path).write_text(''.join(f'{key}={value}\n' for key, value in fields.items()), encoding='utf-8', newline='\n')


def _launch(command, launcher, ranks, request, cwd, env):
    prefix = [part.replace('{ranks}', str(ranks)) for part in launcher]
    stdout = (cwd / (request.stem + '.stdout.log')).open('wb')
    stderr = (cwd / (request.stem + '.stderr.log')).open('wb')
    kwargs = {'cwd': str(cwd), 'env': env, 'stdout': stdout, 'stderr': stderr,
              'stdin': subprocess.DEVNULL}
    if os.name == 'nt':
        kwargs['creationflags'] = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
    else:
        kwargs['start_new_session'] = True
    try:
        return subprocess.Popen(prefix + command + ['--rt-response-worker', str(request)], **kwargs)
    finally:
        stdout.close()
        stderr.close()


def _stop(process):
    if process is None:
        return
    try:
        if os.name == 'nt' and process.poll() is None:
            # taskkill /T addresses only this freshly created process tree.
            subprocess.run(['taskkill', '/PID', str(process.pid), '/T', '/F'],
                           capture_output=True, timeout=10, check=False,
                           creationflags=subprocess.CREATE_NO_WINDOW)
        elif os.name != 'nt':
            os.killpg(process.pid, signal.SIGTERM)
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            if os.name != 'nt':
                os.killpg(process.pid, signal.SIGKILL)
            else:
                process.kill()
            process.wait(timeout=5)
    except ProcessLookupError:
        pass


def _verify_ready(path, manifest):
    ready = _read_json(path)
    required = {'schema': READY_SCHEMA, 'status': 'ready',
                'snapshot_prefix': manifest['snapshot_prefix'], 'source_id': manifest['source_id'],
                'mpi_ranks': manifest['resources']['mpi_ranks']}
    if not isinstance(ready, dict) or any(ready.get(key) != value for key, value in required.items()):
        raise ExecutionError('producer readiness identity mismatch')
    total = ready.get('snapshot_bytes_total')
    cap = manifest['resources']['max_snapshot_bytes'] * manifest['resources']['mpi_ranks']
    if type(total) is not int or not 0 < total <= cap or not ready.get('layout_id'):
        raise ExecutionError('producer readiness has invalid snapshot size or layout identity')
    return ready


def _save_bundle(tsv_path, metadata, *, berry_path, output_path):
    from .observations import bundle_from_native
    return bundle_from_native(tsv_path, metadata, berry_path=berry_path, output_path=output_path)


def _collect_observations(root, manifest, branch, state, record):
    """Normalize this exact worker protocol's outputs, preserving all native files."""
    cwd = root / branch['cwd']
    berry_path = None
    if 'epsilon' in manifest['plan']['targets']:
        suffix = read_input(cwd / 'INPUT')['suffix']
        candidate = cwd / ('OUT.' + suffix) / 'berry_pol.log'
        if not candidate.is_file() or candidate.stat().st_size == 0:
            raise ExecutionError('requested dielectric response has no nonempty native gdir=0 Berry log')
        berry_path = candidate
    material = manifest['material']
    evidence = 'synthetic' if state['capabilities'].get('evidence_kind') == 'synthetic' else 'backend_observed'
    branch_identity = {'id': branch['id'], 'family_id': branch['family_id'],
                       'parent_snapshot_id': manifest['snapshot_prefix']}
    metadata = {'schema': 'abacus.rt-response.observations.v1',
                'timestep_fs': branch['timestep_fs'],
                'identity': {'source': {'commit': state['capabilities']['source_commit'],
                                        'backend_id': state['capabilities']['backend_id']},
                             'backend': state['capabilities']['backend_id'],
                             'binary': state['binary_sha256'], 'material': material,
                             'snapshot': manifest['snapshot_prefix'], 'branch': branch_identity,
                             'field_profile': branch['field_profile'],
                             'layout': state['snapshot']['layout_id'],
                             'physics': manifest['physics_id']},
                'conventions': {'fixed_ions': True, 'force': 'total_including_ionic_field'},
                'acceptance': {'evidence_kind': evidence, 'scientific_acceptance': 'unassessed'},
                'input_source_id': manifest['source_id'],
                'execution': {'requested_propagation_steps': branch['propagation_steps'],
                              'initial_endpoint_included': True},
                'native_protocol': WORKER_SCHEMA}
    if berry_path is not None:
        metadata['conventions']['polarization'] = 'cartesian_continuous_C_m2'
        record['native_berry'] = berry_path.relative_to(root).as_posix()
        record['native_berry_sha256'] = file_sha256(berry_path)
    bundle_path = cwd / 'observations.json'
    bundle = _save_bundle(cwd / 'observations.tsv', metadata, berry_path=berry_path, output_path=bundle_path)
    endpoints = bundle.metadata['native_endpoints']['electronic_step']
    expected_last = branch['propagation_steps']
    if len(endpoints) != expected_last + 1 or endpoints[-1] != expected_last:
        raise ExecutionError('native observations do not contain the complete requested propagation interval')
    record['observation_bundle'] = bundle_path.relative_to(root).as_posix()
    record['observation_bundle_sha256'] = file_sha256(bundle_path)


def _analysis_manifest(root, manifest, state):
    pairs = []
    by_id = {row['id']: row for row in state['branches']}
    for family in dict.fromkeys(branch['family_id'] for branch in manifest['branches']):
        members = sorted((b for b in manifest['branches'] if b['family_id'] == family),
                         key=lambda b: b['timestep_fs'])
        if len(members) != 2:
            raise ExecutionError('each response family must contain exactly two native time steps')
        pairs.append({'fine': by_id[members[0]['id']]['observation_bundle'],
                      'coarse': by_id[members[1]['id']]['observation_bundle']})
    result = {'schema': 'abacus.rt-response.analysis.v1', 'pairs': pairs, 'baseline': 'initial',
              'targets': list(manifest['plan']['targets'])}
    # The exact original STRU bytes are already staged and hashed. Geometry
    # fingerprinting ignores source path spelling; canonical provenance remains
    # in manifest.source_identity and each bundle's material.source record.
    result['geometry'] = {'material_path': manifest['producer']['cwd'] + '/STRU',
                          'tolerance_A': manifest['plan'].get('geometry', {}).get('tolerance_A', 1e-6)}
    path = root / 'analysis.json'
    _json(path, result)
    state['analysis_manifest'] = path.relative_to(root).as_posix()


def execute(prepared_path, *, backend=None, poll_seconds=0.05):
    """Run one producer and isolated branch process groups in an existing allocation.

    Calling this operation starts scientific work when given a real backend;
    deployment/user authorization belongs to its caller, not a hidden fallback.
    """
    path = Path(prepared_path).resolve()
    if path.is_dir():
        path = path / 'prepared.json'
    root = path.parent
    manifest = _read_json(path)
    if manifest.get('schema') != PREPARED_SCHEMA:
        raise ExecutionError('unsupported prepared manifest schema')
    expected = manifest.get('prepared_id')
    if expected != digest({key: value for key, value in manifest.items() if key != 'prepared_id'}):
        raise ExecutionError('prepared manifest identity mismatch')
    resources = Resources(**manifest['resources'])
    resources.validate()
    for relative, expected_sha in manifest['staged_files'].items():
        target = (root / relative).resolve()
        if not target.is_relative_to(root) or file_sha256(target) != expected_sha:
            raise ExecutionError('staged physical input was changed: ' + relative)
    for record in manifest['source_identity']['assets']:
        if file_sha256(record['source']) != record['sha256']:
            raise ExecutionError('canonical physical input asset was changed: ' + record['source'])
    if manifest['execution_layout'] != 'same_full_bz' or manifest['k_reduction_enabled']:
        raise BackendNotSupported('native adapter cannot execute reduced snapshot layouts')
    command = _command(backend if backend is not None else manifest.get('backend_command'))
    capability = probe_backend(command)
    if manifest.get('capabilities') is not None and capability != manifest['capabilities']:
        raise BackendNotSupported('backend capabilities changed after preparation')
    binary_sha = file_sha256(command[0])
    if manifest.get('backend_binary_sha256') is not None and binary_sha != manifest['backend_binary_sha256']:
        raise BackendNotSupported('backend executable bytes changed after preparation')
    control = root / 'control'
    for existing in ('ready.json', 'release', 'execution.json', 'execute.lock'):
        if (control / existing).exists():
            raise ExecutionError('execution directory was already used; prepare a new isolated run')
    lock = control / 'execute.lock'
    with lock.open('x', encoding='utf-8') as stream:
        stream.write(str(os.getpid()) + '\n')
    state = {'schema': 'abacus.rt-response.execution.v1', 'run_id': manifest['run_id'],
             'prepared_id': manifest['prepared_id'], 'source_id': manifest['source_id'],
             'snapshot_prefix': manifest['snapshot_prefix'], 'capabilities': capability,
             'backend_command': command, 'binary_sha256': binary_sha,
             'execution_layout': 'same_full_bz', 'k_reduction_enabled': False,
             'state': 'starting', 'branches': [], 'cleanup': 'pending',
             'scientific_acceptance': 'unassessed', 'errors': []}
    result_path = control / 'execution.json'
    _json(result_path, state)
    producer = None
    active = []
    started = time.monotonic()
    deadline = started + manifest['timeout_seconds']
    env = _environment(resources.omp_threads)
    producer_request = control / 'producer.request'
    _worker_request(producer_request, manifest, 'producer')
    try:
        producer = _launch(command, manifest['launcher'], resources.mpi_ranks,
                           producer_request, root / 'producer', env)
        ready_path = control / 'ready.json'
        while not ready_path.exists():
            if producer.poll() is not None:
                raise ExecutionError(f'producer exited before snapshot readiness (code {producer.returncode})')
            if time.monotonic() >= deadline:
                raise ExecutionError('producer readiness timeout')
            time.sleep(poll_seconds)
        state['snapshot'] = _verify_ready(ready_path, manifest)
        if state['snapshot'].get('backend_id') != capability['backend_id']:
            raise ExecutionError('producer backend identity differs from the queried executable')
        state['state'] = 'propagating'
        _json(result_path, state)
        pending = list(manifest['branches'])
        while pending or active:
            if producer.poll() is not None:
                raise ExecutionError('producer exited while branches were still using its snapshot')
            if time.monotonic() >= deadline:
                raise ExecutionError('response worker deadline exceeded')
            while pending and len(active) < resources.max_concurrent:
                branch = pending.pop(0)
                request = control / (branch['id'] + '.request')
                _worker_request(request, manifest, 'branch', branch)
                process = _launch(command, manifest['launcher'], resources.mpi_ranks,
                                  request, root / branch['cwd'], env)
                record = {'id': branch['id'], 'cwd': branch['cwd'], 'pid': process.pid,
                          'state': 'running', 'timestep_fs': branch['timestep_fs'],
                          'propagation_steps': branch['propagation_steps']}
                state['branches'].append(record)
                active.append((process, branch, record))
                _json(result_path, state)
            finished = []
            for process, branch, record in active:
                code = process.poll()
                if code is None:
                    continue
                record['exit_code'] = code
                record['state'] = 'completed' if code == 0 else 'failed'
                finished.append((process, branch, record))
                if code != 0:
                    raise ExecutionError(f'branch {branch["id"]} failed (code {code})')
                output = root / branch['cwd'] / 'observations.tsv'
                if not output.is_file() or output.stat().st_size == 0:
                    raise ExecutionError(f'branch {branch["id"]} returned without native observations')
                record['native_observations'] = output.relative_to(root).as_posix()
                record['native_observations_sha256'] = file_sha256(output)
                corrected = output.with_name(output.name + '.native_corrected.tsv')
                if corrected.is_file():
                    if corrected.stat().st_size == 0:
                        raise ExecutionError('native corrected-force audit sidecar is empty')
                    record['native_corrected_force_audit'] = corrected.relative_to(root).as_posix()
                    record['native_corrected_force_audit_sha256'] = file_sha256(corrected)
                _collect_observations(root, manifest, branch, state, record)
            for completed in finished:
                active.remove(completed)
            _json(result_path, state)
            if pending or active:
                time.sleep(poll_seconds)
        _analysis_manifest(root, manifest, state)
        state['state'] = 'completed_unassessed'
    except BaseException as error:
        state['state'] = 'interrupted' if isinstance(error, KeyboardInterrupt) else 'failed'
        state['errors'].append(str(error))
        for process, _, record in active:
            _stop(process)
            if record['state'] == 'running':
                record['state'] = 'terminated'
                record['exit_code'] = process.poll()
    finally:
        # No snapshot may be unlinked while a branch process is still alive.
        for process, _, _ in active:
            _stop(process)
        (control / 'release').write_text('release\n', encoding='utf-8', newline='\n')
        if producer is not None and producer.poll() is None:
            try:
                producer.wait(timeout=10)
            except subprocess.TimeoutExpired:
                _stop(producer)
        if producer is not None:
            state['producer_exit_code'] = producer.poll()
            if producer.returncode != 0 and state['state'] == 'completed_unassessed':
                state['state'] = 'failed'
                state['errors'].append('producer exited unsuccessfully after release')
        # Cleanup is idempotent and implemented natively, including crash paths.
        # It is run even after graceful release to verify/finish all rank names.
        cleanup_request = control / 'cleanup.request'
        _worker_request(cleanup_request, manifest, 'cleanup')
        cleanup = None
        try:
            cleanup = _launch(command, (), resources.mpi_ranks,
                              cleanup_request, root / 'producer', env)
            code = cleanup.wait(timeout=15)
            state['cleanup'] = 'complete' if code == 0 else 'failed'
            if code != 0:
                state['errors'].append(f'native snapshot cleanup failed (code {code})')
        except (OSError, subprocess.TimeoutExpired) as error:
            _stop(cleanup)
            state['cleanup'] = 'failed'
            state['errors'].append('native snapshot cleanup failed: ' + str(error))
        if state['cleanup'] != 'complete':
            state['state'] = 'failed'
        state['elapsed_seconds'] = time.monotonic() - started
        _json(result_path, state)
    return state
