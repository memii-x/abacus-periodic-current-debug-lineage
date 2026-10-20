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
import shutil
import subprocess
import sys
import time
import uuid

from .grid import grid_from_kspacing, read_kpt
from .material import digest, read_material
from .process_control import (ControllerSignals, ProcessControlError, ProcessOwner,
                              group_members, require_execution_platform,
                              require_group_exited, stop_process_group, wait_group_exit)
from .runtime_resources import AllocationError, CpuReservation, cgroup_memory, sample_session_memory
from .sampling import (MAX_NATIVE_STEP, SAMPLING_CAPABILITY, plan_sampling, sampling_options,
                       validate_sampling_contract)
from .timesteps import validate_timesteps
from .worker_completion import reap_finished
from .math_probe import MathProbeError, probe_python_math

WORKER_SCHEMA = 'abacus.rt-response.worker.v2'
PREPARED_SCHEMA = 'abacus.rt-response.prepared.v2'
CAPABILITY_SCHEMA = 'abacus.rt-response.capabilities.v2'
READY_SCHEMA = 'abacus.rt-response.ready.v2'
LAYOUT_SCHEMA = 'abacus.rt-response.native-layout.v2'
PROJECTION = 'full_to_representatives_same_mpi_ao_fft_bands'
KPOINT_EQUIVALENCE = 'modulo_integer_reciprocal'
RECIPROCAL_SHIFT_CONVENTION = 'target_k_equals_source_k_plus_G'
KPOINT_MODES = ('full_bz', 'field_subgroup')


class ExecutionError(ValueError):
    """A rejected or failed native execution; never a scientific acceptance."""


class BackendNotSupported(ExecutionError):
    """The selected executable does not advertise the required native contract."""


class ResourcePressure(ExecutionError):
    """A new worker must wait; existing workers may continue safely."""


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
    value = json.loads(Path(path).read_text(encoding='utf-8'))
    if not isinstance(value, dict):
        raise ExecutionError('expected a JSON object: ' + str(path))
    return value


def _branch_schedule(branches, plan):
    """Put similar estimated durations next to one another, longest first.

    Reuse the planner's common-plus-k cost seed; these are relative work
    estimates, not calibrated seconds. Stable ties keep the prepared order.
    """
    policy = plan.get('scheduling_policy', 'similar_duration_longest_first_v1')
    if policy not in ('similar_duration_longest_first_v1', 'coarse_first_v1'):
        raise ExecutionError('unsupported scheduling_policy')
    common = plan.get('cost_model', {}).get('common_fraction', 1 / 3)
    if isinstance(common, bool) or not isinstance(common, (int, float)) or not math.isfinite(common) or not 0 <= common <= 1:
        raise ExecutionError('scheduling common_fraction must be finite and between zero and one')
    estimates = []
    for branch in branches:
        fraction = branch['predicted_representative_k_count_spin_free'] / branch['predicted_full_k_count_spin_free']
        work = branch['propagation_steps'] * (common + (1 - common) * fraction)
        estimates.append({'branch_id': branch['id'], 'relative_work': work})
    ordered = sorted(estimates, key=lambda row: row['relative_work'], reverse=True)
    if policy == 'coarse_first_v1':
        timesteps = {branch['id']: branch['timestep_fs'] for branch in branches}
        ordered.sort(key=lambda row: timesteps[row['branch_id']], reverse=True)
    return {'policy': policy,
            'cost_model': 'steps_times_common_plus_k_fraction',
            'estimate_status': 'empirical_seed_not_calibrated_seconds',
            'common_fraction': common, 'estimates': estimates,
            'launch_order': [row['branch_id'] for row in ordered],
            'refill': 'immediate_after_worker_session_exit', 'batch_barrier': False}


def _launch_queue(manifest):
    branches = manifest['branches']
    schedule = manifest.get('scheduling')
    if schedule is None:
        # Frozen pre-policy packages retain their originally prepared FIFO.
        return list(branches)
    if schedule != _branch_schedule(branches, manifest['plan']):
        raise ExecutionError('prepared scheduling does not match branch cost estimates')
    by_id = {branch['id']: branch for branch in branches}
    return [by_id[branch_id] for branch_id in schedule['launch_order']]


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
                'nspin': '1', 'td_stype': '2', 'symmetry': '1'}
    for key, value in required.items():
        _require(values, key, value)
    chg_extrap = str(values.get('chg_extrap', 'first-order')).lower()
    if chg_extrap not in ('none', 'first-order'):
        raise BackendNotSupported('supported charge extrapolation modes are none and first-order')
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
    if 'td_kpoint_symmetry' not in values:
        raise BackendNotSupported('template must explicitly declare td_kpoint_symmetry=0 or 1')
    _truth(values['td_kpoint_symmetry'])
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
    max_concurrent: int = 2
    memory_budget_bytes: int = 18 * 1024**3
    max_snapshot_bytes: int = 512 * 1024**2
    branch_memory_bytes: int = 4 * 1024**3
    # The producer is transient: it publishes the immutable POSIX-SHM mother
    # image and exits before branch workers are allocated. Zero means inherit
    # the branch MPI/OpenMP layout for the transient producer phase.
    producer_mpi_ranks: int = 0
    producer_omp_threads: int = 0
    allocation_scope: str = 'local'

    def validate(self, *, resident_producer=False):
        raw = asdict(self)
        optional = {'producer_mpi_ranks', 'producer_omp_threads'}
        if self.allocation_scope not in ('local', 'single-node'):
            raise ExecutionError('allocation_scope must be local or single-node')
        if any(type(value) is not int or value < 0 or (value == 0 and key not in optional)
               for key, value in raw.items() if key != 'allocation_scope'):
            raise ExecutionError('all resource limits must be positive integers')
        cpu_limit = 12 if self.allocation_scope == 'local' else 64
        if self.cpu_budget > cpu_limit:
            raise ExecutionError(f'{self.allocation_scope} solver allocation is limited to {cpu_limit} logical CPUs')
        worker_cpus = self.mpi_ranks * self.omp_threads
        if worker_cpus * self.max_concurrent > self.cpu_budget:
            raise ExecutionError('CPU budget must cover all concurrent propagation branches')
        producer_ranks = self.producer_mpi_ranks or self.mpi_ranks
        producer_threads = self.producer_omp_threads or self.omp_threads
        producer_cpus = producer_ranks * producer_threads
        if producer_ranks != self.mpi_ranks:
            raise ExecutionError('producer and branches must use the same MPI layout for native snapshot import')
        if producer_cpus > self.cpu_budget:
            raise ExecutionError('CPU budget must cover the transient producer phase')
        if resident_producer:
            if producer_threads != self.omp_threads:
                raise BackendNotSupported('separate producer threads require snapshot_detach support')
            if worker_cpus * (self.max_concurrent + 1) > self.cpu_budget:
                raise ExecutionError('CPU budget must include the old backend resident producer')
        # A wire-size cap is not a peak-memory cap. Serialization, import and
        # shared pages can coexist with native solver storage. Budget four wire
        # copies for every resident worker group, in addition to its configured
        # solver estimate; measured native peak RSS remains a separate gate.
        if self.estimated_peak_bytes(resident_producer=resident_producer) > self.memory_budget_bytes:
            raise ExecutionError('memory budget does not cover the snapshot and private branches')

    def estimated_peak_bytes(self, *, resident_producer=False):
        wire = self.mpi_ranks * self.max_snapshot_bytes
        worker = 4 * wire + self.branch_memory_bytes
        if resident_producer:
            return worker * (self.max_concurrent + 1)
        # The immutable snapshot outlives the producer. Each importing branch
        # still needs conservative wire/decode scratch as well as native state.
        return max(worker, wire + worker * self.max_concurrent)

    @property
    def effective_producer_mpi_ranks(self):
        return self.producer_mpi_ranks or self.mpi_ranks

    @property
    def effective_producer_omp_threads(self):
        return self.producer_omp_threads or self.omp_threads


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
                'snapshot_layout': 'full_bz', 'projection': PROJECTION,
                'native_k_evidence_schema': LAYOUT_SCHEMA, 'cleanup': True}
    if not isinstance(capability, dict) or any(capability.get(k) != v for k, v in required.items()):
        raise BackendNotSupported('backend does not support native_memory worker.v2 with audited full-to-representative projection')
    if capability.get('kpoint_equivalence') != KPOINT_EQUIVALENCE:
        raise BackendNotSupported('backend must declare kpoint_equivalence=modulo_integer_reciprocal for this client')
    modes = capability.get('branch_layout_modes')
    if (not isinstance(modes, list) or len(modes) != len(KPOINT_MODES)
            or any(not isinstance(mode, str) for mode in modes) or set(modes) != set(KPOINT_MODES)):
        raise BackendNotSupported('backend must declare full_bz and field_subgroup branch layout modes')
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


def _kspacing_grid(stru, values):
    """Derive ABACUS's automatic Gamma/MP grid without reading KPT."""
    try:
        result = grid_from_kspacing(stru, values)
    except ValueError as error:
        raise ExecutionError(str(error)) from error
    result['source'] = 'input:kspacing'
    result['kspacing'] = float(values['kspacing'])
    return result


def _environment(omp_threads):
    result = os.environ.copy()
    result.update({'OMP_NUM_THREADS': str(omp_threads), 'OMP_DYNAMIC': 'FALSE',
                   'OMP_WAIT_POLICY': 'PASSIVE',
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


def _require_berry_sampling_capability(capability, schedules):
    if (any(item.get('berry_evaluation') == 'explicit_berry_steps_v1' for item in schedules)
            and capability is not None and capability.get('berry_sampling') != 'explicit_berry_steps_v1'):
        raise BackendNotSupported('window Berry requires backend berry_sampling=explicit_berry_steps_v1')


def _require_sampling_capability(capability, segmented):
    if segmented and capability is not None and capability.get('observation_sampling') != SAMPLING_CAPABILITY:
        raise BackendNotSupported('segmented sampling requires backend observation_sampling='
                                  + SAMPLING_CAPABILITY + '; no electronic run was started')


def _require_charge_prediction_capability(capability, mode):
    if capability is not None and mode != 'none':
        modes = capability.get('charge_extrapolation_modes')
        if not isinstance(modes, list) or mode not in modes:
            raise BackendNotSupported('backend must explicitly support chg_extrap=' + mode
                                      + '; no electronic run was started')


def prepare(plan_path, template_dir, output_dir, *, resources=None, backend=None,
            launcher=(), timeout_seconds=3600, kpoint_mode='field_subgroup', sampling=None,
            chg_extrap='first-order', checkpoint_final=False):
    """Create reviewable isolated inputs; this function never performs an SCF/RT."""
    resources = resources or Resources()
    resources.validate()
    if type(checkpoint_final) is not bool:
        raise ExecutionError('checkpoint_final must be an explicit boolean')
    options = sampling_options(sampling)
    if kpoint_mode not in (*KPOINT_MODES, 'both'):
        raise ExecutionError('kpoint_mode must be full_bz, field_subgroup or both')
    modes = KPOINT_MODES if kpoint_mode == 'both' else (kpoint_mode,)
    if type(timeout_seconds) is not int or timeout_seconds <= 0:
        raise ExecutionError('worker timeout must be a positive integer number of seconds')
    plan_path, template, root = (Path(path).resolve() for path in (plan_path, template_dir, output_dir))
    plan = _read_json(plan_path)
    if plan.get('schema') != 'abacus.rt-response.plan.v1':
        raise ExecutionError('unsupported plan schema')
    if plan.get('plan_id') != digest({key: value for key, value in plan.items() if key != 'plan_id'}):
        raise ExecutionError('plan content does not match its plan_id')
    if plan.get('snapshot_contract', {}).get('first_layout') not in ('same_full_bz', 'full_bz'):
        raise BackendNotSupported('native-memory execution requires a complete full-BZ mother snapshot')
    values = read_input(template / 'INPUT')
    if chg_extrap not in ('none', 'first-order'):
        raise ExecutionError('chg_extrap must be none or first-order')
    run_values = {**values, 'chg_extrap': chg_extrap,
                  'berry_link_order': values.get('berry_link_order', '2')}
    profile = validate_template(run_values)
    if values['ks_solver'].lower() == 'lapack' and resources.mpi_ranks != 1:
        raise BackendNotSupported('the existing LCAO lapack solver requires one MPI rank')
    stru = (template / values.get('stru_file', 'STRU')).resolve()
    if file_sha256(stru) != plan.get('source', {}).get('sha256'):
        raise ExecutionError('template STRU bytes do not match the planned material')
    kpt = None
    kpoint_source = 'file:' + values.get('kpoint_file', 'KPT')
    if 'kspacing' in values and float(values['kspacing']) > 0:
        generated_grid = _kspacing_grid(stru, values)
        planned_grid = plan.get('grid', {})
        if (planned_grid.get('mesh') != generated_grid['mesh']
                or planned_grid.get('offset') != generated_grid['offset']
                or planned_grid.get('type') != generated_grid['type']):
            raise ExecutionError('planned grid does not match INPUT kspacing-generated mesh')
        kpoint_source = generated_grid['source']
    else:
        kpt = (template / values.get('kpoint_file', 'KPT')).resolve()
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
        grid = by_name[name].get('k_grid', {})
        if not isinstance(grid, dict):
            raise ExecutionError('planned k-grid prediction must be an object')
        predicted = grid.get('representatives_spin_free')
        full_count = math.prod(plan['grid']['mesh'])
        if 'field_subgroup' in modes and (grid.get('compatible') is not True
                or type(predicted) is not int or not 0 < predicted <= full_count
                or grid.get('full_spin_free') != full_count or grid.get('time_reversal') is not False):
            raise BackendNotSupported('field_subgroup requires a compatible explicit unitary k-grid prediction: ' + name)
        selected.append((direction, predicted))
    try:
        timestep_contract = validate_timesteps(plan.get('timesteps_fs', []), plan.get('duration_fs', 0))
    except ValueError as error:
        raise ExecutionError(str(error)) from error
    steps = timestep_contract['propagation_steps']
    if any(count >= MAX_NATIVE_STEP for count in steps):
        raise ExecutionError('propagation steps and md_nstep=steps+1 must fit the native signed 32-bit range')
    schedules = None
    if options['mode'] == 'segmented':
        schedules = plan_sampling(
            timestep_contract['timesteps_fs'], plan['duration_fs'], profile['t0_fs'],
            options, timestep_contract['time_tolerance_fs'])
    if schedules is not None and 'epsilon' in plan['targets']:
        for schedule in schedules:
            schedule['berry_evaluation'] = 'explicit_berry_steps_v1'
    amplitude = plan.get('field_amplitude_V_A', 0)
    if not math.isfinite(amplitude) or amplitude <= 0:
        raise ExecutionError('a finite positive planned field amplitude is required')
    command = _command(backend) if backend is not None else None
    capability = probe_backend(command) if command is not None else None
    _require_checkpoint_capability(capability, checkpoint_final)
    _require_sampling_capability(capability, schedules is not None)
    _require_berry_sampling_capability(capability, schedules or [])
    _require_charge_prediction_capability(capability, chg_extrap)
    if capability is not None:
        resources.validate(resident_producer=capability.get('snapshot_detach') is not True)
    if resources.mpi_ranks > 1 and not launcher:
        raise ExecutionError('MPI worker groups require an explicit launcher argument list')
    if launcher and not any('{ranks}' in part for part in launcher):
        raise ExecutionError('launcher must contain an explicit {ranks} placeholder')
    run_id = uuid.uuid4().hex
    snapshot_prefix = '/abacus_rtresponse_' + run_id
    original = (template / 'INPUT').read_text(encoding='utf-8-sig')
    source_identity = {'template_input_sha256': file_sha256(template / 'INPUT'),
                       'stru_sha256': file_sha256(stru),
                       'kpt_sha256': file_sha256(kpt) if kpt is not None else None,
                       'kpoint_source': kpoint_source,
                       'assets': assets, 'physical_parameters': values,
                       'input_overrides': {'chg_extrap': chg_extrap,
                                           'berry_link_order': run_values['berry_link_order']},
                       'material_fingerprint': plan['material_fingerprint']}
    source_id = digest(source_identity)
    # Canonicalize the executed physical model separately from template and
    # snapshot identity. Direction, native h, frame counts and output names may
    # differ within an extrapolation family; the remaining physics may not.
    varying = {'suffix', 'stru_file', 'kpoint_file', 'pseudo_dir', 'orbital_dir',
               'td_dt', 'md_dt', 'md_nstep', 'md_tfirst', 'md_type', 'estep_per_md',
               'fixed_atoms', 'td_vext', 'td_ttype', 'td_vext_dire', 'td_erf_rate',
               'td_erf_t0', 'td_erf_amp', 'td_tstart', 'td_tend', 'cal_force',
               'berry_phase', 'gdir', 'td_kpoint_symmetry'}
    physics = {'input': {key: value for key, value in run_values.items()
                         if key not in varying and not key.startswith(('out_', 'dump_'))},
               'stru_sha256': source_identity['stru_sha256'],
               'kpt_sha256': source_identity['kpt_sha256'],
               'kpoint_source': kpoint_source,
               'assets': [{'kind': row['kind'], 'label': row['label'], 'sha256': row['sha256']}
                          for row in assets],
               'field_profile': profile, 'field_amplitude_V_A': amplitude,
               'duration_fs': plan['duration_fs'], 'fixed_ions': True,
               'td_tstart': 1, 'td_tend': max(steps), 'estep_per_md': 1}
    material = read_material(stru)
    if material.fingerprint != plan['material_fingerprint']:
        raise ExecutionError('template material fingerprint differs from plan; regenerate an up-to-date plan')
    root.mkdir(parents=True, exist_ok=False)
    control = root / 'control'
    control.mkdir()
    branches = []
    common = {'stru_file': 'STRU', 'kpoint_file': values.get('kpoint_file', 'KPT'), 'chg_extrap': chg_extrap,
              'berry_link_order': run_values['berry_link_order'], 'fixed_atoms': '1',
              'estep_per_md': '1', 'td_tstart': '1', 'td_tend': str(max(steps)),
              'cal_force': '1', 'dump_force': '1', 'out_efield': '1', 'out_vecpot': '1',
              'out_current': '1', 'berry_phase': '1' if 'epsilon' in plan['targets'] else '0',
              'gdir': '0', 'md_tfirst': '0', 'md_type': 'nve', **canonical_directories}
    for direction_index, (direction, predicted) in enumerate(selected):
        nonzero = [(i + 1, amplitude * component) for i, component in enumerate(direction) if component != 0.0]
        for mode in modes:
            for dt_index, (dt, count) in enumerate(zip(timestep_contract['timesteps_fs'], steps)):
                family = f'd{direction_index:02d}_{mode}'
                branch_id = family + f'_h{dt_index:02d}'
                cwd = root / 'branches' / branch_id
                cwd.mkdir(parents=True)
                updates = {**common, 'suffix': 'response_' + run_id[:12] + '_' + branch_id,
                           'td_kpoint_symmetry': str(int(mode == 'field_subgroup')),
                           'td_dt': format(dt, '.17g'), 'md_nstep': str(count + 1),
                           'td_vext': '1', 'td_ttype': ' '.join('5' for _ in nonzero),
                           'td_vext_dire': ' '.join(str(i) for i, _ in nonzero),
                           'td_erf_rate': ' '.join(format(profile['rate_fs_inv'], '.17g') for _ in nonzero),
                           'td_erf_t0': ' '.join(format(profile['t0_fs'], '.17g') for _ in nonzero),
                           'td_erf_amp': ' '.join(format(v, '.17g') for _, v in nonzero)}
                (cwd / 'INPUT').write_text(_input_text(original, updates), encoding='utf-8', newline='\n')
                shutil.copyfile(stru, cwd / 'STRU')
                if kpt is not None:
                    shutil.copyfile(kpt, cwd / 'KPT')
                field_profile = {**profile, 'amplitude_V_A': [amplitude * x for x in direction]}
                field_profile['id'] = digest(field_profile)
                branches.append({'id': branch_id, 'family_id': family,
                                 'cwd': cwd.relative_to(root).as_posix(), 'timestep_fs': dt,
                                 'propagation_steps': count, 'field_profile': field_profile,
                                 'unit_cartesian_direction': direction,
                                 'requested_reduced_k_candidate': names[direction_index],
                                 'kpoint_mode': mode, 'snapshot_layout': 'full_bz',
                                 'predicted_full_k_count_spin_free': full_count,
                                 'predicted_representative_k_count_spin_free': predicted if mode == 'field_subgroup' else full_count,
                                 'native_layout_status': 'not_observed',
                                 **({'sampling': schedules[dt_index]} if schedules is not None else {})})
    producer = root / 'producer'
    producer.mkdir()
    producer_values = read_input(root / branches[0]['cwd'] / 'INPUT')
    producer_updates = {**common, 'suffix': 'response_' + run_id[:12] + '_producer',
                        'md_nstep': '0', 'td_kpoint_symmetry': '0'}
    first_input = (root / branches[0]['cwd'] / 'INPUT').read_text(encoding='utf-8')
    (producer / 'INPUT').write_text(_input_text(first_input, producer_updates), encoding='utf-8', newline='\n')
    shutil.copyfile(stru, producer / 'STRU')
    if kpt is not None:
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
                                    'configured_peak_bytes': resources.estimated_peak_bytes(
                                        resident_producer=capability is not None and capability.get('snapshot_detach') is not True),
                                    'native_peak_measured': False,
                                    'private_solver_memory': 'user_supplied_estimate_not_OS_limit'},
                'timeout_seconds': timeout_seconds, 'branches': branches,
                'scheduling': _branch_schedule(branches, plan),
                'timestep_contract': timestep_contract, 'sampling': options,
                'producer': {'cwd': 'producer', 'timestep_fs': float(producer_values['td_dt']),
                             'kpoint_mode': 'full_bz'},
                'snapshot_layout': 'full_bz', 'kpoint_mode': kpoint_mode,
                'planned_k_reduction_status': 'requires_native_counts_maps_and_import_validation',
                'acceptance': {'evidence_kind': 'prepared_only', 'scientific_acceptance': 'unassessed'},
                'runtime': {'state': 'prepared', 'processes_started': 0}}
    if checkpoint_final:
        manifest['checkpoint_final'] = True
    staged_names = ('INPUT', 'STRU', 'KPT') if kpt is not None else ('INPUT', 'STRU')
    files = [*producer.glob('*'), *(root / branch['cwd'] / name for branch in branches for name in staged_names)]
    manifest['staged_files'] = {path.relative_to(root).as_posix(): file_sha256(path) for path in files}
    manifest['prepared_id'] = digest(manifest)
    _json(root / 'prepared.json', manifest)
    return manifest


def explain(value):
    """Small review summary without binding or starting a backend."""
    if value.get('schema') == PREPARED_SCHEMA:
        return {'schema': 'abacus.rt-response.explanation.v1', 'run_id': value['run_id'],
                'trajectory_count': len(value['branches']), 'scf_count': 0 if 'continuation' in value else 1,
                'checkpoint_final': value.get('checkpoint_final', False),
                'continuation': value.get('continuation'),
                'snapshot_layout': value['snapshot_layout'], 'kpoint_mode': value['kpoint_mode'],
                'native_k_reduction_status': 'not_observed',
                'sampling': value.get('sampling', {'mode': 'every_step'}),
                'sampling_schedules': [{'branch_id': branch['id'], **branch['sampling']}
                                       for branch in value['branches'] if 'sampling' in branch],
                'scheduling': value.get('scheduling', {'policy': 'legacy_fifo'}),
                'resources': value['resources'], 'state': value['runtime']['state'],
                'scientific_acceptance': 'unassessed'}
    if value.get('schema') != 'abacus.rt-response.plan.v1':
        raise ExecutionError('explain requires a plan or prepared manifest')
    return {'schema': 'abacus.rt-response.explanation.v1', 'plan_id': value['plan_id'],
            'selection_policy': value['selection_policy'], 'chosen': value['chosen'],
            'snapshot_layout': 'full_bz', 'default_branch_layout': 'field_subgroup',
            'planned_k_reduction_status': 'geometric_prediction_only',
            'scientific_acceptance': 'unassessed'}


def _worker_request_text(path, manifest, role, branch):
    root = Path(path).parent.parent
    branch_id = branch['id'] if branch else role
    output = root / (branch['cwd'] if branch else 'producer') / 'observations.tsv'
    resources = manifest['resources']
    mpi_ranks = resources['mpi_ranks']
    fields = {'schema': WORKER_SCHEMA, 'role': role, 'snapshot_prefix': manifest['snapshot_prefix'],
              'source_id': manifest['source_id'], 'ready_path': str(root / 'control' / 'ready.json'),
              'release_path': str(root / 'control' / 'release'), 'branch_id': branch_id,
              'propagation_steps': str(branch['propagation_steps'] if branch else 0),
              'mpi_ranks': str(mpi_ranks),
              'timeout_seconds': str(manifest['timeout_seconds']), 'output_path': str(output),
              'max_snapshot_bytes': str(manifest['resources']['max_snapshot_bytes']),
              'kpoint_mode': branch['kpoint_mode'] if branch else 'full_bz'}
    if branch is not None:
        if manifest.get('checkpoint_final') is True:
            fields['native_restart_dir'] = str(root / branch['cwd'] / 'native-restart')
        if 'continuation' in branch:
            continuation = branch['continuation']
            start = continuation['resume_step']
            if type(start) is not int or not 0 < start < branch['propagation_steps']:
                raise ExecutionError('resume_step must be positive and smaller than the absolute final step')
            fields['resume_native_restart_dir'] = continuation['native_restart']['directory']
            fields['resume_step'] = str(start)
    if (role == 'producer' and (manifest.get('capabilities') or {}).get('snapshot_detach') is True):
        fields['detach_snapshot'] = '1'
    if branch is not None and 'sampling' in branch:
        schedule = branch['sampling']
        try:
            validate_sampling_contract(schedule, branch['timestep_fs'], branch['propagation_steps'])
        except ValueError as error:
            raise ExecutionError(str(error)) from error
        steps = schedule['electronic_steps']
        if 'continuation' in branch and branch['continuation']['resume_step'] not in steps:
            raise ExecutionError('continuation sampling must retain the duplicate resume endpoint')
        fields['force_sample_steps'] = ','.join(str(step) for step in steps)
        if branch['sampling'].get('berry_evaluation') == 'explicit_berry_steps_v1':
            fields['berry_sample_on_force_steps'] = '1'
    if any('\n' in value or '\r' in value or '\x00' in value for value in fields.values()):
        raise ExecutionError('worker request fields cannot contain newlines or NUL')
    request_text = ''.join(f'{key}={value}\n' for key, value in fields.items())
    if len(request_text.encode('utf-8')) > 65536:
        raise ExecutionError('worker request exceeds the native 64 KiB request limit')
    return request_text


def _require_checkpoint_capability(capability, required):
    from .checkpoint import CheckpointError, require_capability
    try:
        require_capability(capability, required)
    except CheckpointError as error:
        raise BackendNotSupported(str(error)) from error


def _record_checkpoint(root, manifest, branch, state, record):
    if manifest.get('checkpoint_final') is not True:
        return
    from .checkpoint import identity, validate_checkpoint
    cwd = root / branch['cwd']
    expected = identity(manifest, branch, state['capabilities'], state['binary_sha256'],
                        read_input(cwd / 'INPUT'), record['native_layout'])
    receipt = validate_checkpoint(cwd / 'native-restart', expected)
    if 'continuation' in branch:
        parent_layout = branch['continuation']['native_restart']['native_wfc_layout']
        old = [{key: value for key, value in row.items() if key != 'file'} for row in parent_layout]
        new = [{key: value for key, value in row.items() if key != 'file'} for row in receipt['native_wfc_layout']]
        if old != new:
            raise ExecutionError('resumed native WFC dimensions or actual k coordinates changed')
    record['native_restart'] = receipt


def _worker_request(path, manifest, role, branch=None):
    Path(path).write_text(_worker_request_text(path, manifest, role, branch), encoding='utf-8', newline='\n')


def _launch(command, launcher, ranks, request, cwd, env, *, owner, role):
    prefix = [part.replace('{ranks}', str(ranks)) for part in launcher]
    cpu_sets = env.get('ABACUS_RESPONSE_CPU_SETS')
    worker = command + ['--rt-response-worker', str(request)]
    if cpu_sets:
        # MPI can choose its own default binding. Apply each allocated rank's
        # exact CPU subset immediately before exec'ing the native executable.
        worker = [sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'rank',
                  '--cpu-sets', cpu_sets, '--affinity-record', str(cwd / request.stem), '--', *worker]
        prefix = [sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'launch',
                  '--cpu-sets', cpu_sets,
                  *(['--cgroup-procs', env['ABACUS_RESPONSE_CGROUP_PROCS']]
                    if env.get('ABACUS_RESPONSE_CGROUP_PROCS') else []), '--', *prefix]
    stdout = (cwd / (request.stem + '.stdout.log')).open('wb')
    stderr = (cwd / (request.stem + '.stderr.log')).open('wb')
    kwargs = {'cwd': str(cwd), 'env': env, 'stdout': stdout, 'stderr': stderr,
              'stdin': subprocess.DEVNULL}
    try:
        return owner.start(prefix + worker, role=role, **kwargs)
    finally:
        stdout.close()
        stderr.close()


def _stop(process):
    stop_process_group(process)


def _verify_ready(path, manifest):
    ready = _read_json(path)
    required = {'schema': READY_SCHEMA, 'status': 'ready',
                'snapshot_prefix': manifest['snapshot_prefix'], 'source_id': manifest['source_id'],
                'mpi_ranks': manifest['resources']['mpi_ranks']}
    if not isinstance(ready, dict) or any(ready.get(key) != value for key, value in required.items()):
        raise ExecutionError('producer readiness identity mismatch')
    total = ready.get('snapshot_bytes_total')
    cap = manifest['resources']['max_snapshot_bytes'] * manifest['resources']['mpi_ranks']
    if (type(total) is not int or not 0 < total <= cap
            or not isinstance(ready.get('layout_id'), str) or not ready['layout_id'].strip()
            or type(ready.get('mpi_ranks')) is not int):
        raise ExecutionError('producer readiness has invalid snapshot size or layout identity')
    full = ready.get('full_k_count_spin_free')
    representatives = ready.get('representative_k_count_spin_free')
    if (type(full) is not int or full != math.prod(manifest['plan']['grid']['mesh'])
            or type(representatives) is not int or representatives != full):
        raise ExecutionError('producer readiness must attest the planned complete full-BZ snapshot')
    return ready


def _verify_native_layout(path, manifest, branch, state):
    """Validate native evidence, without constructing numerical solver matrices."""
    layout = _read_json(path)
    restored = 'continuation' in branch
    source_layout = (branch['continuation']['parent_native_record']['native_layout']['branch_layout_id']
                     if restored else state['snapshot']['layout_id'])
    required = {'schema': LAYOUT_SCHEMA, 'source_id': manifest['source_id'],
                'snapshot_prefix': manifest['snapshot_prefix'], 'branch_id': branch['id'],
                'backend_id': state['capabilities']['backend_id'],
                'snapshot_layout_id': source_layout,
                'requested_mode': branch['kpoint_mode'], 'effective_mode': branch['kpoint_mode']}
    if any(layout.get(key) != value for key, value in required.items()):
        raise ExecutionError('native branch layout identity or requested mode mismatch')
    expected_common_verification = False if restored else True
    if (layout.get('common_layout_verified') is not expected_common_verification
            or layout.get('time_reversal') is not False):
        raise ExecutionError('native layout must declare actual common MPI/AO/FFT/bands verification and no time reversal')
    full, count = (layout.get(key) for key in ('full_k_count_spin_free', 'representative_k_count_spin_free'))
    if (type(full) is not int or type(count) is not int or not 0 < count <= full
            or full != state['snapshot']['full_k_count_spin_free']):
        raise ExecutionError('native branch k counts differ from the producer full mesh')
    if count != branch['predicted_representative_k_count_spin_free']:
        raise ExecutionError('native representative k count differs from the geometric plan prediction')
    branch_layout_id = layout.get('branch_layout_id')
    if not isinstance(branch_layout_id, str) or not branch_layout_id.strip():
        raise ExecutionError('native branch layout identity is missing')
    mapping = layout.get('native_map')
    if not isinstance(mapping, dict):
        raise ExecutionError('native k-map evidence is missing')

    def indices(key, length, upper, *, unique=False):
        row = mapping.get(key)
        if (not isinstance(row, list) or len(row) != length
                or any(type(index) is not int or not 0 <= index < upper for index in row)
                or (unique and len(set(row)) != length)):
            raise ExecutionError('invalid native k-map ' + key)
        return row

    to_rep = indices('full_to_representative', full, count)
    representatives = indices('representative_full_indices', count, full, unique=True)
    if mapping.get('reciprocal_shift_convention') != RECIPROCAL_SHIFT_CONVENTION:
        raise ExecutionError('native reciprocal shift convention must be target_k_equals_source_k_plus_G')
    shifts = mapping.get('representative_reciprocal_shifts')
    if (not isinstance(shifts, list) or len(shifts) != count
            or any(not isinstance(row, list) or len(row) != 3
                   or any(type(value) is not int or not -(2**63) <= value < 2**63 for value in row)
                   for row in shifts)):
        raise ExecutionError('native representative_reciprocal_shifts must be Nrep by 3 signed int64 integers')
    zero_shifts = all(value == 0 for row in shifts for value in row)
    if (branch['kpoint_mode'] == 'full_bz' or layout.get('identity_map') is True) and not zero_shifts:
        raise ExecutionError('full-BZ and identity maps require zero representative reciprocal shifts')
    restoration = indices('restoration_indices', full, full, unique=True)
    stars = mapping.get('star_sizes')
    frequencies = [0] * count
    for representative in to_rep:
        frequencies[representative] += 1
    if (not isinstance(stars, list) or any(type(size) is not int or size <= 0 for size in stars)
            or stars != frequencies or any(to_rep[index] != i for i, index in enumerate(representatives))):
        raise ExecutionError('native k-map representatives and star sizes are inconsistent')
    operations = mapping.get('permitted_operations')
    members = mapping.get('member_operations')
    if (not isinstance(operations, list) or not operations
            or any(type(value) is not int or value < 0 for value in operations)
            or len(set(operations)) != len(operations)
            or not isinstance(members, list) or len(members) != full
            or any(type(value) is not int or value not in operations for value in members)):
        raise ExecutionError('native k-map member operations are not permitted')
    if 0 not in operations:
        raise ExecutionError('native k-map permitted operations must include identity operation 0')
    if any(members[index] != 0 for index in representatives):
        raise ExecutionError('native k-map representative members must use identity operation 0')
    identity_routes = [0] * count
    for representative, operation in zip(to_rep, members):
        if operation == 0:
            identity_routes[representative] += 1
    if identity_routes != [1] * count:
        raise ExecutionError('native k-map requires exactly one identity route per representative')
    identity = (count == full and to_rep == list(range(full))
                and representatives == list(range(full)) and restoration == list(range(full))
                and stars == [1] * full and operations == [0] and members == [0] * full and zero_shifts)
    if layout.get('identity_map') is not identity or layout.get('reduction_active') is not (count < full):
        raise ExecutionError('native k reduction flags do not match the actual map')
    if not restored and count < full and branch_layout_id == state['snapshot']['layout_id']:
        raise ExecutionError('reduced propagation cannot reuse the full snapshot layout identity')
    validation = layout.get('import_validation')
    if not isinstance(validation, dict):
        raise ExecutionError('native import validation evidence is missing')
    residuals = ('dmk_relative', 'dmr_relative', 'weight_relative', 'overlap_relative', 'generator_relative')
    if restored:
        parent = branch['continuation']['parent_native_record']
        if (layout.get('origin') != 'native_wfc_restart' or branch_layout_id != source_layout
                or digest(mapping) != parent['native_map_sha256']
                or validation.get('checked') is not False
                or any(validation.get(key) is not None for key in residuals)):
            raise ExecutionError('native restart layout must identify its original branch map without claiming mother projection')
    elif branch['kpoint_mode'] == 'full_bz':
        if branch_layout_id != state['snapshot']['layout_id']:
            raise ExecutionError('full-BZ branch layout must equal its mother snapshot layout')
        if (not identity or validation.get('checked') is not False
                or len(operations) != 1 or members != [operations[0]] * full):
            raise ExecutionError('full-BZ import must identify its identity map and unchecked projection')
        if any(validation.get(key) is not None for key in residuals):
            raise ExecutionError('full-BZ import must not fabricate projection residuals')
    else:
        tolerance = validation.get('tolerance')
        if (validation.get('checked') is not True or type(tolerance) not in (float, int)
                or not math.isfinite(tolerance) or not 0 < tolerance <= 1e-8):
            raise ExecutionError('field-subgroup import requires native covariance checks at tolerance <= 1e-8')
        for key in residuals:
            value = validation.get(key)
            if type(value) not in (float, int) or not math.isfinite(value) or not 0 <= value <= tolerance:
                raise ExecutionError('native import validation failed: ' + key)
    input_mode = _truth(read_input(path.parent / 'INPUT')['td_kpoint_symmetry'])
    if input_mode != (branch['kpoint_mode'] == 'field_subgroup'):
        raise ExecutionError('native requested mode disagrees with the staged INPUT')
    return layout


def _windows_headroom():
    """Physical and commit headroom are distinct constraints on Windows/WSL."""
    if os.name == 'nt':
        import ctypes

        class MemoryStatus(ctypes.Structure):
            _fields_ = [('length', ctypes.c_ulong), ('load', ctypes.c_ulong)] + [
                (name, ctypes.c_ulonglong) for name in ('total_phys', 'avail_phys', 'total_commit',
                    'avail_commit', 'total_virtual', 'avail_virtual', 'avail_extended')]

        status = MemoryStatus()
        status.length = ctypes.sizeof(status)
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            raise ExecutionError('cannot inspect Windows physical/commit memory headroom')
        return {'available_physical_bytes': int(status.avail_phys),
                'available_commit_bytes': int(status.avail_commit)}
    # WSL guest MemAvailable alone can overstate usable host physical memory.
    command = ('$m=Get-CimInstance Win32_PerfRawData_PerfOS_Memory; '
               '@{available_physical_bytes=[long]$m.AvailableBytes; '
               'available_commit_bytes=([long]$m.CommitLimit-[long]$m.CommittedBytes)} '
               '| ConvertTo-Json -Compress')
    try:
        result = subprocess.run(['powershell.exe', '-NoProfile', '-NonInteractive', '-Command', command],
                                capture_output=True, text=True, check=True, timeout=15)
        values = json.loads(result.stdout)
        if any(type(values.get(key)) is not int or values[key] < 0 for key in
               ('available_physical_bytes', 'available_commit_bytes')):
            raise ValueError('invalid memory counters')
        return values
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        raise ExecutionError('cannot inspect Windows host memory from WSL; runtime admission refused') from error


def _cgroup_headroom():
    root = Path('/sys/fs/cgroup')
    paths = [root]
    try:
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            if line.startswith('0::'):
                current = root / line[3:].lstrip('/')
                if current.is_relative_to(root):
                    paths.extend([current, *[parent for parent in current.parents if parent.is_relative_to(root)]])
    except OSError:
        pass
    limits = []
    for directory in set(paths):
        try:
            maximum = (directory / 'memory.max').read_text().strip()
            if maximum != 'max':
                limits.append(max(0, int(maximum) - int((directory / 'memory.current').read_text())))
        except (OSError, ValueError):
            continue
    return min(limits) if limits else None


def _resource_snapshot():
    """Read actual free memory; this is admission evidence, not a hard OS limit."""
    gib = 1024**3
    constraints = {}
    reserves = {}
    if os.name == 'nt':
        host = _windows_headroom()
        for key, value in host.items():
            constraints['windows_' + key] = value
            reserves['windows_' + key] = 4 * gib
        shm = None
    else:
        try:
            meminfo = dict(line.split(':', 1) for line in Path('/proc/meminfo').read_text().splitlines())
            constraints['linux_available_bytes'] = int(meminfo['MemAvailable'].split()[0]) * 1024
            reserves['linux_available_bytes'] = 2 * gib
            stats = os.statvfs('/dev/shm')
            shm = stats.f_bavail * stats.f_frsize
            wsl = ('microsoft' in Path('/proc/sys/kernel/osrelease').read_text().lower()
                   or bool(os.environ.get('WSL_DISTRO_NAME')))
        except (OSError, KeyError, ValueError) as error:
            raise ExecutionError('cannot inspect Linux RAM or /dev/shm headroom') from error
        cgroup = _cgroup_headroom()
        if cgroup is not None:
            constraints['cgroup_available_bytes'] = cgroup
            reserves['cgroup_available_bytes'] = 256 * 1024**2
        if wsl:
            for key, value in _windows_headroom().items():
                constraints['windows_' + key] = value
                reserves['windows_' + key] = 4 * gib
    return {'captured_unix_seconds': time.time(), 'constraints': constraints, 'reserves': reserves,
            'available_memory_bytes': min(max(0, value - reserves[key]) for key, value in constraints.items()),
            'shm_free_bytes': shm, 'shm_reserve_bytes': 64 * 1024**2,
            'cpu_affinity_count': _cpu_affinity_count()}


def _cpu_affinity_count():
    if hasattr(os, 'sched_getaffinity'):
        return len(os.sched_getaffinity(0))
    if os.name == 'nt':
        import ctypes
        kernel = ctypes.WinDLL('kernel32', use_last_error=True)
        kernel.GetCurrentProcess.restype = ctypes.c_void_p
        kernel.GetProcessAffinityMask.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_size_t),
                                                  ctypes.POINTER(ctypes.c_size_t)]
        process, system = ctypes.c_size_t(), ctypes.c_size_t()
        if kernel.GetProcessAffinityMask(kernel.GetCurrentProcess(), ctypes.byref(process), ctypes.byref(system)):
            return bin(process.value).count('1')
    raise ExecutionError('cannot inspect the worker controller CPU affinity')


def _admit_resources(resources, *, stage, wire_bytes=None):
    snapshot = _resource_snapshot()
    snapshot['stage'] = stage
    wire = resources.mpi_ranks * resources.max_snapshot_bytes if wire_bytes is None else wire_bytes
    if stage == 'before_producer':
        needed = 4 * resources.effective_producer_mpi_ranks * resources.max_snapshot_bytes \
            + resources.branch_memory_bytes
        requested_cpus = (resources.effective_producer_mpi_ranks
                          * resources.effective_producer_omp_threads)
    elif stage == 'before_branch':
        # The branch allocation has already reserved the concurrent CPU slots.
        # At this point admission is for one additional startup; active worker
        # estimates are charged separately by _reserve_startup_memory().
        needed = 4 * wire + resources.branch_memory_bytes
        requested_cpus = resources.mpi_ranks * resources.omp_threads
    else:
        needed = 4 * wire + resources.branch_memory_bytes
        requested_cpus = resources.mpi_ranks * resources.omp_threads * resources.max_concurrent
    snapshot['required_available_memory_bytes'] = needed
    snapshot['required_cpu_affinity_count'] = requested_cpus
    snapshot['estimate_not_measured_peak'] = True
    reason = None
    affinity = snapshot.get('cpu_affinity_count')
    if type(affinity) is not int or affinity < requested_cpus:
        reason = 'runtime CPU affinity does not cover the requested worker phase (' + stage + ')'
    elif snapshot['available_memory_bytes'] < needed:
        reason = 'runtime memory headroom after system reserve is below the conservative worker estimate (' + stage + ')'
    free = snapshot['shm_free_bytes']
    shm_needed = wire if stage == 'before_producer' else 0
    if free is not None and free - snapshot['shm_reserve_bytes'] < shm_needed:
        reason = 'runtime /dev/shm headroom is insufficient for the source snapshot (' + stage + ')'
    snapshot['admitted'] = reason is None
    if reason is not None:
        temporary = 'runtime memory headroom' in reason and snapshot['available_memory_bytes'] > 0
        error = (ResourcePressure if temporary else ExecutionError)(reason)
        error.resource_snapshot = snapshot
        raise error
    return snapshot


def _save_bundle(tsv_path, metadata, *, berry_path, output_path):
    from .observations import bundle_from_native
    return bundle_from_native(tsv_path, metadata, berry_path=berry_path, output_path=output_path)


def _verify_worker_affinity(cwd, stem, cpus, resources, *, mpi_ranks=None, omp_threads=None):
    mpi_ranks = resources.mpi_ranks if mpi_ranks is None else mpi_ranks
    omp_threads = resources.omp_threads if omp_threads is None else omp_threads
    records = []
    for rank in range(mpi_ranks):
        record = _read_json(cwd / (stem + f'.rank{rank}.affinity.json'))
        expected = cpus[rank * omp_threads:(rank + 1) * omp_threads]
        if (record.get('rank') != rank or record.get('cpu_set') != expected
                or record.get('omp_threads') != omp_threads):
            raise ExecutionError('native rank affinity differs from the reserved MPI/OpenMP layout')
        records.append(record)
    return records


MEMORY_OBSERVATION_GRACE_SECONDS = 5.0


def _track_pending_memory(monitor, sample):
    """Keep unknown memory explicit across polls, never as measured zero RSS."""
    now = time.monotonic()
    previous = monitor.get('pending_processes', {})
    pending = {}
    for row in sample.get('pending_processes', []):
        key = str(row['pid']) + ':' + row['generation']
        entry = {**row, 'first_unknown_monotonic_seconds':
                 previous.get(key, {}).get('first_unknown_monotonic_seconds', now)}
        entry['unknown_seconds'] = now - entry['first_unknown_monotonic_seconds']
        pending[key] = entry
    monitor['pending_processes'] = pending
    monitor['measurement_complete'] = not pending
    monitor['observation_grace_seconds'] = MEMORY_OBSERVATION_GRACE_SECONDS
    if pending:
        monitor['pending_sample_count'] = monitor.get('pending_sample_count', 0) + 1
        monitor['last_pending_processes'] = list(pending.values())
    expired = [row for row in pending.values()
               if row['unknown_seconds'] >= MEMORY_OBSERVATION_GRACE_SECONDS]
    if expired:
        error = AllocationError('live response process memory remained unavailable after the lifecycle grace: '
                                + ', '.join(str(row['pid']) for row in expired))
        error.resource_snapshot = {'stage': 'worker_memory_observation',
                                   'observation_grace_seconds': MEMORY_OBSERVATION_GRACE_SECONDS,
                                   'pending_processes': expired, 'measurement_complete': False}
        raise error


def _monitor_workers(resources, allocation, state, wire_bytes, *, headroom=False):
    sample = sample_session_memory(allocation.record['sessions'], snapshot_bytes=wire_bytes)
    kernel = cgroup_memory(allocation)
    if kernel is not None:
        sample['cgroup'] = kernel
    monitor = state.setdefault('memory_monitor', {
        'sample_count': 0, 'sampled_peak_bytes': 0, 'samples': [], 'strict_peak_bound': False})
    monitor['sample_count'] += 1
    if sample['accounted_bytes'] >= monitor['sampled_peak_bytes']:
        monitor['sampled_peak_bytes'] = sample['accounted_bytes']
        monitor['peak_sample'] = sample
    monitor['samples'] = (monitor['samples'] + [sample])[-32:]
    if sample['accounted_bytes'] > resources.memory_budget_bytes:
        raise ExecutionError('measured worker memory exceeded the configured whole-run budget')
    if kernel is not None and int(kernel['events'].get('oom_kill', 0)):
        raise ExecutionError('worker memory cgroup reported an OOM kill')
    _track_pending_memory(monitor, sample)
    if headroom:
        snapshot = _resource_snapshot()
        monitor['last_system_headroom'] = snapshot
        if snapshot['available_memory_bytes'] <= 0:
            raise ExecutionError('runtime memory pressure consumed the reserved system headroom')


def _reserve_startup_memory(snapshot, active, resources, wire_bytes):
    """Charge still-unallocated worker estimates before another async launch."""
    per_worker = 4 * wire_bytes + resources.branch_memory_bytes
    inflight = 0
    for process, _, _ in active:
        sample = sample_session_memory([process.pid])
        if sample.get('pending_processes'):
            snapshot['admitted'] = False
            snapshot['memory_observation_pending'] = sample['pending_processes']
            error = ResourcePressure('worker memory observation is pending; no new worker may start')
            error.resource_snapshot = snapshot
            raise error
        measured = sample['process_bytes']
        inflight += max(0, per_worker - measured)
    snapshot['inflight_startup_bytes'] = inflight
    snapshot['required_available_memory_bytes'] += inflight
    if snapshot['available_memory_bytes'] < snapshot['required_available_memory_bytes']:
        snapshot['admitted'] = False
        error = ResourcePressure('runtime memory headroom must cover active workers still allocating native state')
        error.resource_snapshot = snapshot
        raise error
    return snapshot


def _collect_observations(root, manifest, branch, state, record, *, native_tsv=None, native_berry=None):
    """Normalize this exact worker protocol's outputs, preserving all native files."""
    cwd = root / branch['cwd']
    berry_path = None
    if 'epsilon' in manifest['plan']['targets']:
        suffix = read_input(cwd / 'INPUT')['suffix']
        candidate = Path(native_berry) if native_berry is not None else cwd / ('OUT.' + suffix) / 'berry_pol.log'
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
                             'layout': record['native_layout']['branch_layout_id'],
                             'physics': manifest['physics_id']},
                'conventions': {'fixed_ions': True, 'force': 'total_including_ionic_field'},
                'acceptance': {'evidence_kind': evidence, 'scientific_acceptance': 'unassessed'},
                'input_source_id': manifest['source_id'],
                'execution': {'requested_propagation_steps': branch['propagation_steps'],
                              'initial_endpoint_included': True,
                              'kpoint_mode': branch['kpoint_mode']},
                'native_layout': record['native_layout'],
                'native_protocol': WORKER_SCHEMA}
    if 'sampling' in branch:
        metadata['execution']['sampling'] = branch['sampling']
    if 'continuation' in branch:
        metadata['execution']['continuation'] = {
            'parent_prepared_id': manifest['continuation']['parent_prepared_id'],
            'resume_step': branch['continuation']['resume_step'],
            'parent_observation_bundle_sha256': branch['continuation']['parent_native_record']['observation_bundle_sha256'],
            'raw_segment_observations': record['native_segment_observations'],
            'raw_segment_observations_sha256': record['native_segment_observations_sha256'],
            'duplicate_boundary_policy': 'parent_canonical_with_native_rebuild_diagnostics',
            'boundary_diagnostics': record['continuation_boundary'],
            'native_rebuild': True, 'scf_repeated': False}
        metadata['execution']['native_counter_segments'] = record['native_counter_segments']
    if berry_path is not None:
        metadata['conventions']['polarization'] = 'cartesian_continuous_C_m2'
        record['native_berry'] = berry_path.relative_to(root).as_posix()
        record['native_berry_sha256'] = file_sha256(berry_path)
    bundle_path = cwd / 'observations.json'
    bundle = _save_bundle(native_tsv or cwd / 'observations.tsv', metadata,
                          berry_path=berry_path, output_path=bundle_path)
    endpoints = bundle.metadata['native_endpoints']['electronic_step']
    expected_last = branch['propagation_steps']
    if (len(endpoints) != expected_last + 1
            or any(type(step) is not int or step != index for index, step in enumerate(endpoints))):
        raise ExecutionError('native observations do not contain the complete requested propagation interval')
    if ('sampling' in branch and bundle.metadata['native_endpoints'].get('force_electronic_step')
            != branch['sampling']['electronic_steps']):
        raise ExecutionError('native force observations do not match the prepared sampling schedule')
    record['observation_bundle'] = bundle_path.relative_to(root).as_posix()
    record['observation_bundle_sha256'] = file_sha256(bundle_path)


def _persist_branch_result(root, state, record):
    """Write a branch receipt before updating the shared execution index."""
    identifier = record['id']
    if Path(identifier).name != identifier or identifier in ('.', '..'):
        raise ExecutionError('invalid branch receipt identifier')
    directory = root / 'control' / 'branch-results'
    directory.mkdir(exist_ok=True)
    _refresh_branch_summary(state)
    _json(directory / (identifier + '.json'), {
        'schema': 'abacus.rt-response.branch-result.v1',
        'run_id': state['run_id'], 'prepared_id': state['prepared_id'],
        'source_id': state['source_id'], 'branch': record})
    _json(root / 'control' / 'execution.json', state)


def _collect_branch(root, manifest, branch, state, record):
    """Validate a normal worker's complete outputs before committing success."""
    resources = Resources(**manifest['resources'])
    record['cpu_affinity'] = _verify_worker_affinity(
        root / branch['cwd'], branch['id'], record['allocated_cpus'], resources)
    output = root / branch['cwd'] / 'observations.tsv'
    if not output.is_file() or output.stat().st_size == 0:
        raise ExecutionError('branch returned without native observations')
    record['native_observations'] = output.relative_to(root).as_posix()
    record['native_observations_sha256'] = file_sha256(output)
    layout_path = output.with_name(output.name + '.layout.json')
    if not layout_path.is_file():
        raise ExecutionError('branch completed without native k-map evidence')
    record['native_layout'] = _verify_native_layout(layout_path, manifest, branch, state)
    record['native_layout_path'] = layout_path.relative_to(root).as_posix()
    record['native_layout_sha256'] = file_sha256(layout_path)
    record['native_map_sha256'] = digest(record['native_layout']['native_map'])
    corrected = output.with_name(output.name + '.native_corrected.tsv')
    if corrected.is_file():
        if corrected.stat().st_size == 0:
            raise ExecutionError('native corrected-force audit sidecar is empty')
        record['native_corrected_force_audit'] = corrected.relative_to(root).as_posix()
        record['native_corrected_force_audit_sha256'] = file_sha256(corrected)
    _collect_observations(root, manifest, branch, state, record)
    record['observations_validated'] = True
    _record_checkpoint(root, manifest, branch, state, record)


def _reap_branches(root, manifest, state, active, collector):
    def collect(branch, record):
        collector(root, manifest, branch, state, record)

    def persist(record):
        _persist_branch_result(root, state, record)

    return reap_finished(active, state=state, collect=collect, persist=persist)


def _start_branch(root, manifest, branch, state, active, allocation, command, env, owner, controls):
    """Register the launch attempt and process before attachment can fail."""
    resources = Resources(**manifest['resources'])
    request = root / 'control' / (branch['id'] + '.request')
    _worker_request(request, manifest, 'branch', branch)
    used = {record['cpu_slot'] for _, _, record in active}
    first = 0 if state['snapshot_detached'] else 1
    slot = next(index for index in range(first, first + resources.max_concurrent) if index not in used)
    branch_env = allocation.worker_environment(env, slot, resources.mpi_ranks, resources.omp_threads)
    record = {'id': branch['id'], 'cwd': branch['cwd'], 'pid': None,
              'cpu_slot': slot, 'allocated_cpus': allocation.cpu_sets[slot],
              'state': 'launching', 'timestep_fs': branch['timestep_fs'],
              'launch_monotonic_seconds': time.monotonic(),
              'timing_includes_launcher_and_poll_overhead': True,
              'kpoint_mode': branch['kpoint_mode'], 'propagation_steps': branch['propagation_steps']}
    if 'continuation' in branch:
        record['resume_step'] = branch['continuation']['resume_step']
    state['branches'].append(record)
    state['pending_branch_ids'].remove(branch['id'])
    try:
        with controls.registering_worker():
            process = _launch(command, manifest['launcher'], resources.mpi_ranks,
                              request, root / branch['cwd'], branch_env, owner=owner, role='branch')
            record['pid'] = process.pid
            record['state'] = 'running'
            active.append((process, branch, record))
            allocation.attach_session(process.pid)
    except BaseException as error:
        record['launch_error'] = str(error)
        if record['pid'] is None:
            record['state'] = 'failed_to_start'
        raise
    _json(root / 'control' / 'execution.json', state)


def _refresh_branch_summary(state):
    completed = [row for row in state['branches'] if row['state'] == 'completed']
    layouts = [row['native_layout'] for row in state['branches'] if 'native_layout' in row]
    state['completed_branch_ids'] = [row['id'] for row in completed]
    state['native_layouts_verified'] = len(layouts)
    active_count = sum(layout['reduction_active'] for layout in layouts)
    state['native_reduction_active_branch_count'] = active_count
    if layouts:
        state['native_k_reduction_status'] = ('observed_and_verified' if active_count
                                              else 'verified_without_k_reduction')


def _complete_batch(root, manifest, state):
    _refresh_branch_summary(state)
    completed = state['completed_branch_ids']
    if len(completed) != len(manifest['branches']):
        state['state'] = 'failed'
        return
    _analysis_manifest(root, manifest, state)
    state['state'] = 'completed_unassessed'


def _analysis_manifest(root, manifest, state):
    by_id = {row['id']: row for row in state['branches']}
    modes = list(dict.fromkeys(branch['kpoint_mode'] for branch in manifest['branches']))
    primary = 'field_subgroup' if 'field_subgroup' in modes else 'full_bz'
    state['analysis_manifests'] = {}
    for mode in modes:
        pairs = []
        branches = [branch for branch in manifest['branches'] if branch['kpoint_mode'] == mode]
        for family in dict.fromkeys(branch['family_id'] for branch in branches):
            members = sorted((b for b in branches if b['family_id'] == family), key=lambda b: b['timestep_fs'])
            if len(members) == 1 and 'execution_selection' in manifest:
                continue
            if len(members) != 2:
                raise ExecutionError('each response family must contain exactly two native time steps in one k mode')
            if by_id[members[0]['id']]['native_layout']['branch_layout_id'] != by_id[members[1]['id']]['native_layout']['branch_layout_id']:
                raise ExecutionError('time-step extrapolation cannot mix different native branch layouts')
            if by_id[members[0]['id']]['native_map_sha256'] != by_id[members[1]['id']]['native_map_sha256']:
                raise ExecutionError('time-step extrapolation cannot mix different native k maps')
            pairs.append({'fine': by_id[members[0]['id']]['observation_bundle'],
                          'coarse': by_id[members[1]['id']]['observation_bundle']})
        result = {'schema': 'abacus.rt-response.analysis.v1', 'pairs': pairs, 'baseline': 'initial',
                  'targets': list(manifest['plan']['targets']), 'kpoint_mode': mode,
                  'geometry': {'material_path': manifest['producer']['cwd'] + '/STRU',
                               'tolerance_A': manifest['plan'].get('geometry', {}).get('tolerance_A', 1e-6)}}
        if 'execution_selection' in manifest:
            paired_ids = {b['id'] for b in branches
                          if sum(other['family_id'] == b['family_id'] for other in branches) == 2}
            result['unpaired_observations'] = [by_id[b['id']]['observation_bundle']
                                               for b in branches if b['id'] not in paired_ids]
            result['execution_selection'] = manifest['execution_selection']
            result['analysis_state'] = 'pairs_available' if pairs else 'observations_only_no_timestep_extrapolation'
        path = root / ('analysis.json' if mode == primary else 'analysis-' + mode + '.json')
        _json(path, result)
        state['analysis_manifests'][mode] = path.relative_to(root).as_posix()
    state['analysis_manifest'] = state['analysis_manifests'][primary]


def _finish_owned_workers(root, manifest, state, owner, command, env, active, allocation):
    """Establish branch exit before allowing any native snapshot release."""
    branches_exited = True
    for process in owner.processes('branch'):
        try:
            _stop(process)
            require_group_exited(process)
        except OSError as error:
            branches_exited = False
            state['errors'].append('branch session cleanup failed: ' + str(error))
    for process, _, record in active:
        record['elapsed_seconds'] = time.monotonic() - record['launch_monotonic_seconds']
        if record['state'] in ('running', 'collecting', 'launching'):
            record['state'] = 'terminated' if branches_exited else 'termination_unconfirmed'
            record['exit_code'] = process.poll()
    producers = owner.processes('producer')
    if not branches_exited:
        # Kill the publisher without invoking its release protocol. POSIX SHM
        # names stay available for later cleanup once remaining users exit.
        for process in producers:
            try:
                stop_process_group(process, force=True)
            except OSError as error:
                state['errors'].append('publisher stop failed: ' + str(error))
        state['state'] = 'failed'
        state['cleanup'] = 'deferred_live_workers'
        state['errors'].append('snapshot release deferred because branch exit could not be verified')
        return
    released = not producers
    if producers:
        try:
            (root / 'control' / 'release').write_text('release\n', encoding='utf-8', newline='\n')
            released = True
        except OSError as error:
            state['errors'].append('cannot signal publisher release: ' + str(error))
            state['state'] = 'failed'
    producers_exited = True
    for process in producers:
        try:
            if not released or not wait_group_exit(process, 10):
                stop_process_group(process, force=not released)
                if state['state'] == 'completed_unassessed':
                    state['state'] = 'failed'
                    state['errors'].append('publisher session required forced termination after release')
            require_group_exited(process)
            state['producer_exit_code'] = process.poll()
            if process.returncode != 0 and state['state'] == 'completed_unassessed':
                state['state'] = 'failed'
                state['errors'].append('producer exited unsuccessfully after release')
        except OSError as error:
            producers_exited = False
            state['errors'].append('publisher session cleanup failed: ' + str(error))
    if not producers_exited:
        state['state'] = 'failed'
        state['cleanup'] = 'deferred_live_workers'
        return
    if not producers:
        state['cleanup'] = 'complete'
        state['cleanup_detail'] = 'no_worker_snapshot_created'
        return
    # Both branch and publisher sessions are now verified to have no live
    # members. The native idempotent cleanup entry may safely unlink rank names.
    state['cleanup'] = 'failed'
    try:
        resources = Resources(**manifest['resources'])
        # Failure may precede the CPU phase transition, so slot 0 can still
        # have the producer's width rather than the branch thread count.
        cleanup_env = env
        if allocation is not None:
            cleanup_threads = len(allocation.cpu_sets[0])
            cleanup_env = allocation.worker_environment(_environment(cleanup_threads), 0, 1, cleanup_threads)
        cleanup = _launch(command, (), manifest['resources']['mpi_ranks'],
                          root / 'control' / 'cleanup.request', root / 'producer', cleanup_env,
                          owner=owner, role='cleanup')
        if allocation is not None:
            allocation.attach_session(cleanup.pid)
        if not wait_group_exit(cleanup, 15):
            raise ProcessControlError('native snapshot cleanup session timed out')
        require_group_exited(cleanup)
        state['cleanup'] = 'complete' if cleanup.returncode == 0 else 'failed'
        if cleanup.returncode != 0:
            state['errors'].append(f'native snapshot cleanup failed (code {cleanup.returncode})')
    except (OSError, AllocationError) as error:
        state['errors'].append('native snapshot cleanup failed: ' + str(error))
    finally:
        for process in owner.processes('cleanup'):
            try:
                _stop(process)
                require_group_exited(process)
            except OSError as error:
                state['cleanup'] = 'failed'
                state['errors'].append('native cleanup session stop failed: ' + str(error))
    if state['cleanup'] != 'complete':
        state['state'] = 'failed'


def execute(prepared_path, *, backend=None, poll_seconds=0.05):
    return _execute(prepared_path, None, backend, poll_seconds)


def execute_selected(prepared_path, branch_ids, *, backend=None, poll_seconds=0.05):
    """Execute an explicit subset; retain unpaired data without inventing a fit."""
    if (not isinstance(branch_ids, (list, tuple)) or not branch_ids
            or any(not isinstance(value, str) for value in branch_ids)
            or len(set(branch_ids)) != len(branch_ids)):
        raise ExecutionError('branch selection requires distinct, nonempty branch IDs')
    return _execute(prepared_path, list(branch_ids), backend, poll_seconds)


def _execute(prepared_path, branch_ids, backend, poll_seconds):
    """Run one producer and isolated branch process groups in an existing allocation.

    Calling this operation starts scientific work when given a real backend;
    deployment/user authorization belongs to its caller, not a hidden fallback.
    """
    require_execution_platform()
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
    if branch_ids is not None:
        _launch_queue(manifest)  # Verify original scheduling before selecting.
        all_ids = [branch['id'] for branch in manifest['branches']]
        if not set(branch_ids).issubset(all_ids):
            raise ExecutionError('branch selection contains unknown branch IDs')
        manifest['execution_selection'] = {
            'prepared_branch_ids': all_ids,
            'selected_branch_ids': [key for key in all_ids if key in branch_ids],
            'omitted_branch_ids': [key for key in all_ids if key not in branch_ids],
            'scope': 'explicit_subset_not_complete_prepared_plan'}
        manifest['branches'] = [branch for branch in manifest['branches'] if branch['id'] in branch_ids]
        manifest['scheduling'] = _branch_schedule(manifest['branches'], manifest['plan'])
    resources = Resources(**manifest['resources'])
    resources.validate()
    for relative, expected_sha in manifest['staged_files'].items():
        target = (root / relative).resolve()
        if not target.is_relative_to(root) or file_sha256(target) != expected_sha:
            raise ExecutionError('staged physical input was changed: ' + relative)
    for record in manifest['source_identity']['assets']:
        if file_sha256(record['source']) != record['sha256']:
            raise ExecutionError('canonical physical input asset was changed: ' + record['source'])
    try:
        math_runtime = probe_python_math()
    except MathProbeError as error:
        raise ExecutionError(str(error)) from error
    if 'continuation' in manifest:
        from .continuation_execution import execute_continuation
        return execute_continuation(root, manifest, backend=backend, poll_seconds=poll_seconds,
                                    math_runtime=math_runtime)
    if manifest['snapshot_layout'] != 'full_bz' or manifest['producer']['kpoint_mode'] != 'full_bz':
        raise BackendNotSupported('native adapter requires one complete full-BZ source snapshot')
    if _truth(read_input(root / 'producer' / 'INPUT')['td_kpoint_symmetry']):
        raise ExecutionError('the producer must execute full-BZ SCF with td_kpoint_symmetry=0')
    if any(branch['kpoint_mode'] not in KPOINT_MODES for branch in manifest['branches']):
        raise BackendNotSupported('unsupported prepared branch layout mode')
    command = _command(backend if backend is not None else manifest.get('backend_command'))
    capability = probe_backend(command)
    detached_snapshot = capability.get('snapshot_detach') is True
    resources.validate(resident_producer=not detached_snapshot)
    # Historical prepared manifests remain immutable and retain their explicit
    # charge choice; the new default applies only to freshly prepared inputs.
    for cwd in [manifest['producer']['cwd'], *(branch['cwd'] for branch in manifest['branches'])]:
        mode = read_input(root / cwd / 'INPUT').get('chg_extrap', 'none')
        _require_charge_prediction_capability(capability, mode)
    _require_sampling_capability(capability, any('sampling' in branch for branch in manifest['branches']))
    _require_berry_sampling_capability(capability, [branch.get('sampling', {}) for branch in manifest['branches']])
    _require_checkpoint_capability(capability, manifest.get('checkpoint_final') is True)
    if manifest.get('capabilities') is not None and capability != manifest['capabilities']:
        raise BackendNotSupported('backend capabilities changed after preparation')
    binary_sha = file_sha256(command[0])
    if manifest.get('backend_binary_sha256') is not None and binary_sha != manifest['backend_binary_sha256']:
        raise BackendNotSupported('backend executable bytes changed after preparation')
    control = root / 'control'
    # Validate every scheduled branch's complete request before SCF, including
    # manually edited/rehashed manifests and the native request-size bound.
    for branch in manifest['branches']:
        _worker_request_text(control / (branch['id'] + '.request'), manifest, 'branch', branch)
        if manifest.get('checkpoint_final') is True:
            from .checkpoint import ensure_unused
            ensure_unused(root / branch['cwd'] / 'native-restart')
    pending = _launch_queue(manifest)
    for existing in ('ready.json', 'release', 'execution.json', 'execute.lock'):
        if (control / existing).exists():
            raise ExecutionError('execution directory was already used; prepare a new isolated run')
    lock = control / 'execute.lock'
    with lock.open('x', encoding='utf-8') as stream:
        stream.write(str(os.getpid()) + '\n')
    state = {'schema': 'abacus.rt-response.execution.v2', 'run_id': manifest['run_id'],
             'prepared_id': manifest['prepared_id'], 'source_id': manifest['source_id'],
             'snapshot_prefix': manifest['snapshot_prefix'], 'capabilities': capability,
             'backend_command': command, 'binary_sha256': binary_sha,
             'snapshot_layout': 'full_bz', 'kpoint_mode': manifest['kpoint_mode'],
             'native_k_reduction_status': 'not_observed',
             'memory_estimate': {**manifest['memory_estimate'],
                                 'configured_peak_bytes': resources.estimated_peak_bytes(
                                     resident_producer=not detached_snapshot)}, 'resource_checks': [],
             'state': 'starting', 'branches': [], 'cleanup': 'pending',
             'pending_branch_ids': [branch['id'] for branch in pending],
             'producer_allocation': {'released': True, 'not_allocated': True},
             'allocation': {'released': True, 'not_allocated': True},
             'scientific_acceptance': 'unassessed', 'errors': []}
    state['python_math_runtime'] = math_runtime
    if 'execution_selection' in manifest:
        state['execution_selection'] = manifest['execution_selection']
    state['snapshot_detached'] = detached_snapshot
    result_path = control / 'execution.json'
    producer = None
    active = []
    controls = ControllerSignals()
    owner = ProcessOwner(controls)
    allocation = None
    wire_bytes = 0
    last_monitor = last_headroom = last_save = next_admission = 0.0
    started = time.monotonic()
    deadline = started + manifest['timeout_seconds']
    env = _environment(resources.omp_threads)
    producer_env_base = _environment(resources.effective_producer_omp_threads)
    producer_request = control / 'producer.request'
    # An unbound preparation learns its lifecycle capability only now. Keep
    # prepared.json immutable while binding all worker controls to this probe.
    worker_manifest = {**manifest, 'capabilities': capability}
    cleanup_request = control / 'cleanup.request'
    try:
        controls.install()
        _json(result_path, state)
        _worker_request(producer_request, worker_manifest, 'producer')
        _worker_request(cleanup_request, manifest, 'cleanup')
        admitted = _admit_resources(resources, stage='before_producer')
        if not detached_snapshot:
            required_cpus = resources.mpi_ranks * resources.omp_threads * (resources.max_concurrent + 1)
            if admitted['cpu_affinity_count'] < required_cpus:
                admitted['required_cpu_affinity_count'] = required_cpus
                admitted['admitted'] = False
                error = ExecutionError('runtime CPU affinity does not cover the old backend resident producer')
                error.resource_snapshot = admitted
                raise error
        state['resource_checks'].append(admitted)
        # Defer termination until both the returned allocation and its receipt
        # have owners. Registry/cgroup creation can finish before acquire returns.
        with controls.registering_worker():
            allocation = CpuReservation.acquire(
                worker_cpus=resources.effective_producer_mpi_ranks * resources.effective_producer_omp_threads,
                resident_groups=1 if detached_snapshot else resources.max_concurrent + 1,
                cpu_budget=resources.cpu_budget,
                memory_budget_bytes=resources.memory_budget_bytes,
                available_memory_bytes=admitted['available_memory_bytes'])
            state['allocation'] = {'id': allocation.record['id'],
                                   'cpu_sets': allocation.cpu_sets,
                                   'memory_enforcement': allocation.memory_enforcement, 'released': False,
                                   'registry_scope': 'response_controllers_on_this_host'}
            state['producer_allocation'] = {'id': allocation.record['id'],
                                            'cpu_sets': [allocation.cpu_sets[0]], 'released': False}
        producer_env = allocation.worker_environment(
            producer_env_base, 0, resources.effective_producer_mpi_ranks,
            resources.effective_producer_omp_threads)
        producer = _launch(command, manifest['launcher'], resources.effective_producer_mpi_ranks,
                           producer_request, root / 'producer', producer_env, owner=owner, role='producer')
        allocation.attach_session(producer.pid)
        ready_path = control / 'ready.json'
        while not ready_path.exists():
            if producer.poll() is not None:
                raise ExecutionError(f'producer exited before snapshot readiness (code {producer.returncode})')
            if time.monotonic() >= deadline:
                raise ExecutionError('producer readiness timeout')
            now = time.monotonic()
            if now - last_monitor >= 0.25:
                _monitor_workers(resources, allocation, state, wire_bytes,
                                 headroom=now - last_headroom >= 2)
                last_monitor = now
                if now - last_headroom >= 2:
                    last_headroom = now
            time.sleep(poll_seconds)
        state['snapshot'] = _verify_ready(ready_path, manifest)
        if state['snapshot'].get('backend_id') != capability['backend_id']:
            raise ExecutionError('producer backend identity differs from the queried executable')
        wire_bytes = state['snapshot']['snapshot_bytes_total']
        state['producer_cpu_affinity'] = _verify_worker_affinity(
            root / 'producer', producer_request.stem, allocation.cpu_sets[0], resources,
            mpi_ranks=resources.effective_producer_mpi_ranks,
            omp_threads=resources.effective_producer_omp_threads)
        if detached_snapshot:
            # POSIX SHM remains named and readable after producer exit until the
            # explicit cleanup worker unlinks it. Release transient resources
            # before branches start.
            if not wait_group_exit(producer, 15):
                raise ExecutionError('detached producer did not exit after snapshot publication')
            require_group_exited(producer)
            state['producer_exit_code'] = producer.returncode
            if producer.returncode != 0:
                raise ExecutionError('detached producer exited unsuccessfully after snapshot publication')
            with controls.registering_worker():
                allocation.reconfigure_cpus(worker_cpus=resources.mpi_ranks * resources.omp_threads,
                                            resident_groups=resources.max_concurrent,
                                            cpu_budget=resources.cpu_budget)
                state['allocation']['cpu_sets'] = allocation.cpu_sets
            state['producer_allocation']['released'] = True
            state['producer_allocation']['memory_lease_retained_for_snapshot'] = True
        try:
            branch_admitted = _admit_resources(resources, stage='snapshot_ready', wire_bytes=wire_bytes)
            state['resource_checks'].append(branch_admitted)
        except ResourcePressure as error:
            branch_admitted = error.resource_snapshot
            state['resource_checks'].append(branch_admitted)
        state['state'] = 'propagating'
        _json(result_path, state)
        while pending or active:
            finished = _reap_branches(root, manifest, state, active, _collect_branch)
            if finished:
                next_admission = 0.0
            if not pending and not active:
                break
            if detached_snapshot and producer.poll() is None:
                raise ExecutionError('detached producer remained alive while branches were running')
            if not detached_snapshot and producer.poll() is not None:
                raise ExecutionError('resident producer exited before branch completion')
            if time.monotonic() >= deadline:
                raise ExecutionError('whole response batch deadline exceeded (includes resource waits and all directions)')
            now = time.monotonic()
            if now - last_monitor >= 0.25:
                _monitor_workers(resources, allocation, state, wire_bytes, headroom=now - last_headroom >= 2)
                last_monitor = now
                if now - last_headroom >= 2:
                    last_headroom = now
            while (pending and len(active) < resources.max_concurrent
                   and time.monotonic() >= next_admission
                   and not state.get('memory_monitor', {}).get('pending_processes')):
                try:
                    admitted = _admit_resources(resources, stage='before_branch', wire_bytes=wire_bytes)
                    admitted = _reserve_startup_memory(admitted, active, resources, wire_bytes)
                except ResourcePressure as error:
                    if state['state'] != 'waiting_resources':
                        state['resource_checks'].append(error.resource_snapshot)
                    state['state'] = 'waiting_resources'
                    state['resource_wait_count'] = state.get('resource_wait_count', 0) + 1
                    state['last_resource_wait'] = error.resource_snapshot
                    next_admission = time.monotonic() + 1.0
                    break
                state['resource_checks'].append(admitted)
                state['state'] = 'propagating'
                branch = pending.pop(0)
                _start_branch(root, manifest, branch, state, active, allocation, command, env, owner, controls)
            if finished:
                next_admission = 0.0
            if finished or time.monotonic() - last_save >= 1:
                _json(result_path, state)
                last_save = time.monotonic()
            if pending or active:
                time.sleep(poll_seconds)
        _complete_batch(root, manifest, state)
    except BaseException as error:
        state['state'] = 'interrupted' if isinstance(error, KeyboardInterrupt) else 'failed'
        state['errors'].append(str(error))
        if hasattr(error, 'resource_snapshot'):
            state['resource_checks'].append(error.resource_snapshot)
    finally:
        controls.begin_cleanup()
        try:
            try:
                _reap_branches(root, manifest, state, active, _collect_branch)
            except Exception as error:
                state['state'] = 'failed'
                state['errors'].append('final branch collection failed: ' + str(error))
            _finish_owned_workers(root, manifest, state, owner, command, env, active, allocation)
        finally:
            try:
                if allocation is not None:
                    try:
                        if any(group_members(process.pid) for process in owner.processes()):
                            raise AllocationError('owned sessions remain alive; retaining the resource reservation')
                        state['memory_cgroup_final'] = cgroup_memory(allocation)
                        allocation.release()
                        state['allocation']['released'] = True
                        state['producer_allocation']['released'] = True
                    except (OSError, AllocationError) as error:
                        state['state'] = 'failed'
                        state['errors'].append(str(error))
            finally:
                controls.restore()
        if controls.received:
            state['controller_signals'] = list(controls.received)
        state['not_started_branch_ids'] = list(state['pending_branch_ids'])
        state['owned_sessions'] = owner.records()
        state['elapsed_seconds'] = time.monotonic() - started
        for record in state['branches']:
            _persist_branch_result(root, state, record)
        _json(result_path, state)
    return state
