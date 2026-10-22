"""Process-only mocks exercise coordination; no electronic calculation is run."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import textwrap
import time

import pytest

from rt_response_solver.execution import (
    BackendNotSupported, ExecutionError, Resources, _branch_schedule, execute, explain, prepare, probe_backend, read_input,
)
from rt_response_solver.material import digest, read_material

pytestmark = pytest.mark.skipif(not sys.platform.startswith('linux'),
                                reason='native execution lifecycle requires Linux/WSL')


@pytest.fixture
def prepared_case(tmp_path, monkeypatch):
    monkeypatch.setenv('RT_RESPONSE_RESOURCE_REGISTRY', str(tmp_path / 'controller-resources'))
    monkeypatch.setattr('rt_response_solver.runtime_resources._memory_cgroup',
                        lambda token, budget: (None, 'synthetic_resource_fixture'))
    # This fixture declares KiB-sized fictional solver limits to test queue
    # logic. Actual worker/PSS enforcement has separate real-process tests.
    monkeypatch.setattr('rt_response_solver.execution.sample_session_memory',
                        lambda sessions, snapshot_bytes=0: {
                            'captured_unix_seconds': 0, 'process_bytes': 0,
                            'source_snapshot_bytes': snapshot_bytes, 'accounted_bytes': snapshot_bytes,
                            'method': 'synthetic_resource_fixture', 'processes': {}, 'strict_peak_bound': False})
    monkeypatch.setattr('rt_response_solver.execution._resource_snapshot', lambda: {
        'available_memory_bytes': 10**15, 'shm_free_bytes': 10**15,
        'shm_reserve_bytes': 64 * 1024**2, 'constraints': {'synthetic_available': 10**15},
        'reserves': {}, 'synthetic_resource_fixture': True, 'cpu_affinity_count': 3})

    def coordination_bundle(tsv_path, metadata, *, berry_path, output_path):
        # Numerical parsing belongs to the separately tested native observation
        # adapter. These tests only check lifecycle and exact identity handoff.
        assert metadata['identity']['branch']['parent_snapshot_id'] == metadata['identity']['snapshot']
        assert metadata['identity']['physics'] != metadata['input_source_id']
        assert metadata['identity']['source']['commit'] == 'synthetic-no-source-commit'
        assert metadata['identity']['material']['atom_labels'] == ['Si1']
        assert metadata['acceptance']['evidence_kind'] == 'synthetic'
        assert metadata['conventions']['force'] == 'total_including_ionic_field'
        layout = metadata['native_layout']
        assert metadata['identity']['layout'] == layout['branch_layout_id']
        assert layout['common_layout_verified'] is True
        output_path.write_text(json.dumps({'mock_coordination_metadata': metadata}), encoding='utf-8')
        from types import SimpleNamespace
        return SimpleNamespace(metadata={'native_endpoints': {
            'electronic_step': list(range(metadata['execution']['requested_propagation_steps'] + 1))}})

    monkeypatch.setattr('rt_response_solver.execution._save_bundle', coordination_bundle)
    template = tmp_path / 'template'
    template.mkdir()
    (template / 'Si.upf').write_text('mock pseudo bytes, not scientific input\n')
    (template / 'Si.orb').write_text('mock orbital bytes, not scientific input\n')
    (template / 'STRU').write_text(textwrap.dedent('''\
        ATOMIC_SPECIES
        Si 28 Si.upf
        NUMERICAL_ORBITAL
        Si.orb
        LATTICE_CONSTANT
        1.0
        LATTICE_VECTORS
        5 0 0
        0 5 0
        0 0 5
        ATOMIC_POSITIONS
        Direct
        Si
        0
        1
        0 0 0 0 0 0
        '''), encoding='utf-8')
    (template / 'KPT').write_text('K_POINTS\n0\nGamma\n2 2 2 0 0 0\n')
    (template / 'INPUT').write_text(textwrap.dedent('''\
        INPUT_PARAMETERS
        calculation md
        esolver_type tddft
        basis_type lcao
        ks_solver lapack
        nspin 1
        dft_functional pbesol
        symmetry 1
        chg_extrap none
        td_stype 2
        td_fixed_sewing_frame 1
        td_kpoint_symmetry 0
        td_propagator 3
        td_orthonormalize 1
        scf_thr 1e-10
        td_scf_thr 1e-9 # must remain unchanged
        ecutwfc 100 # must remain unchanged
        td_ttype 5
        td_erf_rate 0.8
        td_erf_t0 3.25
        td_erf_amp 1e-5
        td_dt 0.05
        md_nstep 10
        '''), encoding='utf-8')
    material = read_material(template / 'STRU')
    planned = {'schema': 'abacus.rt-response.plan.v1',
               'material_fingerprint': material.fingerprint,
               'source': material.source,
               'grid': {'mesh': [2, 2, 2], 'offset': [0.0, 0.0, 0.0], 'type': 'Gamma'},
               'targets': ['bec'], 'duration_fs': 0.2, 'timesteps_fs': [0.05, 0.10],
               'field_amplitude_V_A': 1e-5, 'selection_policy': 'fewest trajectories',
               'chosen': {'fields': ['yz']},
               'direction_candidates': [{'name': 'yz', 'unit_cartesian_direction': [0, 0.6, 0.8],
                                         'k_grid': {'compatible': True, 'time_reversal': False,
                                                    'full_spin_free': 8, 'representatives_spin_free': 4}}],
               'snapshot_contract': {'first_layout': 'same_full_bz'}}
    planned['plan_id'] = digest(planned)
    plan_path = tmp_path / 'plan.json'
    plan_path.write_text(json.dumps(planned), encoding='utf-8')
    # All payloads below are tiny text records. The worker is deliberately fake
    # and states this in its capability output and observation contents.
    script = tmp_path / 'mock_worker.py'
    script.write_text(textwrap.dedent('''\
        import json
        import math
        import os
        import pathlib
        import sys
        import time
        mode = sys.argv[1]
        if sys.argv[2] == '--rt-response-capabilities':
            capability = {'schema': 'abacus.rt-response.capabilities.v1' if mode == 'legacy-capability' else 'abacus.rt-response.capabilities.v2',
                'native_memory': mode != 'unsupported',
                'worker_protocol': 'abacus.rt-response.worker.v2',
                'transport': 'posix_shm', 'snapshot_layout': 'full_bz',
                'branch_layout_modes': ['full_bz', 'field_subgroup'],
                'projection': 'full_to_representatives_same_mpi_ao_fft_bands',
                'kpoint_equivalence': 'modulo_integer_reciprocal',
                'native_k_evidence_schema': 'abacus.rt-response.native-layout.v2',
                'backend_id': 'mock-process-only-not-ABACUS', 'cleanup': True,
                'snapshot_detach': mode != 'resident-backend',
                'charge_extrapolation_modes': ['none', 'first-order'],
                'source_commit': 'synthetic-no-source-commit',
                'evidence_kind': 'synthetic'}
            if mode == 'missing-kpoint-equivalence':
                del capability['kpoint_equivalence']
            if mode == 'wrong-kpoint-equivalence':
                capability['kpoint_equivalence'] = 'same_direct_coordinates'
            if mode == 'old-charge-backend':
                del capability['charge_extrapolation_modes']
            print(json.dumps(capability))
            raise SystemExit(0)
        request = dict(line.split('=', 1) for line in pathlib.Path(sys.argv[3]).read_text().splitlines())
        assert request['schema'] == 'abacus.rt-response.worker.v2'
        assert len(request) == 13 + int('detach_snapshot' in request)
        role = request['role']
        ready = pathlib.Path(request['ready_path'])
        release = pathlib.Path(request['release_path'])
        (ready.parent / (request['branch_id'] + '.started')).write_text(str(time.time()))
        (ready.parent / (request['branch_id'] + '.pid')).write_text(str(os.getpid()))
        if role == 'cleanup':
            (ready.parent / 'cleanup.confirmed').write_text('mock cleanup only')
        elif role == 'producer':
            if mode == 'producer-fail':
                raise SystemExit(7)
            assert request['kpoint_mode'] == 'full_bz'
            content = {'schema': 'abacus.rt-response.ready.v2', 'status': 'ready',
                'snapshot_prefix': request['snapshot_prefix'], 'source_id': request['source_id'],
                'mpi_ranks': int(request['mpi_ranks']), 'snapshot_bytes_total': 1,
                'backend_id': 'mock-process-only-not-ABACUS',
                'layout_id': 'mock-source-full-layout',
                'full_k_count_spin_free': 8, 'representative_k_count_spin_free': 8}
            if mode == 'wrong-identity':
                content['source_id'] = 'not-the-source'
            if mode == 'wrong-backend':
                content['backend_id'] = 'not-the-queried-backend'
            if mode == 'bad-size':
                content['snapshot_bytes_total'] = 999
            if mode == 'producer-reduced':
                content['representative_k_count_spin_free'] = 4
            tmp = ready.with_suffix('.tmp')
            tmp.write_text(json.dumps(content))
            tmp.replace(ready)
            if mode == 'producer-crash':
                time.sleep(0.05)
                raise SystemExit(8)
            while request.get('detach_snapshot') != '1' and not release.exists():
                time.sleep(0.01)
        else:
            if mode == 'branch-fail':
                raise SystemExit(9)
            if mode == 'hang-branch':
                time.sleep(30)
            time.sleep(0.15)
            reduced = request['kpoint_mode'] == 'field_subgroup' and mode not in (
                'identity-subgroup', 'fixed-point-subgroup', 'shift-only-subgroup', 'identity-subgroup-nonzero-g')
            count = 4 if reduced else 8
            source_layout = 'mock-source-full-layout'
            target_layout = 'mock-branch-reduced-layout' if reduced else source_layout
            layout = {'schema': 'abacus.rt-response.native-layout.v2',
                'source_id': request['source_id'], 'snapshot_prefix': request['snapshot_prefix'],
                'branch_id': request['branch_id'], 'backend_id': 'mock-process-only-not-ABACUS',
                'snapshot_layout_id': source_layout, 'branch_layout_id': target_layout,
                'common_layout_verified': True, 'requested_mode': request['kpoint_mode'],
                'effective_mode': request['kpoint_mode'], 'full_k_count_spin_free': 8,
                'representative_k_count_spin_free': count, 'identity_map': not reduced,
                'time_reversal': False, 'reduction_active': reduced,
                'native_map': {'full_to_representative': [i // 2 for i in range(8)] if reduced else list(range(8)),
                    'representative_full_indices': [0, 2, 4, 6] if reduced else list(range(8)),
                    'representative_reciprocal_shifts': [[0, 0, 0] for _ in range(count)],
                    'reciprocal_shift_convention': 'target_k_equals_source_k_plus_G',
                    'star_sizes': [2]*4 if reduced else [1]*8,
                    'member_operations': [0, 1]*4 if reduced else [0]*8,
                    'restoration_indices': list(range(8)), 'permitted_operations': [0, 1] if reduced else [0]},
                'import_validation': {'checked': request['kpoint_mode'] == 'field_subgroup'}}
            if request['kpoint_mode'] == 'field_subgroup':
                layout['import_validation'].update({'tolerance': 1e-8, 'dmk_relative': 1e-12,
                    'dmr_relative': 1e-12, 'weight_relative': 0., 'overlap_relative': 1e-12,
                    'generator_relative': 1e-12})
            if ('nonzero-g' in mode or mode == 'shift-only-subgroup') and request['kpoint_mode'] == 'field_subgroup':
                layout['native_map']['representative_reciprocal_shifts'][0] = [-1, 0, 1]
            if mode == 'shift-only-subgroup':
                layout['branch_layout_id'] = 'mock-full-count-shifted-layout'
                layout['identity_map'] = False
            if mode == 'shift-missing':
                del layout['native_map']['representative_reciprocal_shifts']
            if mode == 'shift-count':
                layout['native_map']['representative_reciprocal_shifts'].pop()
            if mode == 'shift-shape':
                layout['native_map']['representative_reciprocal_shifts'][0] = [0, 0]
            if mode == 'shift-not-array':
                layout['native_map']['representative_reciprocal_shifts'] = {'0': [0, 0, 0]}
            if mode == 'shift-int64-limits':
                layout['native_map']['representative_reciprocal_shifts'][0] = [-(2**63), 0, 2**63-1]
            for kind, value in [('fractional', .5), ('integral-float', 1.), ('bool', True),
                                ('string', '1'), ('overflow', 2**63), ('underflow', -(2**63)-1)]:
                if mode == 'shift-' + kind:
                    layout['native_map']['representative_reciprocal_shifts'][0][0] = value
            if mode == 'shift-full-nonzero':
                layout['native_map']['representative_reciprocal_shifts'][0][0] = 1
            if mode == 'shift-convention-missing':
                del layout['native_map']['reciprocal_shift_convention']
            if mode == 'shift-convention-reversed':
                layout['native_map']['reciprocal_shift_convention'] = 'source_k_equals_target_k_plus_G'
            if mode == 'shift-timestep-mismatch' and request['kpoint_mode'] == 'field_subgroup':
                layout['native_map']['representative_reciprocal_shifts'][0][0] = int(request['branch_id'][-2:])
            if mode == 'fixed-point-subgroup':
                # Nontrivial operations can fix every sampled k. Native
                # identity_map names its stricter identity-bypass contract.
                layout['native_map']['permitted_operations'] = [0, 1]
                layout['identity_map'] = False
            if mode == 'layout-wrong-source':
                layout['source_id'] = 'other-source'
            if mode == 'layout-wrong-full-layout' and request['kpoint_mode'] == 'full_bz':
                layout['branch_layout_id'] = 'unknown-full-reference-layout'
            if mode == 'layout-wrong-mode':
                layout['effective_mode'] = 'full_bz'
            if mode == 'layout-wrong-common':
                layout['common_layout_verified'] = False
            if mode == 'layout-wrong-map':
                layout['native_map']['full_to_representative'][0] = 99
            if mode == 'layout-wrong-star':
                layout['native_map']['star_sizes'][0] = 1
            if mode == 'layout-wrong-restoration':
                layout['native_map']['restoration_indices'][-1] = 0
            if mode == 'layout-wrong-operation':
                layout['native_map']['member_operations'][0] = 99
            if mode == 'layout-missing-identity-operation':
                layout['native_map']['permitted_operations'] = [1]
                layout['native_map']['member_operations'] = [1]*8
            if mode == 'layout-wrong-representative-operation':
                layout['native_map']['member_operations'][0] = 1
            if mode == 'layout-duplicate-identity-route':
                layout['native_map']['member_operations'][1] = 0
            if mode == 'layout-wrong-flags':
                layout['reduction_active'] = False
            if mode == 'layout-validation-unchecked':
                layout['import_validation']['checked'] = False
            if mode == 'layout-validation-failed':
                layout['import_validation']['dmk_relative'] = 1e-6
            if mode == 'layout-validation-nan':
                layout['import_validation']['overlap_relative'] = float('nan')
            if mode == 'layout-wrong-prediction':
                layout['representative_k_count_spin_free'] = 3
            if mode == 'layout-timestep-mismatch':
                layout['branch_layout_id'] += request['branch_id'][-3:]
            if mode != 'missing-layout':
                pathlib.Path(request['output_path'] + '.layout.json').write_text(json.dumps(layout))
            if mode in ('native-fixture', 'native-fixture-nonzero-g'):
                # Analytic observations for integration testing. This is not an
                # ABACUS propagation or a native ground-state reuse test.
                values = {}
                for raw in pathlib.Path('INPUT').read_text().splitlines():
                    row = raw.split('#', 1)[0].split(None, 1)
                    if len(row) == 2:
                        values[row[0]] = row[1]
                h = float(values['td_dt'])
                rate = float(values['td_erf_rate'].split()[0])
                t0 = float(values['td_erf_t0'].split()[0])
                amps = [0., 0., 0.]
                for axis, amplitude in zip(values['td_vext_dire'].split(), values['td_erf_amp'].split()):
                    amps[int(axis) - 1] += float(amplitude)
                header = ['electronic_step', 'time_fs', 'Ex_V_A', 'Ey_V_A', 'Ez_V_A',
                          'Ax_ha', 'Ay_ha', 'Az_ha', 'energy_Ry', 'accepted_source_version',
                          'Fx_0_eV_A', 'Fy_0_eV_A', 'Fz_0_eV_A']
                rows = ['\\t'.join(header)]
                berry = []
                initial = math.erfc(rate * t0) / 2
                for step in range(int(request['propagation_steps']) + 1):
                    t = step * h
                    shape = (math.erfc(rate * (t0 - t)) / 2 - initial) / (1 - initial)
                    field = [value * shape for value in amps]
                    force = [(2.5 + h*h * .3) * value for value in field]
                    row = [str(step), format(t, '.17e')]
                    row += [format(value, '.17e') for value in field + [0., 0., 0., -1.]]
                    row += [str(step + 1)] + [format(value, '.17e') for value in force]
                    rows.append('\\t'.join(row))
                    if values['berry_phase'] == '1':
                        berry.append(f'RT_BERRY_SAMPLE electronic_step={step} time_fs={t:.17e} gdir=0 link_order=2')
                        for axis in range(1, 4):
                            berry.append(f'The calculated polarization direction is in R{axis} direction')
                            berry.append('P = 0 (mod 1) (1, 0, 0) C/m^2')
                        polar = [base + 8.8541878128e-2 * (3.7 + h*h * .2) * value
                                 for base, value in zip([.01, .02, .03], field)]
                        berry.append('P_xyz = ' + ' '.join(format(value, '.17e') for value in polar) + ' C/m^2')
                pathlib.Path(request['output_path']).write_text('\\n'.join(rows) + '\\n')
                audit = pathlib.Path(request['output_path'] + '.native_corrected.tsv')
                audit.write_text('\\n'.join(rows) + '\\n')
                if berry:
                    directory = pathlib.Path('OUT.' + values['suffix'])
                    directory.mkdir()
                    (directory / 'berry_pol.log').write_text('\\n'.join(berry) + '\\n')
            elif mode != 'missing-output':
                pathlib.Path(request['output_path']).write_text('MOCK PROCESS COORDINATION ONLY\\n')
        (ready.parent / (request['branch_id'] + '.finished')).write_text(str(time.time()))
        '''), encoding='utf-8')
    resources = Resources(cpu_budget=3, max_concurrent=2, memory_budget_bytes=1024,
                          max_snapshot_bytes=16, branch_memory_bytes=128)

    def create(mode='success', output_name='run', backend_bound=True, kpoint_mode='field_subgroup',
               chg_extrap='first-order', resources_override=None, launcher=()):
        command = [sys.executable, str(script), mode]
        result = prepare(plan_path, template, tmp_path / output_name, resources=resources_override or resources,
                         backend=command if backend_bound else None, launcher=launcher, timeout_seconds=5,
                         kpoint_mode=kpoint_mode, chg_extrap=chg_extrap)
        return tmp_path / output_name, result, command

    return template, create


def test_signed_single_clock_sweep_uses_one_producer_and_no_extrapolation(prepared_case):
    from rt_response_solver.sweep import plan_sweep
    template, create = prepared_case
    vectors = [('m05', [0, 0, -.05]), ('p05', [0, 0, .05]),
               ('m10', [0, 0, -.1]), ('p10', [0, 0, .1]),
               ('m20', [0, 0, -.2]), ('p20', [0, 0, .2])]
    plan = plan_sweep(read_material(template / 'STRU'),
                      {'mesh': [2, 2, 2], 'offset': [0., 0., 0.], 'type': 'Gamma'},
                      vectors, timestep_fs=.01, duration_fs=.2)
    (template.parent / 'plan.json').write_text(json.dumps(plan), encoding='utf-8')
    root, manifest, command = create(mode='native-fixture', kpoint_mode='full_bz')
    assert len(manifest['branches']) == 6
    assert manifest['timestep_contract']['time_extrapolation'] is False
    assert manifest['physics_identity']['trajectory_sweep'] == plan['trajectory_sweep']
    for branch, (name, field) in zip(manifest['branches'], vectors):
        assert branch['sweep_case'] == name
        assert branch['field_profile']['amplitude_V_A'] == field
        values = read_input(root / branch['cwd'] / 'INPUT')
        assert float(values['td_erf_amp']) == field[2]
        assert float(values['td_dt']) == .01
        assert int(values['md_nstep']) == 21
    result = execute(root)
    assert result['state'] == 'completed_unassessed', result.get('errors')
    assert len(list((root / 'control').glob('producer.started'))) == 1
    analysis = json.loads((root / 'sweep-analysis.json').read_text())
    assert analysis['time_extrapolation'] is False
    assert len(analysis['cases']) == 6


def test_prepare_preserves_physics_and_continuous_profile(prepared_case):
    template, create = prepared_case
    original = (template / 'INPUT').read_bytes()
    root, manifest, _ = create(backend_bound=False)
    assert (template / 'INPUT').read_bytes() == original
    assert manifest['snapshot_layout'] == 'full_bz'
    assert manifest['kpoint_mode'] == 'field_subgroup'
    assert read_input(root / 'producer' / 'INPUT')['td_kpoint_symmetry'] == '0'
    assert read_input(root / 'producer' / 'INPUT')['chg_extrap'] == 'first-order'
    assert manifest['source_identity']['physical_parameters']['chg_extrap'] == 'none'
    assert manifest['physics_identity']['input']['chg_extrap'] == 'first-order'
    assert not (root / 'resources').exists()
    assert manifest['runtime']['processes_started'] == 0
    for branch in manifest['branches']:
        values = read_input(root / branch['cwd'] / 'INPUT')
        assert values['chg_extrap'] == 'first-order'
        assert values['td_kpoint_symmetry'] == '1'
        assert values['td_tstart'] == '1'
        assert values['td_tend'] == '4'
        assert values['td_erf_rate'] == '0.80000000000000004 0.80000000000000004'
        assert values['td_erf_t0'] == '3.25 3.25'
        assert values['td_vext_dire'] == '2 3'
        assert values['td_scf_thr'] == '1e-9'
        assert values['ecutwfc'] == '100'
        assert Path(values['pseudo_dir']).resolve() == template.resolve()
    assert not (root / 'control' / 'ready.json').exists()


def test_kspacing_is_the_only_kpoint_source_and_kpt_is_optional(prepared_case):
    template, create = prepared_case
    input_path = template / 'INPUT'
    input_text = input_path.read_text().replace('md_nstep 10', 'kspacing 1.0\nmd_nstep 10')
    input_path.write_text(input_text)
    (template / 'KPT').unlink()
    root, manifest, _ = create(output_name='kspacing-only', backend_bound=False)
    assert manifest['source_identity']['kpoint_source'] == 'input:kspacing'
    assert manifest['source_identity']['kpt_sha256'] is None
    assert manifest['plan']['grid']['mesh'] == [2, 2, 2]
    assert not (root / 'producer' / 'KPT').exists()
    assert not (root / 'branches' / 'd00_field_subgroup_h00' / 'KPT').exists()
    assert all(not name.endswith('/KPT') for name in manifest['staged_files'])


def test_kspacing_plan_mismatch_is_rejected_before_staging(prepared_case):
    template, create = prepared_case
    input_path = template / 'INPUT'
    input_path.write_text(input_path.read_text().replace('md_nstep 10', 'kspacing 1.0\nmd_nstep 10'))
    (template / 'KPT').unlink()
    plan_path = template.parent / 'plan.json'
    plan = json.loads(plan_path.read_text())
    plan['grid']['mesh'] = [3, 2, 2]
    plan['plan_id'] = digest({key: value for key, value in plan.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(plan))
    with pytest.raises(ExecutionError, match='kspacing-generated mesh'):
        create(output_name='kspacing-mismatch', backend_bound=False)
    assert not (template.parent / 'kspacing-mismatch').exists()


def test_prepare_allows_explicit_conservative_charge_extrapolation(prepared_case):
    _, create = prepared_case
    root, _, _ = create(output_name='none-run', backend_bound=False, chg_extrap='none')
    assert read_input(root / 'producer' / 'INPUT')['chg_extrap'] == 'none'
    assert read_input(root / 'branches' / 'd00_field_subgroup_h00' / 'INPUT')['chg_extrap'] == 'none'


def test_single_node_scope_allows_verified_64_cpu_layout_without_starting_backend(prepared_case):
    template, create = prepared_case
    template_input = (template / 'INPUT').read_text()
    (template / 'INPUT').write_text(template_input.replace('ks_solver lapack', 'ks_solver genelpa'))
    resources = Resources(mpi_ranks=4, omp_threads=8, cpu_budget=64, max_concurrent=2,
                          allocation_scope='single-node', memory_budget_bytes=32 * 1024**3,
                          max_snapshot_bytes=512 * 1024**2, branch_memory_bytes=4 * 1024**3,
                          producer_omp_threads=16)
    root, manifest, _ = create(output_name='single-node-64', backend_bound=False,
                                resources_override=resources, launcher=('mpiexec', '-n', '{ranks}'))
    assert manifest['resources']['allocation_scope'] == 'single-node'
    assert manifest['resources']['cpu_budget'] == 64
    assert manifest['resources']['mpi_ranks'] * manifest['resources']['omp_threads'] * manifest['resources']['max_concurrent'] == 64
    assert manifest['runtime']['processes_started'] == 0
    assert not (root / 'control' / 'producer.started').exists()


def test_local_scope_keeps_12_cpu_guard(prepared_case):
    _, create = prepared_case
    resources = Resources(mpi_ranks=4, omp_threads=8, cpu_budget=64, max_concurrent=2,
                          memory_budget_bytes=32 * 1024**3)
    with pytest.raises(ExecutionError, match='limited to 12'):
        create(output_name='local-64-rejected', backend_bound=False, resources_override=resources)


def test_server_execution_has_no_memory_or_snapshot_budget(prepared_case, monkeypatch):
    from rt_response_solver import execution
    from rt_response_solver import runtime_resources
    _, create = prepared_case
    resources = Resources(allocation_scope='single-node', cpu_budget=3, max_concurrent=2,
                          memory_budget_bytes=0, max_snapshot_bytes=0, branch_memory_bytes=0)
    root, _, command = create(mode='bad-size', resources_override=resources)
    def forbidden(*args, **kwargs):
        pytest.fail('server execution must not impose an application memory limit')
    monkeypatch.setattr(execution, '_resource_snapshot', forbidden)
    monkeypatch.setattr(execution, 'sample_session_memory', forbidden)
    monkeypatch.setattr(runtime_resources, '_memory_cgroup', forbidden)
    monkeypatch.setattr(execution, '_cpu_affinity_count', lambda: 3)
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert result['snapshot']['snapshot_bytes_total'] == 999
    assert result['memory_monitor'] == {'enabled': False, 'policy': 'scheduler_managed'}
    assert result['allocation']['memory_enforcement'] == 'scheduler_managed'
    assert 'max_snapshot_bytes=0\n' in (root / 'control/producer.request').read_text()


def test_server_native_failure_is_not_masked_by_memory_sampling(prepared_case, monkeypatch):
    from rt_response_solver import execution
    _, create = prepared_case
    resources = Resources(allocation_scope='single-node', cpu_budget=3, max_concurrent=2)
    root, _, command = create(mode='producer-fail', resources_override=resources)
    monkeypatch.setattr(execution, '_cpu_affinity_count', lambda: 3)
    monkeypatch.setattr(execution, 'sample_session_memory',
                        lambda *args, **kwargs: pytest.fail('server memory sampling must be disabled'))
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('producer exited before snapshot readiness (code 7)' in e for e in result['errors'])


def test_similar_duration_queue_starts_different_direction_fine_steps_together(prepared_case):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    plan = json.loads(path.read_text())
    candidate = json.loads(json.dumps(plan['direction_candidates'][0]))
    candidate.update(name='xy', unit_cartesian_direction=[0.6, 0.8, 0])
    plan['direction_candidates'].append(candidate)
    plan['chosen']['fields'].append('xy')
    plan['plan_id'] = digest({key: value for key, value in plan.items() if key != 'plan_id'})
    path.write_text(json.dumps(plan))
    root, manifest, command = create()
    original_ids = [branch['id'] for branch in manifest['branches']]
    order = [original_ids[index] for index in [0, 2, 1, 3]]
    assert manifest['scheduling']['launch_order'] == order
    assert explain(manifest)['scheduling'] == manifest['scheduling']
    assert manifest['scheduling']['batch_barrier'] is False
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert [branch['id'] for branch in result['branches']] == order
    assert result['allocation']['released'] is True
    assert result['cleanup'] == 'complete'
    assert len(json.loads((root / 'analysis.json').read_text())['pairs']) == 2


def test_duration_seed_includes_k_reduction_and_common_overhead():
    branches = [dict(id=name, propagation_steps=steps,
                     predicted_full_k_count_spin_free=8,
                     predicted_representative_k_count_spin_free=count)
                for name, steps, count in [('reduced_fine', 4, 1), ('full_coarse', 2, 8)]]
    schedule = _branch_schedule(branches, {'cost_model': {'common_fraction': 1 / 3}})
    assert schedule['launch_order'] == ['full_coarse', 'reduced_fine']
    estimates = {row['branch_id']: row['relative_work'] for row in schedule['estimates']}
    assert estimates['reduced_fine'] == pytest.approx(5 / 3)
    assert estimates['full_coarse'] == 2
    assert _branch_schedule(branches, {'cost_model': {'common_fraction': 1}})['launch_order'][0] == 'reduced_fine'


def test_explicit_coarse_first_starts_large_steps_before_fine_steps(prepared_case):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    plan = json.loads(path.read_text())
    plan['scheduling_policy'] = 'coarse_first_v1'
    candidate = json.loads(json.dumps(plan['direction_candidates'][0]))
    candidate.update(name='xy', unit_cartesian_direction=[0.6, 0.8, 0])
    plan['direction_candidates'].append(candidate)
    plan['chosen']['fields'].append('xy')
    plan['plan_id'] = digest({key: value for key, value in plan.items() if key != 'plan_id'})
    path.write_text(json.dumps(plan))
    root, manifest, command = create()
    queue = {branch['id']: branch for branch in manifest['branches']}
    assert [queue[key]['timestep_fs'] for key in manifest['scheduling']['launch_order']] == [.1,.1,.05,.05]
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert [branch['timestep_fs'] for branch in result['branches']] == [.1,.1,.05,.05]


def test_frozen_package_without_scheduling_retains_fifo(prepared_case):
    _, create = prepared_case
    root, manifest, command = create(kpoint_mode='both')
    del manifest['scheduling']
    manifest['prepared_id'] = digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    (root / 'prepared.json').write_text(json.dumps(manifest))
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert [branch['id'] for branch in result['branches']] == [branch['id'] for branch in manifest['branches']]


def test_inconsistent_schedule_rejected_before_producer_start(prepared_case):
    _, create = prepared_case
    root, manifest, command = create()
    manifest['scheduling']['launch_order'].reverse()
    manifest['prepared_id'] = digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    (root / 'prepared.json').write_text(json.dumps(manifest))
    with pytest.raises(ExecutionError, match='prepared scheduling'):
        execute(root, backend=command)
    assert not (root / 'control' / 'producer.started').exists()


@pytest.mark.parametrize('change,reason', [
    ('init_wfc file', 'init_wfc'),
    ('dft_functional hse', 'semilocal'),
    ('nspin 2', 'nspin'),
    ('md_restart 1', 'md_restart'),
    ('efield_flag 1', 'efield_flag'),
    ('dip_cor_flag 1', 'dip_cor_flag'),
    ('gate_flag 1', 'gate_flag'),
    ('cal_stress 1', 'cal_stress'),
    ('ks_solver cg', 'ks_solver'),
    ('td_propagator 0', 'td_propagator'),
    ('td_orthonormalize 0', 'td_orthonormalize'),
    ('vdw_method d3_bj', 'vdw_method'),
    ('assume_isolated makov-payne', 'assume_isolated'),
    ('kpar 2', 'kpar'),
])
def test_unsupported_template_rejected_before_staging(prepared_case, change, reason):
    template, create = prepared_case
    key = change.split()[0]
    text = (template / 'INPUT').read_text()
    import re
    if re.search(r'^' + key + r'\s', text, re.M):
        text = re.sub(r'^' + key + r'[^\n]*', change, text, flags=re.M)
    else:
        text += change + '\n'
    (template / 'INPUT').write_text(text)
    with pytest.raises(BackendNotSupported, match=reason):
        create()
    assert not (template.parent / 'run').exists()


def test_resource_budget_includes_producer_and_private_memory():
    with pytest.raises(ExecutionError, match='CPU budget'):
        Resources(cpu_budget=1).validate()
    with pytest.raises(ExecutionError, match='memory budget'):
        Resources(memory_budget_bytes=1024).validate()


@pytest.mark.parametrize('timesteps,duration,reason', [
    ([0.05, 0.10], 0.10, 'three common'),
    ([0.05, 0.06], 0.30, 'three common'),
    ([0.05, 0.051], 2.55, 'too close'),
])
def test_prepare_rechecks_timesteps_before_staging_even_with_forged_contract(
        prepared_case, timesteps, duration, reason):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    planned = json.loads(path.read_text())
    planned.update(timesteps_fs=timesteps, duration_fs=duration,
                   timestep_contract={'common_native_samples': 999, 'propagation_steps': [1, 1]})
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    path.write_text(json.dumps(planned))
    with pytest.raises(ExecutionError, match=reason):
        create()
    assert not (template.parent / 'run').exists()


def test_frozen_stru_is_checked_before_a_worker_starts(prepared_case):
    template, create = prepared_case
    stru = template / 'STRU'
    stru.write_text(stru.read_text().replace('0 0 0 0 0 0', '0 0 0 1 0 0'))
    material = read_material(stru)
    plan_path = template.parent / 'plan.json'
    planned = json.loads(plan_path.read_text())
    planned['source'] = material.source
    planned['material_fingerprint'] = material.fingerprint
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(planned))
    with pytest.raises(BackendNotSupported, match='mobility flags'):
        create()
    assert not (template.parent / 'run').exists()


def test_missing_native_capability_never_starts_a_worker(prepared_case):
    template, create = prepared_case
    with pytest.raises(BackendNotSupported, match='native_memory'):
        create('unsupported')
    assert not (template.parent / 'run').exists()


def test_process_mock_runs_one_producer_and_two_concurrent_branches(prepared_case):
    _, create = prepared_case
    root, manifest, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed'
    assert result['scientific_acceptance'] == 'unassessed'
    assert result['capabilities']['evidence_kind'] == 'synthetic'
    assert result['cleanup'] == 'complete'
    assert result['analysis_manifest'] == 'analysis.json'
    assert len(result['branches']) == 2
    assert (root / 'control' / 'release').exists()
    assert (root / 'control' / 'cleanup.confirmed').exists()
    # Each branch starts before the other finishes: bounded concurrency really
    # happened, rather than merely declaring two allowed workers in a manifest.
    starts = [float((root / 'control' / (b['id'] + '.started')).read_text()) for b in manifest['branches']]
    finishes = [float((root / 'control' / (b['id'] + '.finished')).read_text()) for b in manifest['branches']]
    assert max(starts) < min(finishes)
    producer_finish = float((root / 'control' / 'producer.finished').read_text())
    assert producer_finish <= min(starts)
    assert result['producer_allocation']['released'] is True
    assert result['producer_allocation']['id'] == result['allocation']['id']
    assert result['producer_exit_code'] == 0
    assert (root / 'producer' / 'producer.stdout.log').exists()
    assert (root / 'producer' / 'cleanup.stdout.log').exists()
    analysis = json.loads((root / 'analysis.json').read_text())
    assert analysis['schema'] == 'abacus.rt-response.analysis.v1'
    assert len(analysis['pairs']) == 1
    assert analysis['pairs'][0]['fine'].endswith('d00_field_subgroup_h00/observations.json')
    with pytest.raises(ExecutionError, match='already used'):
        execute(root, backend=command)


def test_unbound_preparation_uses_live_detach_capability(prepared_case):
    _, create = prepared_case
    root, manifest, command = create(backend_bound=False)
    assert manifest['capabilities'] is None
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert 'detach_snapshot=1' in (root / 'control' / 'producer.request').read_text()
    assert json.loads((root / 'prepared.json').read_text()) == manifest


def test_producer_threads_are_reassigned_to_two_branches(prepared_case):
    _, create = prepared_case
    resources = Resources(cpu_budget=2, max_concurrent=2, producer_omp_threads=2,
                          memory_budget_bytes=1024, max_snapshot_bytes=16, branch_memory_bytes=128)
    root, _, command = create(resources_override=resources)
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert result['producer_cpu_affinity'][0]['omp_threads'] == 2
    assert len(result['producer_allocation']['cpu_sets'][0]) == 2
    assert len(result['allocation']['cpu_sets']) == 2
    assert all(len(cpus) == 1 for cpus in result['allocation']['cpu_sets'])
    assert all(branch['cpu_affinity'][0]['omp_threads'] == 1 for branch in result['branches'])
    producer_cpus = set(result['producer_allocation']['cpu_sets'][0])
    assert producer_cpus == {cpu for cpus in result['allocation']['cpu_sets'] for cpu in cpus}


@pytest.mark.parametrize('failure', ['wrong-identity', 'reconfigure-conflict'])
def test_producer_thread_override_does_not_break_early_cleanup(prepared_case, monkeypatch, failure):
    from rt_response_solver.runtime_resources import AllocationError, CpuReservation
    _, create = prepared_case
    resources = Resources(cpu_budget=3, max_concurrent=2, producer_omp_threads=2,
                          memory_budget_bytes=1024, max_snapshot_bytes=16, branch_memory_bytes=128)
    if failure == 'reconfigure-conflict':
        def conflict(self, **kwargs):
            raise AllocationError('simulated CPU phase conflict')
        monkeypatch.setattr(CpuReservation, 'reconfigure_cpus', conflict)
    root, _, command = create('wrong-identity' if failure == 'wrong-identity' else 'success',
                              resources_override=resources)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert result['cleanup'] == 'complete', result['errors']
    assert (root / 'control' / 'cleanup.confirmed').exists()
    assert result['allocation']['released'] is True
    assert result['branches'] == []


def test_old_backend_keeps_resident_layout_and_separate_cpu_slot(prepared_case):
    _, create = prepared_case
    root, _, command = create('resident-backend')
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert result['snapshot_detached'] is False
    assert {row['cpu_slot'] for row in result['branches']} == {1, 2}
    producer_finish = float((root / 'control' / 'producer.finished').read_text())
    assert all(float((root / 'control' / (b['id'] + '.finished')).read_text()) <= producer_finish
               for b in result['branches'])


@pytest.mark.parametrize('bound', [False, True])
def test_old_charge_backend_rejects_first_order_before_scf(prepared_case, bound):
    _, create = prepared_case
    if bound:
        with pytest.raises(BackendNotSupported, match='chg_extrap=first-order'):
            create('old-charge-backend')
    else:
        root, _, command = create('old-charge-backend', backend_bound=False)
        with pytest.raises(BackendNotSupported, match='chg_extrap=first-order'):
            execute(root, backend=command)
        assert not (root / 'control' / 'producer.started').exists()
    # Existing explicit none input remains supported by the old capability.
    root, _, command = create('old-charge-backend', output_name='explicit-none', chg_extrap='none')
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']


@pytest.mark.parametrize('mode', ['producer-fail', 'producer-crash', 'wrong-identity',
                                 'wrong-backend', 'bad-size', 'producer-reduced', 'branch-fail', 'missing-output'])
def test_process_mock_failure_releases_and_native_cleanup(prepared_case, mode):
    _, create = prepared_case
    root, _, command = create(mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert result['errors']
    assert result['cleanup'] == 'complete'
    assert (root / 'control' / 'release').exists()
    assert (root / 'control' / 'cleanup.confirmed').exists()
    assert (root / 'control' / 'execution.json').exists()


def test_prepared_hash_and_canonical_asset_mutations_block_execution(prepared_case):
    template, create = prepared_case
    root, _, command = create()
    (template / 'Si.upf').write_text('changed canonical bytes')
    with pytest.raises(ExecutionError, match='canonical physical input asset'):
        execute(root, backend=command)
    assert not (root / 'control' / 'producer.started').exists()


def test_generated_input_mutation_blocks_execution(prepared_case):
    _, create = prepared_case
    root, manifest, command = create()
    (root / manifest['branches'][0]['cwd'] / 'INPUT').write_text('changed input')
    with pytest.raises(ExecutionError, match='staged physical input'):
        execute(root, backend=command)


def test_manifest_mutation_blocks_execution(prepared_case):
    _, create = prepared_case
    root, manifest, command = create()
    manifest['source_id'] = 'tampered'
    (root / 'prepared.json').write_text(json.dumps(manifest))
    with pytest.raises(ExecutionError, match='manifest identity'):
        execute(root, backend=command)


def test_cli_explain_does_not_parse_a_structure_or_start_workers(prepared_case, capsys):
    from rt_response_solver.cli import main
    _, create = prepared_case
    root, manifest, _ = create()
    main(['explain', str(root)])
    result = json.loads(capsys.readouterr().out)
    assert result['scf_count'] == 1
    assert result['trajectory_count'] == 2
    assert result['state'] == 'prepared'
    assert not (root / 'control' / 'ready.json').exists()


def test_cli_execute_failure_is_nonzero_and_keeps_reviewable_result(prepared_case, capsys):
    from rt_response_solver.cli import main
    _, create = prepared_case
    root, _, _ = create('producer-fail')
    with pytest.raises(SystemExit) as error:
        main(['execute', str(root)])
    assert error.value.code == 1
    captured = capsys.readouterr()
    assert json.loads(captured.out)['state'] == 'failed'
    assert 'retained execution manifest' in captured.err


@pytest.mark.parametrize('kpoint_mode', ['full_bz', 'field_subgroup', 'both'])
@pytest.mark.parametrize('nonzero_g', [False, True])
def test_synthetic_native_process_to_real_parser_and_tensor_cli(prepared_case, monkeypatch, capsys, kpoint_mode, nonzero_g):
    """Connect actual adapters and analysis, with explicitly synthetic worker data."""
    import numpy as np
    from rt_response_solver.cli import main
    from rt_response_solver.observations import bundle_from_native, load_bundle

    def actual_writer(tsv_path, metadata, *, berry_path, output_path):
        return bundle_from_native(tsv_path, metadata, berry_path=berry_path, output_path=output_path)

    monkeypatch.setattr('rt_response_solver.execution._save_bundle', actual_writer)
    template, create = prepared_case
    plan_path = template.parent / 'plan.json'
    planned = json.loads(plan_path.read_text())
    planned['targets'] = ['bec', 'epsilon']
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(planned))
    root, manifest, command = create('native-fixture-nonzero-g' if nonzero_g else 'native-fixture', kpoint_mode=kpoint_mode)
    # Analysis must use the hashed staged geometry; provenance may still name
    # the original location even when that temporary source no longer exists.
    (template / 'STRU').unlink()
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    for branch in result['branches']:
        bundle = load_bundle(root / branch['observation_bundle'])
        assert bundle.metadata['acceptance']['evidence_kind'] == 'synthetic'
        assert bundle.metadata['native_endpoints']['format'] == 'abacus.rt-response.endpoints.v1'
        assert 'native_berry' in bundle.metadata
        assert branch['native_corrected_force_audit'].endswith('.native_corrected.tsv')
        assert bundle.metadata['identity']['layout'] == branch['native_layout']['branch_layout_id']
        assert branch['native_layout_sha256']
        assert branch['native_map_sha256']
        native_map = branch['native_layout']['native_map']
        expected_g = [-1, 0, 1] if nonzero_g and branch['kpoint_mode'] == 'field_subgroup' else [0, 0, 0]
        assert native_map['representative_reciprocal_shifts'][0] == expected_g
        assert native_map['reciprocal_shift_convention'] == 'target_k_equals_source_k_plus_G'
    expected_modes = {'full_bz', 'field_subgroup'} if kpoint_mode == 'both' else {kpoint_mode}
    assert set(result['analysis_manifests']) == expected_modes
    for mode, analysis_path in result['analysis_manifests'].items():
        analysis = json.loads((root / analysis_path).read_text())
        assert analysis['kpoint_mode'] == mode
        assert len(analysis['pairs']) == 1
        pair = analysis['pairs'][0]
        assert '_' + mode + '_' in pair['fine'] and '_' + mode + '_' in pair['coarse']
        report_path = root / ('report-' + mode + '.json')
        main(['analyze', str(root / analysis_path), '--output', str(report_path)])
        report = json.loads(report_path.read_text())
        assert report['evidence_kind'] == 'synthetic'
        assert report['scientific_acceptance'] == 'unassessed'
        recovered = report['tensors']['bec']['symmetry_reconstructed_tensor']
        np.testing.assert_allclose(recovered, [np.eye(3) * 2.5], atol=1e-9)
        np.testing.assert_allclose(report['tensors']['epsilon_infinity'], np.eye(3) * 4.7, atol=1e-6)
    assert len(result['branches']) == (4 if kpoint_mode == 'both' else 2)
    assert len(list((root / 'control').glob('producer.started'))) == 1


def test_incomplete_observations_fail_even_when_a_mock_worker_exits_zero(prepared_case, monkeypatch):
    from types import SimpleNamespace

    def incomplete_writer(tsv_path, metadata, *, berry_path, output_path):
        output_path.write_text('partial synthetic observations')
        return SimpleNamespace(metadata={'native_endpoints': {'electronic_step': [0]}})

    monkeypatch.setattr('rt_response_solver.execution._save_bundle', incomplete_writer)
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('complete requested propagation' in error for error in result['errors'])
    assert result['cleanup'] == 'complete'


def test_template_symmetry_one_is_explicitly_derived_for_producer_and_modes(prepared_case):
    template, create = prepared_case
    input_path = template / 'INPUT'
    input_path.write_text(input_path.read_text().replace('td_kpoint_symmetry 0', 'td_kpoint_symmetry 1'))
    original = input_path.read_bytes()
    root, manifest, command = create(kpoint_mode='both')
    assert input_path.read_bytes() == original
    assert read_input(root / 'producer' / 'INPUT')['td_kpoint_symmetry'] == '0'
    assert len(manifest['branches']) == 4
    assert len({branch['family_id'] for branch in manifest['branches']}) == 2
    for branch in manifest['branches']:
        assert read_input(root / branch['cwd'] / 'INPUT')['td_kpoint_symmetry'] == str(int(branch['kpoint_mode'] == 'field_subgroup'))
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert set(result['analysis_manifests']) == {'full_bz', 'field_subgroup'}
    assert result['analysis_manifest'] == 'analysis.json'
    assert result['analysis_manifests']['full_bz'] == 'analysis-full_bz.json'


def test_legacy_capability_cannot_be_used_by_v2_client(prepared_case):
    template, create = prepared_case
    with pytest.raises(BackendNotSupported, match='worker.v2'):
        create('legacy-capability')
    assert not (template.parent / 'run').exists()


@pytest.mark.parametrize('mode', ['missing-kpoint-equivalence', 'wrong-kpoint-equivalence'])
def test_backend_requires_explicit_modulo_reciprocal_equivalence(prepared_case, mode):
    template, create = prepared_case
    with pytest.raises(BackendNotSupported, match='kpoint_equivalence=modulo_integer_reciprocal'):
        create(mode)
    assert not (template.parent / 'run').exists()


@pytest.mark.parametrize('mode,reason', [
    ('missing-layout', 'k-map evidence'),
    ('layout-wrong-source', 'layout identity'),
    ('layout-wrong-mode', 'requested mode'),
    ('layout-wrong-common', 'common MPI'),
    ('layout-wrong-map', 'full_to_representative'),
    ('layout-wrong-star', 'star sizes'),
    ('layout-wrong-restoration', 'restoration_indices'),
    ('layout-wrong-operation', 'member operations'),
    ('layout-missing-identity-operation', 'permitted operations must include identity'),
    ('layout-wrong-representative-operation', 'representative members must use identity'),
    ('layout-duplicate-identity-route', 'exactly one identity route per representative'),
    ('layout-wrong-flags', 'reduction flags'),
    ('layout-validation-unchecked', 'covariance checks'),
    ('layout-validation-failed', 'dmk_relative'),
    ('layout-validation-nan', 'overlap_relative'),
    ('layout-wrong-prediction', 'geometric plan prediction'),
    ('layout-timestep-mismatch', 'different native branch layouts'),
])
def test_native_layout_evidence_fails_closed(prepared_case, mode, reason):
    _, create = prepared_case
    root, _, command = create(mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any(reason in error for error in result['errors']), result['errors']
    assert result['cleanup'] == 'complete'
    assert 'analysis_manifest' not in result


@pytest.mark.parametrize('kpoint_mode', ['full_bz', 'both'])
def test_full_reference_layout_must_equal_producer_layout(prepared_case, kpoint_mode):
    _, create = prepared_case
    root, _, command = create('layout-wrong-full-layout', kpoint_mode=kpoint_mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('full-BZ branch layout must equal its mother snapshot layout' in error
               for error in result['errors']), result['errors']
    assert result['cleanup'] == 'complete'
    assert 'analysis_manifest' not in result


@pytest.mark.parametrize('mode', ['shift-missing', 'shift-count', 'shift-shape', 'shift-not-array', 'shift-fractional',
                                 'shift-integral-float', 'shift-bool', 'shift-string',
                                 'shift-overflow', 'shift-underflow'])
def test_representative_reciprocal_shift_evidence_is_strict_int64(prepared_case, mode):
    _, create = prepared_case
    root, _, command = create(mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('representative_reciprocal_shifts must be Nrep by 3 signed int64 integers' in error
               for error in result['errors']), result['errors']
    assert result['cleanup'] == 'complete'
    assert 'analysis_manifest' not in result


def test_signed_int64_shift_wire_boundaries_are_not_rounded(prepared_case):
    _, create = prepared_case
    root, _, command = create('shift-int64-limits')
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    for branch in result['branches']:
        shifts = branch['native_layout']['native_map']['representative_reciprocal_shifts']
        assert shifts[0] == [-(2**63), 0, 2**63-1]
    assert result['capabilities']['evidence_kind'] == 'synthetic'
    assert result['scientific_acceptance'] == 'unassessed'


@pytest.mark.parametrize('mode', ['shift-convention-missing', 'shift-convention-reversed'])
def test_reciprocal_shift_sign_convention_is_explicit(prepared_case, mode):
    _, create = prepared_case
    root, _, command = create(mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('reciprocal shift convention' in error for error in result['errors'])
    assert result['cleanup'] == 'complete'


def test_full_reference_cannot_claim_nonzero_reciprocal_shift(prepared_case):
    _, create = prepared_case
    root, _, command = create('shift-full-nonzero', kpoint_mode='full_bz')
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('require zero representative reciprocal shifts' in error for error in result['errors'])
    assert result['cleanup'] == 'complete'


@pytest.mark.parametrize('kpoint_mode', ['field_subgroup', 'both'])
def test_same_mode_extrapolation_rejects_different_reciprocal_shift_maps(prepared_case, kpoint_mode):
    _, create = prepared_case
    root, _, command = create('shift-timestep-mismatch', kpoint_mode=kpoint_mode)
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('cannot mix different native k maps' in error for error in result['errors'])
    assert result['cleanup'] == 'complete'
    assert 'analysis_manifest' not in result


@pytest.mark.parametrize('mode', ['identity-subgroup-nonzero-g', 'shift-only-subgroup'])
def test_shift_evidence_does_not_establish_extra_reduction(prepared_case, mode):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    planned = json.loads(path.read_text())
    planned['direction_candidates'][0]['k_grid']['representatives_spin_free'] = 8
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    path.write_text(json.dumps(planned))
    root, _, command = create(mode)
    result = execute(root, backend=command)
    if mode == 'identity-subgroup-nonzero-g':
        assert result['state'] == 'failed'
        assert any('require zero representative reciprocal shifts' in error for error in result['errors'])
    else:
        assert result['state'] == 'completed_unassessed', result['errors']
        assert result['native_k_reduction_status'] == 'verified_without_k_reduction'
        assert result['native_reduction_active_branch_count'] == 0
        for branch in result['branches']:
            assert branch['native_layout']['identity_map'] is False
            assert branch['native_layout']['reduction_active'] is False
            assert branch['native_layout']['native_map']['representative_reciprocal_shifts'][0] == [-1, 0, 1]
    assert result['cleanup'] == 'complete'


@pytest.mark.parametrize('mode', ['identity-subgroup', 'fixed-point-subgroup'])
def test_no_k_count_reduction_retains_native_identity_bypass_semantics(prepared_case, mode):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    planned = json.loads(path.read_text())
    planned['direction_candidates'][0]['k_grid']['representatives_spin_free'] = 8
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    path.write_text(json.dumps(planned))
    root, _, command = create(mode)
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    for branch in result['branches']:
        layout = branch['native_layout']
        assert layout['effective_mode'] == 'field_subgroup'
        assert layout['reduction_active'] is False
        assert layout['identity_map'] is (mode == 'identity-subgroup')
        assert layout['import_validation']['checked'] is True
        assert branch['elapsed_seconds'] > 0
        assert branch['timing_includes_launcher_and_poll_overhead'] is True


@pytest.mark.parametrize('prediction', [None, {'compatible': False},
                                      {'compatible': True, 'full_spin_free': 8, 'representatives_spin_free': 4}])
def test_reduced_prepare_requires_explicit_compatible_no_time_reversal_prediction(prepared_case, prediction):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    planned = json.loads(path.read_text())
    planned['direction_candidates'][0]['k_grid'] = prediction
    if prediction is None:
        del planned['direction_candidates'][0]['k_grid']
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    path.write_text(json.dumps(planned))
    with pytest.raises(BackendNotSupported, match='unitary k-grid prediction'):
        create()
    # A deliberately selected full reference does not need a reduced prediction.
    _, manifest, _ = create(kpoint_mode='full_bz')
    assert all(branch['kpoint_mode'] == 'full_bz' for branch in manifest['branches'])


@pytest.mark.parametrize('wait_policy', [None, 'ACTIVE', 'PASSIVE'])
def test_cpu_limit_and_caller_runtime_policy(monkeypatch, wait_policy):
    from rt_response_solver.execution import _environment
    with pytest.raises(ExecutionError, match='12 logical CPUs'):
        Resources(cpu_budget=14).validate()
    monkeypatch.delenv('OMP_WAIT_POLICY', raising=False)
    monkeypatch.delenv('OPENBLAS_NUM_THREADS', raising=False)
    monkeypatch.delenv('MKL_NUM_THREADS', raising=False)
    if wait_policy is not None:
        monkeypatch.setenv('OMP_WAIT_POLICY', wait_policy)
    monkeypatch.setenv('KMP_BLOCKTIME', '75')
    monkeypatch.setenv('OMP_NUM_THREADS', '99')
    monkeypatch.setenv('OMP_DYNAMIC', 'TRUE')
    original = dict(os.environ)
    env = _environment(2)
    assert env['OMP_NUM_THREADS'] == '2'
    assert env['OMP_DYNAMIC'] == 'FALSE'
    assert ('OMP_WAIT_POLICY' in env) == (wait_policy is not None)
    assert env.get('OMP_WAIT_POLICY') == wait_policy
    assert env['KMP_BLOCKTIME'] == '75'
    assert env['OPENBLAS_NUM_THREADS'] == env['MKL_NUM_THREADS'] == '1'
    assert dict(os.environ) == original


def test_explicit_library_thread_choices_are_not_overwritten(monkeypatch):
    from rt_response_solver.execution import _environment
    names = ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')
    for name in names:
        monkeypatch.setenv(name, '3')
    assert all(_environment(4)[name] == '3' for name in names)


@pytest.mark.parametrize('low_stage', ['before_producer', 'snapshot_ready', 'before_branch'])
def test_actual_memory_headroom_is_checked_before_each_phase(prepared_case, monkeypatch, low_stage):
    from rt_response_solver import execution
    original = execution._admit_resources

    def admitted(resources, *, stage, wire_bytes=None):
        if stage == low_stage:
            monkeypatch.setattr(execution, '_resource_snapshot', lambda: {
                'available_memory_bytes': 0, 'shm_free_bytes': 10**15, 'shm_reserve_bytes': 64,
                'cpu_affinity_count': 3})
        return original(resources, stage=stage, wire_bytes=wire_bytes)

    monkeypatch.setattr(execution, '_admit_resources', admitted)
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('runtime memory headroom' in error and low_stage in error for error in result['errors'])
    assert not list((root / 'control').glob('d*.started'))
    if low_stage == 'before_producer':
        assert not (root / 'control' / 'producer.started').exists()
    assert result['cleanup'] == 'complete'


def test_actual_shm_headroom_is_not_inferred_from_free_ram(prepared_case, monkeypatch):
    monkeypatch.setattr('rt_response_solver.execution._resource_snapshot', lambda: {
        'available_memory_bytes': 10**15, 'shm_free_bytes': 8, 'shm_reserve_bytes': 4,
        'cpu_affinity_count': 3})
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('/dev/shm headroom' in error for error in result['errors'])
    assert not (root / 'control' / 'producer.started').exists()
    assert result['cleanup'] == 'complete'


def test_cpu_affinity_checks_each_worker_phase(prepared_case, monkeypatch):
    monkeypatch.setattr('rt_response_solver.execution._resource_snapshot', lambda: {
        'available_memory_bytes': 10**15, 'shm_free_bytes': 10**15, 'shm_reserve_bytes': 64,
        'cpu_affinity_count': 2})
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed'
    assert all(row['required_cpu_affinity_count'] <= 2 for row in result['resource_checks'])
    assert result['producer_allocation']['released'] is True
    assert result['allocation']['released'] is True
    assert result['cleanup'] == 'complete'


def test_failure_after_launch_before_active_registration_still_cleans_owned_session(prepared_case, monkeypatch):
    from rt_response_solver import execution
    from rt_response_solver.process_control import group_members
    original = execution._launch

    def failed_allocation_hook(*args, **kwargs):
        process = original(*args, **kwargs)
        if kwargs['role'] == 'branch':
            raise OSError('simulated allocation.attach_session failure')
        return process

    monkeypatch.setattr(execution, '_launch', failed_allocation_hook)
    _, create = prepared_case
    root, _, command = create('hang-branch')
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('allocation.attach_session' in error for error in result['errors'])
    assert result['cleanup'] == 'complete'
    assert len(result['branches']) == 1
    assert result['branches'][0]['state'] == 'failed_to_start'
    assert result['branches'][0]['pid'] is None
    assert len(result['not_started_branch_ids']) == 1
    branches = [record for record in result['owned_sessions'] if record['role'] == 'branch']
    assert len(branches) == 1
    assert all(group_members(record['session_id']) == [] for record in result['owned_sessions'])


def test_controller_sigterm_closes_workers_before_release_and_restores_handlers(prepared_case):
    from rt_response_solver.process_control import group_members, stop_process_group
    _, create = prepared_case
    root, _, command = create('hang-branch')
    code = textwrap.dedent('''\
        import json, signal, sys
        from rt_response_solver import execution
        from rt_response_solver import runtime_resources
        execution._resource_snapshot = lambda: dict(available_memory_bytes=10**15,
            shm_free_bytes=10**15, shm_reserve_bytes=64, cpu_affinity_count=3)
        runtime_resources._memory_cgroup = lambda token, budget: (None, 'synthetic_resource_fixture')
        execution.sample_session_memory = lambda sessions, snapshot_bytes=0: dict(
            process_bytes=0, accounted_bytes=snapshot_bytes, source_snapshot_bytes=snapshot_bytes,
            method='synthetic_resource_fixture', processes={}, strict_peak_bound=False)
        previous = signal.getsignal(signal.SIGTERM)
        result = execution.execute(sys.argv[1], backend=json.loads(sys.argv[2]))
        print(json.dumps(dict(result=result, handler_restored=signal.getsignal(signal.SIGTERM)==previous)))
        ''')
    controller = subprocess.Popen([sys.executable, '-c', code, str(root), json.dumps(command)],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                  start_new_session=True)
    try:
        deadline = time.monotonic() + 10
        while not list((root / 'control').glob('d*.started')):
            assert controller.poll() is None, controller.communicate()
            assert time.monotonic() < deadline, 'mock branch did not start'
            time.sleep(.01)
        os.kill(controller.pid, signal.SIGTERM)
        stdout, stderr = controller.communicate(timeout=15)
        assert controller.returncode == 0, stderr
        response = json.loads(stdout)
        result = response['result']
        assert result['state'] == 'interrupted', result['errors']
        assert result['cleanup'] == 'complete'
        assert result['controller_signals'] == [signal.SIGTERM]
        assert response['handler_restored'] is True
        assert (root / 'control' / 'release').exists()
        assert (root / 'control' / 'cleanup.confirmed').exists()
        assert all(group_members(row['session_id']) == [] for row in result['owned_sessions'])
    finally:
        stop_process_group(controller, force=True, kill_seconds=2)
        # A failed regression must not leave even its independent fake worker
        # sessions behind. Every PID comes only from this test's own workers.
        from types import SimpleNamespace
        for path in (root / 'control').glob('*.pid'):
            pid = int(path.read_text())
            stop_process_group(SimpleNamespace(pid=pid, poll=lambda: 0), force=True, kill_seconds=2)


def test_temporary_memory_pressure_keeps_running_branch_and_waits(prepared_case, monkeypatch):
    from rt_response_solver import execution
    original = execution._admit_resources
    branches_checked = 0

    def fluctuating(resources, *, stage, wire_bytes=None):
        nonlocal branches_checked
        if stage == 'before_branch':
            branches_checked += 1
            if branches_checked == 2:
                error = execution.ResourcePressure('temporary test pressure')
                error.resource_snapshot = {'stage': stage, 'admitted': False,
                                           'available_memory_bytes': 131,
                                           'required_available_memory_bytes': 132}
                raise error
        return original(resources, stage=stage, wire_bytes=wire_bytes)

    monkeypatch.setattr(execution, '_admit_resources', fluctuating)
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed'
    assert result['resource_wait_count'] == 1
    assert all(row['state'] == 'completed' for row in result['branches'])
    assert result['allocation']['released'] is True
    assert all(row['cpu_affinity'] for row in result['branches'])
    assert set(result['allocation']['cpu_sets'][0]).isdisjoint(result['allocation']['cpu_sets'][1])


def test_memory_watchdog_stops_owned_workers_when_budget_is_exceeded(prepared_case, monkeypatch):
    monkeypatch.setattr('rt_response_solver.execution.sample_session_memory',
                        lambda sessions, snapshot_bytes=0: {
                            'accounted_bytes': 1025, 'process_bytes': 1025,
                            'source_snapshot_bytes': 0, 'method': 'synthetic_exceeded'})
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('measured worker memory' in error for error in result['errors'])
    assert result['memory_monitor']['sampled_peak_bytes'] == 1025
    assert result['allocation']['released'] is True
    assert result['cleanup'] == 'complete'


def test_full_and_reduced_families_share_one_two_branch_queue(prepared_case):
    _, create = prepared_case
    root, manifest, command = create(kpoint_mode='both')
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed'
    events = []
    for branch in manifest['branches']:
        events.append((float((root / 'control' / (branch['id'] + '.started')).read_text()), 1))
        events.append((float((root / 'control' / (branch['id'] + '.finished')).read_text()), -1))
    active = peak = 0
    for _, change in sorted(events):
        active += change
        peak = max(peak, active)
    assert len(manifest['branches']) == 4
    assert peak == 2
    assert {row['cpu_slot'] for row in result['branches']} == {0, 1}


def test_inflight_allocations_prevent_two_starts_using_the_same_free_memory(prepared_case, monkeypatch):
    from rt_response_solver import execution
    original = execution._admit_resources

    def only_one_branch_fits(resources, *, stage, wire_bytes=None):
        result = original(resources, stage=stage, wire_bytes=wire_bytes)
        if stage == 'before_branch':
            result['available_memory_bytes'] = 140  # One 132-byte fixture worker, never two.
        return result

    monkeypatch.setattr(execution, '_admit_resources', only_one_branch_fits)
    _, create = prepared_case
    root, manifest, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'completed_unassessed'
    assert result['resource_wait_count'] >= 1
    assert any(row.get('inflight_startup_bytes') == 132 and row['admitted'] is False
               for row in result['resource_checks'])
    first, second = manifest['branches']
    first_finish = float((root / 'control' / (first['id'] + '.finished')).read_text())
    second_start = float((root / 'control' / (second['id'] + '.started')).read_text())
    assert first_finish <= second_start


def test_sigterm_during_allocation_acquire_does_not_leak_reservation(prepared_case, monkeypatch):
    from rt_response_solver import runtime_resources

    def interrupted_cgroup(token, budget):
        os.kill(os.getpid(), signal.SIGTERM)
        return None, 'synthetic_signal_during_acquire'

    monkeypatch.setattr(runtime_resources, '_memory_cgroup', interrupted_cgroup)
    _, create = prepared_case
    root, _, command = create()
    result = execute(root, backend=command)
    assert result['state'] == 'interrupted'
    assert result['allocation']['released'] is True
    assert result['cleanup'] == 'complete'
    assert not (root / 'control' / 'producer.started').exists()
    registry = Path(os.environ['RT_RESPONSE_RESOURCE_REGISTRY']) / 'allocations.json'
    assert json.loads(registry.read_text()) == []
