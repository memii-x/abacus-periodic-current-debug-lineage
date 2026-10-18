"""Process-only mocks exercise coordination; no electronic calculation is run."""
import json
from pathlib import Path
import sys
import textwrap

import pytest

from rt_response_solver.execution import (
    BackendNotSupported, ExecutionError, Resources, execute, prepare, probe_backend, read_input,
)
from rt_response_solver.material import digest, read_material


@pytest.fixture
def prepared_case(tmp_path, monkeypatch):
    def coordination_bundle(tsv_path, metadata, *, berry_path, output_path):
        # Numerical parsing belongs to the separately tested native observation
        # adapter. These tests only check lifecycle and exact identity handoff.
        assert metadata['identity']['branch']['parent_snapshot_id'] == metadata['identity']['snapshot']
        assert metadata['identity']['physics'] != metadata['input_source_id']
        assert metadata['identity']['source']['commit'] == 'synthetic-no-source-commit'
        assert metadata['identity']['material']['atom_labels'] == ['Si1']
        assert metadata['acceptance']['evidence_kind'] == 'synthetic'
        assert metadata['conventions']['force'] == 'total_including_ionic_field'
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
               'direction_candidates': [{'name': 'yz', 'unit_cartesian_direction': [0, 0.6, 0.8]}],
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
        import pathlib
        import sys
        import time
        mode = sys.argv[1]
        if sys.argv[2] == '--rt-response-capabilities':
            print(json.dumps({'schema': 'abacus.rt-response.capabilities.v1',
                'native_memory': mode != 'unsupported',
                'worker_protocol': 'abacus.rt-response.worker.v1',
                'transport': 'posix_shm', 'layout_mode': 'same_full_bz',
                'backend_id': 'mock-process-only-not-ABACUS', 'cleanup': True,
                'source_commit': 'synthetic-no-source-commit',
                'evidence_kind': 'synthetic'}))
            raise SystemExit(0)
        request = dict(line.split('=', 1) for line in pathlib.Path(sys.argv[3]).read_text().splitlines())
        role = request['role']
        ready = pathlib.Path(request['ready_path'])
        release = pathlib.Path(request['release_path'])
        (ready.parent / (request['branch_id'] + '.started')).write_text(str(time.time()))
        if role == 'cleanup':
            (ready.parent / 'cleanup.confirmed').write_text('mock cleanup only')
        elif role == 'producer':
            if mode == 'producer-fail':
                raise SystemExit(7)
            content = {'schema': 'abacus.rt-response.ready.v1', 'status': 'ready',
                'snapshot_prefix': request['snapshot_prefix'], 'source_id': request['source_id'],
                'mpi_ranks': int(request['mpi_ranks']), 'snapshot_bytes_total': 1,
                'backend_id': 'mock-process-only-not-ABACUS',
                'layout_id': 'mock-layout-only'}
            if mode == 'wrong-identity':
                content['source_id'] = 'not-the-source'
            if mode == 'wrong-backend':
                content['backend_id'] = 'not-the-queried-backend'
            if mode == 'bad-size':
                content['snapshot_bytes_total'] = 999
            tmp = ready.with_suffix('.tmp')
            tmp.write_text(json.dumps(content))
            tmp.replace(ready)
            if mode == 'producer-crash':
                time.sleep(0.05)
                raise SystemExit(8)
            while not release.exists():
                time.sleep(0.01)
        else:
            if mode == 'branch-fail':
                raise SystemExit(9)
            time.sleep(0.15)
            if mode == 'native-fixture':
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

    def create(mode='success', output_name='run', backend_bound=True):
        command = [sys.executable, str(script), mode]
        result = prepare(plan_path, template, tmp_path / output_name, resources=resources,
                         backend=command if backend_bound else None, timeout_seconds=5)
        return tmp_path / output_name, result, command

    return template, create


def test_prepare_preserves_physics_and_continuous_profile(prepared_case):
    template, create = prepared_case
    original = (template / 'INPUT').read_bytes()
    root, manifest, _ = create(backend_bound=False)
    assert (template / 'INPUT').read_bytes() == original
    assert manifest['execution_layout'] == 'same_full_bz'
    assert manifest['k_reduction_enabled'] is False
    assert not (root / 'resources').exists()
    assert manifest['runtime']['processes_started'] == 0
    for branch in manifest['branches']:
        values = read_input(root / branch['cwd'] / 'INPUT')
        assert values['td_tstart'] == '1'
        assert values['td_tend'] == '4'
        assert values['td_erf_rate'] == '0.80000000000000004 0.80000000000000004'
        assert values['td_erf_t0'] == '3.25 3.25'
        assert values['td_vext_dire'] == '2 3'
        assert values['td_scf_thr'] == '1e-9'
        assert values['ecutwfc'] == '100'
        assert Path(values['pseudo_dir']).resolve() == template.resolve()
    assert not (root / 'control' / 'ready.json').exists()


@pytest.mark.parametrize('change,reason', [
    ('td_kpoint_symmetry 1', 'full-BZ'),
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
    assert (root / 'producer' / 'producer.stdout.log').exists()
    assert (root / 'producer' / 'cleanup.stdout.log').exists()
    analysis = json.loads((root / 'analysis.json').read_text())
    assert analysis['schema'] == 'abacus.rt-response.analysis.v1'
    assert len(analysis['pairs']) == 1
    assert analysis['pairs'][0]['fine'].endswith('d00_h00/observations.json')
    with pytest.raises(ExecutionError, match='already used'):
        execute(root, backend=command)


@pytest.mark.parametrize('mode', ['producer-fail', 'producer-crash', 'wrong-identity',
                                 'wrong-backend', 'bad-size', 'branch-fail', 'missing-output'])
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


def test_synthetic_native_process_to_real_parser_and_tensor_cli(prepared_case, monkeypatch, capsys):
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
    root, manifest, command = create('native-fixture')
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
    report_path = root / 'report.json'
    main(['analyze', str(root / result['analysis_manifest']), '--output', str(report_path)])
    report = json.loads(report_path.read_text())
    assert report['evidence_kind'] == 'synthetic'
    assert report['scientific_acceptance'] == 'unassessed'
    recovered = report['tensors']['bec']['symmetry_reconstructed_tensor']
    np.testing.assert_allclose(recovered, [np.eye(3) * 2.5], atol=1e-9)
    np.testing.assert_allclose(report['tensors']['epsilon_infinity'], np.eye(3) * 4.7, atol=1e-6)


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
