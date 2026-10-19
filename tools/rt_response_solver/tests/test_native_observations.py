import copy
import hashlib

import numpy as np
import pytest

from rt_response_solver.observations import bundle_from_native, field_profile_values, load_bundle
from response_fixtures import make_bundle


LATTICE = np.array([[4.0, 0, 0], [1.0, 3.0, 0], [0.5, 1.0, 5.0]])
QUANTA = LATTICE / np.linalg.norm(LATTICE, axis=1)[:, None] * np.array([0.2, 0.3, 0.4])[:, None]


def endpoint_fixture(path):
    times = np.arange(21) * 0.05
    bundle = make_bundle(0.05, force_time=times)
    metadata = copy.deepcopy(bundle.metadata)
    metadata['identity']['material']['lattice_A'] = LATTICE.tolist()
    prefix = ['electronic_step', 'time_fs', 'Ex_V_A', 'Ey_V_A', 'Ez_V_A',
              'Ax_ha', 'Ay_ha', 'Az_ha', 'energy_Ry', 'accepted_source_version']
    header = prefix + [f'F{axis}_{a}_eV_A' for a in range(2) for axis in 'xyz']
    fields = field_profile_values(metadata['identity']['field_profile'], times)
    rows = ['\t'.join(header)]
    for step, time in enumerate(times):
        values = [step, time, *fields[step], 0.1, 0.2, 0.3, -123.45, 17 + 3 * step,
                  *bundle.arrays['force_eV_A'][step].ravel()]
        rows.append('\t'.join(str(value) if isinstance(value, int) else f'{value:.17g}' for value in values))
    path.write_text('\n'.join(rows) + '\n')
    return metadata, times, bundle.arrays['force_eV_A']


def berry_fixture(path, times, fractional_step=(0.1, 0.04, -0.05)):
    fractional = np.array([0.45, -0.10, 0.20]) + times[:, None] * fractional_step
    raw_fractional = fractional - np.floor(fractional + 0.5)
    raw = raw_fractional @ QUANTA
    rows = []
    for step, time in enumerate(times):
        rows.append(f'RT_BERRY_SAMPLE electronic_step={step} time_fs={time:.15e} gdir=0 link_order=2')
        for index in range(3):
            rows.append(f'The calculated polarization direction is in R{index + 1} direction')
            vector = raw_fractional[step, index] * QUANTA[index]
            scalar = raw_fractional[step, index] * np.linalg.norm(QUANTA[index])
            values = ','.join(f'{v:.15e}' for v in vector)
            rows.append(f' P = {scalar:.15e} (mod {np.linalg.norm(QUANTA[index]):.15e}) ({values}) C/m^2')
        rows.append(' TOTAL CARTESIAN POLARIZATION (sum of R1/R2/R3 contributions; branch-dependent)')
        rows.append(' P_xyz = 999 999 999 e/bohr^2')
        rows.append(' P_xyz = ' + ' '.join(f'{v:.15e}' for v in raw[step]) + ' C/m^2')
    path.write_text('\n'.join(rows) + '\n')
    return fractional @ QUANTA, raw


def test_native_worker_force_only_bundle_retains_accepted_ids_and_raw(tmp_path):
    path = tmp_path / 'endpoints.tsv'
    metadata, times, forces = endpoint_fixture(path)
    output = tmp_path / 'observations.json'
    bundle_from_native(path, metadata, output_path=output)
    bundle = load_bundle(output)
    np.testing.assert_array_equal(bundle.arrays['force_time_fs'], times)
    np.testing.assert_array_equal(bundle.arrays['force_eV_A'], forces)
    assert 'polarization_C_m2' not in bundle.arrays
    assert bundle.metadata['native_endpoints']['accepted_source_version'][0] == 17
    assert bundle.metadata['native_endpoints']['accepted_source_version'][1] == 20
    assert len(bundle.metadata['native_endpoints']['sha256']) == 64
    assert bundle.metadata['acceptance']['evidence_kind'] == 'synthetic'


@pytest.mark.parametrize('damage', [None, 'undeclared', 'gap', 'bad-sha', 'counter-backward'])
def test_native_restart_counters_reset_only_at_declared_process_segments(tmp_path, damage):
    path = tmp_path / 'native-joined.tsv'
    metadata, _, _ = endpoint_fixture(path)
    rows = path.read_text().splitlines()
    for step in range(10, 21):
        row = rows[step + 1].split('\t')
        row[9] = str(step - 9)
        if damage == 'counter-backward' and step == 15:
            row[9] = '1'
        rows[step + 1] = '\t'.join(row)
    path.write_text('\n'.join(rows) + '\n')
    source_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    segments = [{'first_step': 0, 'last_step': 9, 'native_path': str(path), 'native_sha256': source_hash},
                {'first_step': 10, 'last_step': 20, 'native_path': str(path), 'native_sha256': source_hash}]
    metadata['execution'] = {'continuation': {'native_rebuild': True}, 'native_counter_segments': segments}
    if damage == 'undeclared':
        del metadata['execution']['continuation']
    elif damage == 'gap':
        segments[1]['first_step'] = 11
    elif damage == 'bad-sha':
        segments[0]['native_sha256'] = 'not-a-hash'
    if damage is not None:
        with pytest.raises(ValueError, match='counter|segment|native-rebuild'):
            bundle_from_native(path, metadata)
    else:
        bundle = bundle_from_native(path, metadata)
        assert bundle.metadata['native_endpoints']['accepted_source_version'][10] == 1
        assert bundle.metadata['native_endpoints']['accepted_source_version'][9] == 44
        assert bundle.metadata['native_endpoints']['native_counter_segments'] == segments
        assert 'original_native_values' in bundle.metadata['native_endpoints']['accepted_source_version_scope']


def test_native_berry_unwraps_in_skew_lattice_quanta_and_preserves_raw(tmp_path):
    path, berry = tmp_path / 'endpoints.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = endpoint_fixture(path)
    expected, raw = berry_fixture(berry, times)
    bundle = bundle_from_native(path, metadata, berry)
    np.testing.assert_allclose(bundle.arrays['polarization_C_m2'], expected, atol=2e-15)
    np.testing.assert_allclose(bundle.arrays['polarization_native_C_m2'], raw, atol=2e-15)
    np.testing.assert_allclose(bundle.arrays['polarization_quantum_C_m2'], QUANTA, atol=2e-15)
    assert bundle.arrays['polarization_branch_shift'][-1, 0] == 1
    assert bundle.metadata['native_berry']['continuity_does_not_certify_sampling_sufficient']
    assert bundle.metadata['native_berry']['link_order'] == 2


@pytest.mark.parametrize('error', ['unit', 'time', 'source', 'source_zero', 'step', 'truncated'])
def test_native_endpoint_version_clock_and_shape_rejections(tmp_path, error):
    path = tmp_path / 'endpoints.tsv'
    metadata, _, _ = endpoint_fixture(path)
    rows = path.read_text().splitlines()
    row = rows[2].split('\t')
    if error == 'unit':
        rows[0] = rows[0].replace('Fx_0_eV_A', 'Fx_0_Ry_bohr')
    elif error == 'time':
        row[1] = '0.06'
        rows[2] = '\t'.join(row)
    elif error == 'source':
        row[9] = '17'
        rows[2] = '\t'.join(row)
    elif error == 'source_zero':
        first = rows[1].split('\t')
        first[9] = '0'
        rows[1] = '\t'.join(first)
    elif error == 'step':
        row[0] = '2'
        rows[2] = '\t'.join(row)
    else:
        rows[2] = '\t'.join(row[:-1])
    path.write_text('\n'.join(rows))
    with pytest.raises(ValueError):
        bundle_from_native(path, metadata)


@pytest.mark.parametrize('error', ['empty', 'partial', 'gdir', 'no_quantum', 'quantum_change', 'clock', 'duplicate'])
def test_incomplete_or_incompatible_native_berry_is_never_substituted(tmp_path, error):
    path, berry = tmp_path / 'endpoints.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = endpoint_fixture(path)
    berry_fixture(berry, times)
    text = berry.read_text()
    if error == 'empty':
        text = ''
    elif error == 'partial':
        text = text[:text.rfind(' P_xyz =')]
    elif error == 'gdir':
        text = text.replace('gdir=0', 'gdir=2')
    elif error == 'no_quantum':
        text = '\n'.join(line for line in text.splitlines() if '(mod ' not in line)
    elif error == 'quantum_change':
        index = text.rfind('(mod ')
        text = text[:index] + text[index:].replace('(mod 4.000000000000000e-01)', '(mod 4.100000000000000e-01)', 1)
    elif error == 'clock':
        text = text.replace('time_fs=5.000000000000000e-02', 'time_fs=6.000000000000000e-02')
    else:
        text += text[:text.index('RT_BERRY_SAMPLE electronic_step=1')]
    berry.write_text(text)
    with pytest.raises(ValueError):
        bundle_from_native(path, metadata, berry)


def test_large_unresolved_fractional_increment_and_missing_lattice_fail(tmp_path):
    path, berry = tmp_path / 'endpoints.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = endpoint_fixture(path)
    berry_fixture(berry, times, fractional_step=(6.0, 0.04, -0.05))
    with pytest.raises(ValueError, match='continuity unresolved'):
        bundle_from_native(path, metadata, berry)
    metadata['identity']['material'].pop('lattice_A')
    with pytest.raises(ValueError, match='lattice_A'):
        bundle_from_native(path, metadata, berry)


def sampled_endpoint_fixture(path, selected=(0, 10, 20)):
    metadata, times, forces = endpoint_fixture(path)
    metadata['execution'] = {
        'requested_propagation_steps': len(times) - 1,
        'sampling': {'schema': 'abacus.rt-response.sampling.v1', 'mode': 'segmented',
                     'electronic_steps': list(selected), 'time_fs': times[list(selected)].tolist(),
                     'time_tolerance_fs': 1e-9,
                     'stages': {name: {'electronic_steps': list(indices),
                                       'time_fs': times[list(indices)].tolist(),
                                       'requested_points': len(indices), 'actual_points': len(indices)}
                                for name, indices in (('initial', selected[:1]),
                                                      ('middle', selected), ('late', selected[-1:]))}}}
    rows = [row.split('\t') for row in path.read_text().splitlines()]
    rows[0].insert(10, 'force_sampled')
    for step, row in enumerate(rows[1:]):
        observed = step in selected
        forces_row = row[10:] if observed else [''] * (len(row) - 10)
        rows[step + 1] = row[:10] + [str(int(observed))] + forces_row
    path.write_text('\n'.join('\t'.join(row) for row in rows) + '\n')
    return metadata, times, forces


def test_sampled_force_preserves_dense_completion_clock_and_real_samples(tmp_path):
    path = tmp_path / 'sampled.tsv'
    metadata, times, forces = sampled_endpoint_fixture(path)
    output = tmp_path / 'sampled.json'
    bundle_from_native(path, metadata, output_path=output)
    bundle = load_bundle(output)
    np.testing.assert_array_equal(bundle.arrays['field_time_fs'], times)
    np.testing.assert_array_equal(bundle.arrays['force_time_fs'], times[[0, 10, 20]])
    np.testing.assert_array_equal(bundle.arrays['force_eV_A'], forces[[0, 10, 20]])
    assert bundle.metadata['native_endpoints']['electronic_step'] == list(range(21))
    assert bundle.metadata['native_endpoints']['force_electronic_step'] == [0, 10, 20]
    assert bundle.metadata['native_endpoints']['format'] == 'abacus.rt-response.endpoints.v2'


@pytest.mark.parametrize('kind', ['missing_contract', 'legacy_format', 'extra_sample',
                                 'fabricated_zero', 'empty_observed', 'invalid_flag',
                                 'missing_clock', 'wrong_time', 'wrong_final'])
def test_sampled_force_requires_explicit_complete_and_matching_inventory(tmp_path, kind):
    path = tmp_path / 'sampled.tsv'
    selected = (0, 10, 19) if kind == 'wrong_final' else (0, 10, 20)
    metadata, _, _ = sampled_endpoint_fixture(path, selected)
    rows = [row.split('\t') for row in path.read_text().splitlines()]
    if kind == 'missing_contract':
        metadata['execution'].pop('sampling')
    elif kind == 'legacy_format':
        endpoint_fixture(path)
        rows = [row.split('\t') for row in path.read_text().splitlines()]
    elif kind == 'extra_sample':
        rows[2][10] = '1'
        rows[2][11:] = ['0'] * 6
    elif kind == 'fabricated_zero':
        rows[2][11] = '0'
    elif kind == 'empty_observed':
        rows[1][11] = ''
    elif kind == 'invalid_flag':
        rows[2][10] = 'false'
    elif kind == 'missing_clock':
        rows.pop(2)
    elif kind == 'wrong_time':
        metadata['execution']['sampling']['time_fs'][1] += 0.01
    path.write_text('\n'.join('\t'.join(row) for row in rows) + '\n')
    with pytest.raises(ValueError):
        bundle_from_native(path, metadata)


@pytest.mark.parametrize('steps', [[0, 20], [0, 10, 10, 20], [0, True, 20],
                                  [0, 10.0, 20], [0, -1, 20], [1, 10, 20]])
def test_invalid_declared_sample_indices_are_rejected(tmp_path, steps):
    path = tmp_path / 'sampled.tsv'
    metadata, _, _ = sampled_endpoint_fixture(path)
    metadata['execution']['sampling']['electronic_steps'] = steps
    with pytest.raises(ValueError):
        bundle_from_native(path, metadata)


def test_dense_berry_unwrap_precedes_sparse_observation_selection(tmp_path):
    path, berry = tmp_path / 'sampled.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = sampled_endpoint_fixture(path)
    # Sparse endpoints differ by more than one quantum. Their branch cannot
    # be inferred by unwrapping the decimated values; native dense tracking is essential.
    expected, raw = berry_fixture(berry, times, fractional_step=(2.4, 0.04, -0.05))
    bundle = bundle_from_native(path, metadata, berry)
    np.testing.assert_allclose(bundle.arrays['polarization_time_fs'], times[[0, 10, 20]])
    np.testing.assert_allclose(bundle.arrays['polarization_C_m2'], expected[[0, 10, 20]], atol=2e-15)
    np.testing.assert_allclose(bundle.arrays['polarization_native_C_m2'], raw[[0, 10, 20]], atol=2e-15)
    assert bundle.arrays['polarization_branch_shift'][-1, 0] == 3
    assert bundle.metadata['native_berry']['electronic_step'] == list(range(21))
    assert bundle.metadata['native_berry']['observation_electronic_step'] == [0, 10, 20]
    assert bundle.metadata['native_berry']['tracking_sample_count'] == 21
    assert bundle.metadata['native_berry']['native_berry_evaluation_reduced'] is False


def test_sampled_polarization_rejects_missing_native_tracking_point(tmp_path):
    path, berry = tmp_path / 'sampled.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = sampled_endpoint_fixture(path)
    berry_fixture(berry, times)
    records = berry.read_text().split('RT_BERRY_SAMPLE')
    berry.write_text('RT_BERRY_SAMPLE'.join(records[:2] + records[3:]))
    with pytest.raises(ValueError, match='every native Berry endpoint'):
        bundle_from_native(path, metadata, berry)


@pytest.mark.parametrize('rate,jump_count', [(0.01, 0), (0.1, 1)])
def test_window_berry_computes_only_selected_samples_and_records_branch_candidates(tmp_path, rate, jump_count):
    path, berry = tmp_path / 'sampled.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = sampled_endpoint_fixture(path)
    metadata['execution']['sampling']['berry_evaluation'] = 'explicit_berry_steps_v1'
    expected, raw = berry_fixture(berry, times, fractional_step=(rate, 0.04, -0.05))
    records = berry.read_text().split('RT_BERRY_SAMPLE')[1:]
    berry.write_text(''.join('RT_BERRY_SAMPLE' + records[i] for i in (0, 10, 20)))
    bundle = bundle_from_native(path, metadata, berry)
    np.testing.assert_allclose(bundle.arrays['polarization_C_m2'], expected[[0, 10, 20]], atol=2e-15)
    np.testing.assert_allclose(bundle.arrays['polarization_native_C_m2'], raw[[0, 10, 20]], atol=2e-15)
    info = bundle.metadata['native_berry']
    assert info['native_berry_evaluation_reduced'] is True
    assert info['tracking_sample_count'] == 3
    diagnostics = info['branch_diagnostics']
    assert diagnostics['integer_jump_candidate_count'] == jump_count
    assert diagnostics['unobserved_integer_transport_excluded'] is False
    assert diagnostics['intervals'][0]['unsampled_steps'] == 9
    assert diagnostics['field_shape_correction_applied'] is False


def test_window_berry_rejects_dense_output_or_missing_selected_endpoint(tmp_path):
    path, berry = tmp_path / 'sampled.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = sampled_endpoint_fixture(path)
    metadata['execution']['sampling']['berry_evaluation'] = 'explicit_berry_steps_v1'
    berry_fixture(berry, times)
    records = berry.read_text().split('RT_BERRY_SAMPLE')[1:]
    for indices in (range(21), (0, 20)):
        berry.write_text(''.join('RT_BERRY_SAMPLE' + records[i] for i in indices))
        with pytest.raises(ValueError, match='exactly match'):
            bundle_from_native(path, metadata, berry)


def test_window_berry_large_residual_is_not_repaired_by_shape(tmp_path):
    path, berry = tmp_path / 'sampled.tsv', tmp_path / 'berry_pol.log'
    metadata, times, _ = sampled_endpoint_fixture(path)
    metadata['execution']['sampling']['berry_evaluation'] = 'explicit_berry_steps_v1'
    berry_fixture(berry, times, fractional_step=(0.7, 0, 0))
    records = berry.read_text().split('RT_BERRY_SAMPLE')[1:]
    berry.write_text(''.join('RT_BERRY_SAMPLE' + records[i] for i in (0, 10, 20)))
    with pytest.raises(ValueError, match='continuity unresolved'):
        bundle_from_native(path, metadata, berry)
