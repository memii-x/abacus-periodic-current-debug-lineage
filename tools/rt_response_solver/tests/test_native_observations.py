import copy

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
