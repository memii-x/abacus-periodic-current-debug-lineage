import json

import numpy as np

from rt_response_solver.bec_output import finalize_bec
from rt_response_solver.material import Material
from rt_response_solver.postprocessing import estimator_for_sampling, postprocess_completed


def test_postprocessing_failure_does_not_relabel_completed_native_runs(tmp_path):
    manifest = tmp_path / 'analysis.json'
    manifest.write_text(json.dumps({'schema': 'unsupported'}))
    state = {'state': 'completed_unassessed', 'cleanup': 'complete',
             'analysis_manifests': {'field_subgroup': manifest.name}, 'branches': [{'state': 'completed'}]}
    postprocess_completed(tmp_path, state)
    assert state['state'] == 'completed_unassessed'
    assert state['branches'] == [{'state': 'completed'}]
    assert state['postprocessing']['state'] == 'failed'
    assert state['postprocessing']['modes']['field_subgroup']['error_type'] == 'ValueError'


def test_no_postprocessing_before_native_cleanup(tmp_path):
    state = {'state': 'completed_unassessed', 'cleanup': 'pending'}
    postprocess_completed(tmp_path, state)
    assert 'postprocessing' not in state


def test_successful_postprocessing_exports_all_modes_and_keeps_native_state(tmp_path, monkeypatch):
    material = Material(np.eye(3), [[0, 0, 0]], ['Si'], ['Si1'], {})
    orbits = [{'indices': [0], 'basis': np.eye(9).reshape(1, 3, 3, 9)}]
    tensors = {'identity': {'fixture': 'synthetic'},
               'bec': {'symmetry_reconstructed_tensor': [np.eye(3).tolist()]}}
    finalize_bec(tensors, material, orbits, 'uniform')
    report = {'tensors': tensors}
    monkeypatch.setattr('rt_response_solver.postprocessing.analyze_manifest', lambda path: report)
    state = {'state': 'completed_unassessed', 'cleanup': 'complete',
             'analysis_manifests': {'full_bz': 'a.json', 'field_subgroup': 'b.json'}}
    postprocess_completed(tmp_path, state)
    assert state['state'] == 'completed_unassessed'
    assert state['postprocessing']['state'] == 'completed_unassessed'
    for mode in ('full_bz', 'field_subgroup'):
        output = tmp_path / ('response-' + mode)
        assert (output / 'BEC.dat').exists()
        assert (output / 'BEC.raw.dat').exists()
        written = json.loads((output / 'report.json').read_text())
        assert written['tensors']['bec']['asr']['method'] == 'uniform'
    # Repeating a call cannot overwrite the earlier products or relabel native success.
    postprocess_completed(tmp_path, state)
    assert state['state'] == 'completed_unassessed'
    assert state['postprocessing']['state'] == 'failed'


def test_sampling_selection_requires_disjoint_initial_and_bracketed_center():
    contract = {'t0_fs': 1.8, 'stages': {
        'initial': {'time_fs': [0.0, 0.1, 0.2]},
        'middle': {'points_before_t0': 2, 'points_after_t0': 2}}}
    assert estimator_for_sampling([contract, contract]) == 'reflected_constant'
    contract['t0_fs'] = 0.1
    assert estimator_for_sampling([contract]) == 'trajectory_field_fit'
    assert estimator_for_sampling([{}]) == 'trajectory_field_fit'
