"""Synthetic checkpoint recovery, single clocks and force-only sparse sampling."""
import copy
import csv
import io
import json
from pathlib import Path
import sys

import pytest

from rt_response_solver import execution as E
from rt_response_solver.checkpoint import CheckpointError, identity
from rt_response_solver.continuation import continuation_sampling, prepare_continuation, trajectory_contract
from rt_response_solver.material import digest
from rt_response_solver.observations import bundle_from_native
from rt_response_solver.recovery import prepare_recovery
from rt_response_solver.sweep import validate_sweep
import test_checkpoint as C
from test_execution import prepared_case


def dense_native(root, manifest, branch, start=0):
    """Native-shaped synthetic bytes, not a material calculation."""
    original = C.write_native
    if hasattr(original, '_original'):
        original = original._original
    dense = copy.deepcopy(branch)
    steps = list(range(branch['propagation_steps'] + 1))
    dense['sampling']['electronic_steps'] = steps
    output, layout = original(root, manifest, dense, start)
    rows = list(csv.reader(io.StringIO(output.read_text()), delimiter='\t'))
    selected = set(branch['sampling']['electronic_steps'])
    for row in rows[1:]:
        if int(row[0]) not in selected:
            row[10] = '0'
            row[11:] = ['', '', '']
    with output.open('w', newline='') as stream:
        csv.writer(stream, delimiter='\t', lineterminator='\n').writerows(rows)
    layout.update(requested_mode='field_subgroup', effective_mode='field_subgroup',
                  branch_layout_id='synthetic-reduced-layout', representative_k_count_spin_free=4,
                  identity_map=False, reduction_active=True)
    layout['native_map'].update(full_to_representative=[0,1,2,3,0,1,2,3],
        representative_full_indices=[0,1,2,3], representative_reciprocal_shifts=[[0,0,0]]*4,
        star_sizes=[2]*4, member_operations=[0]*4+[1]*4, permitted_operations=[0,1])
    if start:
        layout['snapshot_layout_id'] = 'synthetic-reduced-layout'
        layout['import_validation'] = {'checked':False, **{k:None for k in
            ['dmk_relative','dmr_relative','weight_relative','overlap_relative','generator_relative']}}
    else:
        layout['import_validation'] = {'checked':True,'tolerance':1e-8, **{k:0. for k in
            ['dmk_relative','dmr_relative','weight_relative','overlap_relative','generator_relative']}}
    E._json(Path(str(output)+'.layout.json'), layout)
    suffix = E.read_input(root / branch['cwd'] / 'INPUT')['suffix']
    current = root / branch['cwd'] / ('OUT.'+suffix) / 'current_tot.txt'
    current.write_text(''.join(f'{s+1} 0 0 {s*1e-8}\n' for s in range(start,branch['propagation_steps']+1)))
    return output, layout


@pytest.fixture
def sweep_parent(prepared_case, monkeypatch):
    template, _ = prepared_case
    inp = template/'INPUT'
    inp.write_text(inp.read_text().replace('td_erf_t0 3.25','td_erf_t0 0.1'))
    plan_path = template.parent/'plan.json'
    plan = json.loads(plan_path.read_text())
    plan.update(timesteps_fs=[.05],duration_fs=.2,targets=['bec','epsilon'])
    case = {'name':'yz','amplitude_V_A':1e-5,'unit_cartesian_direction':[0.,.6,.8]}
    plan['trajectory_sweep'] = {'kind':'signed_amplitude_single_timestep_v1','cases':[case]}
    plan['direction_candidates'][0].update(case)
    plan['timestep_contract'] = validate_sweep(plan)
    plan['plan_id'] = digest({k:v for k,v in plan.items() if k!='plan_id'})
    E._json(plan_path,plan)
    monkeypatch.setattr(E,'probe_backend',lambda command:copy.deepcopy(C.CAPABILITY))
    monkeypatch.setattr(E,'_save_bundle',lambda tsv,metadata,**kw:bundle_from_native(tsv,metadata,**kw))
    root = template.parent/'single-parent'
    manifest = E.prepare(plan_path,template,root,backend=[sys.executable],kpoint_mode='field_subgroup',checkpoint_final=True)
    manifest['sampling'] = {'mode':'segmented','force_interval_fs':.1,'current_interval_fs':.05,'berry_interval_fs':.05}
    _, schedules = continuation_sampling(manifest,None,trajectory_contract(plan,.2))
    branch = manifest['branches'][0]
    branch['sampling'] = schedules[0]
    manifest['prepared_id'] = digest({k:v for k,v in manifest.items() if k!='prepared_id'})
    E._json(root/'prepared.json',manifest)
    state = {'schema':'abacus.rt-response.execution.v2','prepared_id':manifest['prepared_id'],
        'source_id':manifest['source_id'],'capabilities':copy.deepcopy(C.CAPABILITY),
        'backend_command':[sys.executable],'binary_sha256':E.file_sha256(sys.executable),
        'state':'failed','cleanup':'complete','branches':[],
        'snapshot':{'layout_id':'synthetic-full-layout','full_k_count_spin_free':8}}
    output, layout = dense_native(root,manifest,branch)
    record = {'id':branch['id'],'state':'failed','native_layout':layout,
        'native_layout_path':str(output.relative_to(root))+'.layout.json',
        'native_layout_sha256':E.file_sha256(Path(str(output)+'.layout.json')),
        'native_map_sha256':digest(layout['native_map']),
        'native_observations':output.relative_to(root).as_posix(),'native_observations_sha256':E.file_sha256(output)}
    saved = root/branch['cwd']/'native-restart-step2'
    expected = identity(manifest,{**branch,'propagation_steps':2},C.CAPABILITY,E.file_sha256(sys.executable),
                        E.read_input(root/branch['cwd']/'INPUT'),layout)
    C.write_checkpoint(saved,expected)
    state['branches']=[record]
    E._json(root/'control/execution.json',state)
    return root,manifest,state,saved


def test_single_clock_and_uniform_sampling_extend_without_decimation(sweep_parent):
    _, parent, _, _ = sweep_parent
    contract = trajectory_contract(parent['plan'],.4)
    assert contract['propagation_steps']==[8]
    options,schedules=continuation_sampling(parent,None,contract)
    assert schedules[0]['electronic_steps']==[0,2,4,6,8]
    assert 'berry_evaluation' not in schedules[0]
    assert options['berry_interval_fs']==.05


def test_failed_reduced_parent_recovers_immutable_prefix(sweep_parent):
    root,parent,state,saved=sweep_parent
    before=(root/'control/execution.json').read_bytes()
    child=root.parent/'recovered'
    result=prepare_recovery(root,child,parent['branches'][0]['id'],saved,parent_stopped=True)
    branch=result['branches'][0]
    assert branch['continuation']['resume_step']==2 and branch['propagation_steps']==4
    assert result['producer']['skipped_for_continuation']
    assert result['continuation']['parent_recorded_state']=='failed'
    assert (root/'control/execution.json').read_bytes()==before
    assert len((child/'recovery-prefix/observations.tsv').read_text().splitlines())==4
    assert len((child/'recovery-prefix/current_tot.txt').read_text().splitlines())==3
    assert branch['continuation']['native_restart']['identity']['native_k_count']==4


@pytest.mark.parametrize('damage',['unconfirmed','missing-marker','mpi','input','map'])
def test_recovery_rejects_invalid_identity_before_launch(sweep_parent,damage):
    root,parent,_,saved=sweep_parent
    branch=parent['branches'][0]
    if damage=='missing-marker': (saved/'response_restart.complete').unlink()
    if damage=='mpi':
        marker=saved/'response_restart.complete'
        marker.write_text(marker.read_text().replace('mpi_ranks=1','mpi_ranks=2'))
    if damage=='input': (root/branch['cwd']/'INPUT').write_text('changed bytes')
    if damage=='map':
        path=root/branch['cwd']/'observations.tsv.layout.json'
        layout=json.loads(path.read_text());layout['native_map']['star_sizes']=[1]*4;E._json(path,layout)
    child=root.parent/'rejected'
    with pytest.raises((ValueError,E.ExecutionError)):
        prepare_recovery(root,child,branch['id'],saved,parent_stopped=damage!='unconfirmed')
    assert not child.exists()


def test_recovery_executes_only_branch_and_keeps_dense_jp(sweep_parent,monkeypatch):
    root,parent,_,saved=sweep_parent
    child=root.parent/'recovered-execute'
    manifest=prepare_recovery(root,child,parent['branches'][0]['id'],saved,parent_stopped=True)
    original=C.write_native
    dense_native._original=original
    def writer(*args,**kwargs):
        return dense_native(*args,**kwargs)
    writer._original=original
    monkeypatch.setattr(C,'write_native',writer)
    roles=C._stub_execution(monkeypatch,child,manifest)
    result=E.execute(child)
    assert result['state']=='completed_unassessed',result['errors']
    assert roles==['branch'] and result['scf_count']==0
    assert result['cleanup']=='complete'
    record=result['branches'][0]
    assert record['native_layout']['representative_k_count_spin_free']==4
    assert len((child/record['native_current_merged']).read_text().splitlines())==5
    assert 'current' in record['continuation_boundary']


def test_completed_single_clock_continuation_preserves_uniform_force(sweep_parent,monkeypatch):
    root,parent,state,_=sweep_parent
    branch=parent['branches'][0]
    record=state['branches'][0]
    record.update(state='completed',exit_code=0)
    E._collect_observations(root,parent,branch,state,record)
    saved=root/branch['cwd']/'native-restart'
    expected=identity(parent,branch,C.CAPABILITY,E.file_sha256(sys.executable),
                      E.read_input(root/branch['cwd']/'INPUT'),record['native_layout'])
    C.write_checkpoint(saved,expected)
    E._record_checkpoint(root,parent,branch,state,record)
    state.update(state='completed_unassessed',cleanup='complete')
    E._json(root/'control/execution.json',state)
    child=root.parent/'extended-single'
    manifest=prepare_continuation(root,child,.4)
    assert manifest['branches'][0]['sampling']['electronic_steps']==[0,2,4,6,8]
    assert 'berry_evaluation' not in manifest['branches'][0]['sampling']
    original=C.write_native
    def writer(*args,**kwargs):return dense_native(*args,**kwargs)
    writer._original=original
    monkeypatch.setattr(C,'write_native',writer)
    roles=C._stub_execution(monkeypatch,child,manifest)
    result=E.execute(child)
    assert result['state']=='completed_unassessed',result['errors']
    assert roles==['branch'] and result['scf_count']==0


def test_incomplete_tail_after_checkpoint_is_ignored_not_deleted(sweep_parent):
    root,parent,_,saved=sweep_parent
    source=root/parent['branches'][0]['cwd']/'observations.tsv'
    with source.open('a') as stream:stream.write('5\ttruncated-live-tail')
    before=source.read_bytes()
    child=root.parent/'tail-preserved'
    prepare_recovery(root,child,parent['branches'][0]['id'],saved,parent_stopped=True)
    assert source.read_bytes()==before
    assert 'truncated-live-tail' not in (child/'recovery-prefix/observations.tsv').read_text()


def explicit_schedule_parent(parent):
    """Initial endpoints, a checkpoint, and a late window on one native clock."""
    parent = copy.deepcopy(parent)
    parent['sampling'] = {'mode': 'segmented', 'schedule_policy': 'preserve_explicit'}
    schedule = parent['branches'][0]['sampling']
    schedule['electronic_steps'] = [0, 1, 2, 4]
    schedule['time_fs'] = [0., .05, .1, .2]
    schedule['berry_evaluation'] = 'explicit_berry_steps_v1'
    for name, steps in [('initial', [0, 1]), ('middle', [2]), ('late', [4])]:
        schedule['stages'][name] = {'electronic_steps': steps, 'time_fs': [s*.05 for s in steps],
                                  'requested_points': len(steps), 'actual_points': len(steps)}
    return parent


def test_explicit_recovery_preserves_sparse_berry_and_checkpoint_clock(sweep_parent):
    root, parent, state, saved = sweep_parent
    parent = explicit_schedule_parent(parent)
    parent['prepared_id'] = digest({k:v for k,v in parent.items() if k != 'prepared_id'})
    E._json(root/'prepared.json', parent)
    state['prepared_id'] = parent['prepared_id']
    E._json(root/'control/execution.json', state)
    before = (root/'prepared.json').read_bytes()
    child = root.parent/'sparse-window-recovery'
    result = prepare_recovery(root, child, parent['branches'][0]['id'], saved, parent_stopped=True)
    branch = result['branches'][0]
    assert branch['sampling'] == parent['branches'][0]['sampling']
    request = E._worker_request_text(child/'control/branch.request', result, 'branch', branch)
    assert 'force_sample_steps=0,1,2,4\n' in request
    assert 'berry_sample_on_force_steps=1\n' in request
    assert branch['continuation']['resume_step'] == 2
    assert result['producer']['skipped_for_continuation']
    assert (root/'prepared.json').read_bytes() == before


@pytest.mark.parametrize('damage', ['extension', 'invalid-clock', 'different-branches', 'options'])
def test_explicit_recovery_rejects_schedule_drift(sweep_parent, damage):
    _, parent, _, _ = sweep_parent
    parent = explicit_schedule_parent(parent)
    contract = trajectory_contract(parent['plan'], .2)
    if damage == 'extension':
        contract = trajectory_contract(parent['plan'], .4)
    elif damage == 'invalid-clock':
        parent['branches'][0]['sampling']['time_fs'][1] = .06
    elif damage == 'different-branches':
        other = copy.deepcopy(parent['branches'][0])
        other['sampling'].pop('berry_evaluation')
        parent['branches'].append(other)
    else:
        parent['sampling']['unexpected'] = True
    with pytest.raises(CheckpointError):
        continuation_sampling(parent, None, contract)
