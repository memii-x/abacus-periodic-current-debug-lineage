"""Postprocess completed runs only after native workers and resources are released."""
import json
import time
from pathlib import Path

from .bec_output import export_bec
from .estimator import analyze_manifest


def estimator_for_sampling(contracts):
    for sampling in contracts:
        stages = sampling.get('stages', {})
        initial = stages.get('initial', {}).get('time_fs', [])
        middle = stages.get('middle', {})
        center = sampling.get('t0_fs')
        if (center is None or len(initial) < 2 or max(initial) >= center
                or middle.get('points_before_t0', 0) < 1 or middle.get('points_after_t0', 0) < 1):
            return 'trajectory_field_fit'
    return 'reflected_constant' if contracts else 'trajectory_field_fit'


def postprocess_completed(root, state):
    if state.get('state') != 'completed_unassessed' or state.get('cleanup') != 'complete':
        return
    root = Path(root)
    started = time.monotonic()
    records = {}
    for mode, manifest in state.get('analysis_manifests', {}).items():
        destination = root / ('response-' + mode)
        record = {'manifest': manifest, 'directory': str(destination)}
        try:
            report = analyze_manifest(root / manifest)
            if 'bec' in report.get('tensors', {}):
                report['bec_output'] = export_bec(report, destination)
            else:
                destination.mkdir(parents=True, exist_ok=False)
            path = destination / 'report.json'
            path.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')
            record.update(state='completed_unassessed', report=str(path))
        except Exception as error:
            # A postprocessing failure must not relabel completed native trajectories.
            record.update(state='failed', error=str(error), error_type=type(error).__name__)
        records[mode] = record
    complete = bool(records) and all(row['state'] == 'completed_unassessed' for row in records.values())
    state['postprocessing'] = {'state': 'completed_unassessed' if complete else 'failed',
                               'modes': records, 'elapsed_seconds': time.monotonic() - started,
                               'scientific_acceptance': 'unassessed'}
