"""Small explicit entry points; planning and analysis never launch an electronic run."""
import argparse
import json
from pathlib import Path
from .material import read_material
from .grid import grid_from_kspacing, read_kpt
from .symmetry import inspect
from .planner import plan
from .execution import ExecutionError, Resources, execute, explain, prepare, read_input
from .continuation import prepare_continuation


def write_json(path, result):
    text = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + '\n'
    if path is None:
        print(text, end='')
    else:
        Path(path).write_text(text, encoding='utf-8')


def main(argv=None):
    parser = argparse.ArgumentParser(prog='rt-response')
    commands = parser.add_subparsers(dest='command', required=True)
    view = commands.add_parser('inspect', help='inspect original-cell symmetry; no SCF')
    view.add_argument('structure', type=Path)
    view.add_argument('--tolerance', type=float, default=1e-6)
    view.add_argument('--output', type=Path)
    planning = commands.add_parser('plan', help='joint tensor/k-mesh plan; no SCF')
    planning.add_argument('structure', type=Path)
    planning.add_argument('--kpt', type=Path, help='explicit KPT; required when INPUT kspacing is not supplied')
    planning.add_argument('--input', dest='input_path', type=Path,
                          help='RT/material INPUT carrying kspacing; replaces --kpt as the mesh source')
    planning.add_argument('--targets', default='bec,epsilon')
    planning.add_argument('--duration-fs', type=float, default=6.5)
    planning.add_argument('--timesteps-fs', type=float, nargs=2, default=(0.05, 0.10))
    planning.add_argument('--condition-limit', type=float, default=10.0)
    planning.add_argument('--tolerance', type=float, default=1e-6)
    planning.add_argument('--amplitude-v-a', type=float, default=5e-5)
    planning.add_argument('--output', type=Path)
    explaining = commands.add_parser('explain', help='review a plan or prepared manifest; no SCF')
    explaining.add_argument('artifact', type=Path)
    explaining.add_argument('--output', type=Path)
    preparing = commands.add_parser('prepare', help='stage isolated native-memory inputs; no SCF/RT')
    preparing.add_argument('plan', type=Path)
    preparing.add_argument('--template-dir', type=Path, required=True)
    preparing.add_argument('--output-dir', type=Path, required=True)
    preparing.add_argument('--backend', type=Path, help='optional capability query only')
    preparing.add_argument('--kpoint-mode', choices=('full_bz', 'field_subgroup', 'both'),
                           default='field_subgroup', help='branch layout; producer always uses full_bz')
    preparing.add_argument('--mpi-ranks', type=int, default=1)
    preparing.add_argument('--omp-threads', type=int, default=1)
    preparing.add_argument('--producer-mpi-ranks', type=int, default=0,
                           help='producer MPI ranks; 0 inherits branch ranks, other layouts unsupported')
    preparing.add_argument('--producer-omp-threads', type=int, default=0,
                           help='transient producer OpenMP threads; 0 inherits branch threads')
    preparing.add_argument('--cpu-budget', type=int, default=12)
    preparing.add_argument('--allocation-scope', choices=('local', 'single-node'), default='local',
                           help='resource envelope: local default is 12 CPUs; single-node permits a verified 64-core node')
    preparing.add_argument('--max-concurrent', type=int, default=Resources().max_concurrent,
                           help='global upper bound across all directions and timesteps (default: 2)')
    preparing.add_argument('--memory-budget-mib', type=int, default=Resources().memory_budget_bytes // 1024**2,
                           help='configured whole-run memory budget for the sealed snapshot and branches (default: 18432 MiB)')
    preparing.add_argument('--snapshot-rank-mib', type=int, default=512)
    preparing.add_argument('--branch-memory-mib', type=int, default=4096,
                           help='estimated total private solver memory per producer/branch MPI group')
    preparing.add_argument('--launcher-arg', action='append', default=[],
                           help='repeat for launcher tokens; use --launcher-arg=-n for dash tokens')
    preparing.add_argument('--timeout-seconds', type=int, default=3600,
                           help='total deadline for SCF, resource waits and every queued trajectory')
    preparing.add_argument('--sampling', choices=('every_step', 'segmented'), default='segmented',
                           help='force and Berry observation policy (default: segmented; propagation is unchanged)')
    preparing.add_argument('--chg-extrap', choices=('first-order', 'none'), default='first-order',
                           help='charge-density predictor for each RT step (default: first-order)')
    preparing.add_argument('--initial-points', type=int, default=3)
    preparing.add_argument('--quarter-points', type=int, choices=(0, 1, 2), default=0,
                           help='extra common samples near t0/2, one quarter of the nominal full path 2*t0 (default: 0)')
    preparing.add_argument('--middle-points', type=int, default=5,
                           help='odd number of common native samples around field t0 (default: 5)')
    preparing.add_argument('--plateau-points', type=int, default=3,
                           help='late-stage samples; does not certify a physical plateau (default: 3)')
    preparing.add_argument('--plateau-window-fs', type=float, nargs=2, metavar=('START', 'END'),
                           help='explicit late sampling window in fs; keep the trajectory end separately')
    preparing.add_argument('--output', type=Path)
    preparing.add_argument('--checkpoint-final', action='store_true',
                           help='save native binary WFC and Restart_td at every branch endpoint')
    continuing = commands.add_parser('prepare-continuation', help='stage a longer branch-only run from completed native WFC restarts; no SCF/RT')
    continuing.add_argument('parent', type=Path, help='completed parent prepared.json or its directory')
    continuing.add_argument('--output-dir', type=Path, required=True)
    continuing.add_argument('--duration-fs', type=float, required=True, help='new absolute trajectory end in fs')
    continuing.add_argument('--timeout-seconds', type=int, help='whole continuation deadline; defaults to parent value')
    continuing.add_argument('--plateau-points', type=int, help='change late sample count while retaining all parent observations')
    continuing.add_argument('--plateau-window-fs', type=float, nargs=2, metavar=('START', 'END'),
                            help='late observation window in the extended trajectory; no plateau is assumed')
    continuing.add_argument('--output', type=Path)
    recovery = commands.add_parser('prepare-recovery', help='stage one stopped branch from a complete native checkpoint; no SCF/RT')
    recovery.add_argument('parent', type=Path)
    recovery.add_argument('--branch', required=True)
    recovery.add_argument('--checkpoint-dir', type=Path, required=True)
    recovery.add_argument('--output-dir', type=Path, required=True)
    recovery.add_argument('--parent-stopped', action='store_true', help='confirm all original parent workers have stopped; never kills them')
    recovery.add_argument('--duration-fs', type=float, help='absolute end; default preserves original end')
    recovery.add_argument('--output', type=Path)
    running = commands.add_parser('execute', help='start native SCF once and RT branches in this allocation')
    running.add_argument('prepared', type=Path)
    running.add_argument('--backend', type=Path, help='native-memory ABACUS executable')
    running.add_argument('--output', type=Path)
    analysis = commands.add_parser('analyze', help='estimate explicitly supplied observation bundles; no SCF')
    analysis.add_argument('manifest', type=Path)
    analysis.add_argument('--output', type=Path)
    comparison = commands.add_parser('compare', help='compare same-step full/reduced native observations; no SCF')
    comparison.add_argument('reference', type=Path)
    comparison.add_argument('candidate', type=Path)
    comparison.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    try:
        if args.command == 'inspect':
            material = read_material(args.structure)
            _, result = inspect(material, args.tolerance)
            result['material_fingerprint'] = material.fingerprint
        elif args.command == 'plan':
            material = read_material(args.structure)
            if bool(args.kpt) == bool(args.input_path):
                raise ExecutionError('plan requires exactly one of --kpt or --input')
            grid = (read_kpt(args.kpt) if args.kpt
                    else grid_from_kspacing(material, read_input(args.input_path)))
            result = plan(material, grid, targets=tuple(args.targets.split(',')),
                          duration_fs=args.duration_fs, timesteps=args.timesteps_fs,
                          tolerance=args.tolerance, amplitude_V_A=args.amplitude_v_a,
                          condition_limit=args.condition_limit)
        elif args.command == 'explain':
            artifact = args.artifact / 'prepared.json' if args.artifact.is_dir() else args.artifact
            result = explain(json.loads(artifact.read_text(encoding='utf-8')))
        elif args.command == 'prepare':
            resources = Resources(mpi_ranks=args.mpi_ranks, omp_threads=args.omp_threads,
                                  producer_mpi_ranks=args.producer_mpi_ranks,
                                  producer_omp_threads=args.producer_omp_threads,
                                  cpu_budget=args.cpu_budget, max_concurrent=args.max_concurrent,
                                  allocation_scope=args.allocation_scope,
                                  memory_budget_bytes=args.memory_budget_mib * 1024**2,
                                  max_snapshot_bytes=args.snapshot_rank_mib * 1024**2,
                                  branch_memory_bytes=args.branch_memory_mib * 1024**2)
            result = prepare(args.plan, args.template_dir, args.output_dir, resources=resources,
                             backend=args.backend, launcher=args.launcher_arg,
                             timeout_seconds=args.timeout_seconds, kpoint_mode=args.kpoint_mode,
                             chg_extrap=args.chg_extrap, checkpoint_final=args.checkpoint_final,
                             sampling=({'mode': 'segmented', 'initial_points': args.initial_points,
                                        'quarter_points': args.quarter_points,
                                        'middle_points': args.middle_points, 'plateau_points': args.plateau_points,
                                        'plateau_window_fs': args.plateau_window_fs}
                                       if args.sampling == 'segmented' else 'every_step'))
        elif args.command == 'prepare-continuation':
            options = None
            if args.plateau_points is not None or args.plateau_window_fs is not None:
                parent_path = args.parent / 'prepared.json' if args.parent.is_dir() else args.parent
                options = dict(json.loads(parent_path.read_text(encoding='utf-8'))['sampling'])
                if args.plateau_points is not None:
                    options['plateau_points'] = args.plateau_points
                if args.plateau_window_fs is not None:
                    options['plateau_window_fs'] = args.plateau_window_fs
            result = prepare_continuation(args.parent, args.output_dir, args.duration_fs,
                                          sampling=options, timeout_seconds=args.timeout_seconds)
        elif args.command == 'prepare-recovery':
            from .recovery import prepare_recovery
            result = prepare_recovery(args.parent, args.output_dir, args.branch, args.checkpoint_dir,
                                      parent_stopped=args.parent_stopped, duration_fs=args.duration_fs)
        elif args.command == 'execute':
            result = execute(args.prepared, backend=args.backend)
        elif args.command == 'compare':
            from .comparison import compare_observations
            result = compare_observations(args.reference, args.candidate)
        else:
            from .estimator import analyze_manifest
            result = analyze_manifest(args.manifest)
        write_json(args.output, result)
        if args.command == 'execute' and result['state'] != 'completed_unassessed':
            parser.exit(1, 'native response execution failed; inspect the retained execution manifest and logs\n')
    except (ValueError, KeyError, OSError, ImportError, ExecutionError) as error:
        parser.exit(2, str(error) + '\n')


if __name__ == '__main__':
    main()
