"""Small explicit entry points; planning and analysis never launch an electronic run."""
import argparse
import json
from pathlib import Path
from .material import read_material
from .grid import read_kpt
from .symmetry import inspect
from .planner import plan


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
    planning.add_argument('--kpt', type=Path, required=True)
    planning.add_argument('--targets', default='bec,epsilon')
    planning.add_argument('--duration-fs', type=float, default=6.5)
    planning.add_argument('--timesteps-fs', type=float, nargs=2, default=(0.05, 0.10))
    planning.add_argument('--condition-limit', type=float, default=10.0)
    planning.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    try:
        material = read_material(args.structure)
        if args.command == 'inspect':
            _, result = inspect(material, args.tolerance)
            result['material_fingerprint'] = material.fingerprint
        else:
            result = plan(material, read_kpt(args.kpt), targets=tuple(args.targets.split(',')),
                          duration_fs=args.duration_fs, timesteps=args.timesteps_fs, condition_limit=args.condition_limit)
        write_json(args.output, result)
    except (ValueError, KeyError, OSError) as error:
        parser.exit(2, str(error) + '\n')


if __name__ == '__main__':
    main()
