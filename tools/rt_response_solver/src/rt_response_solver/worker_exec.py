"""Apply one allocation before MPI launch, then one CPU set per native rank."""
import argparse
import json
import os
from pathlib import Path
import sys


def _rank(expected):
    for rank_key, size_key in (('OMPI_COMM_WORLD_LOCAL_RANK', 'OMPI_COMM_WORLD_LOCAL_SIZE'),
                               ('MPI_LOCALRANKID', 'MPI_LOCALNRANKS'),
                               ('PMI_RANK', 'PMI_SIZE')):
        if rank_key in os.environ or size_key in os.environ:
            rank, size = int(os.environ[rank_key]), int(os.environ[size_key])
            if size != expected or not 0 <= rank < expected:
                raise ValueError('MPI launcher rank topology differs from the single-node allocation')
            return rank
    if expected == 1:
        return 0
    raise ValueError('MPI launcher did not expose a supported local-rank identity')


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('--role', choices=('launch', 'rank'), required=True)
    parser.add_argument('--cpu-sets', required=True)
    parser.add_argument('--cgroup-procs')
    parser.add_argument('--affinity-record')
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ['--'] else args.command
    try:
        groups = [[int(value) for value in group.split(',')] for group in args.cpu_sets.split(';')]
        if not command or any(not group for group in groups):
            raise ValueError('worker command and CPU sets must be nonempty')
        rank = None if args.role == 'launch' else _rank(len(groups))
        cpus = {cpu for group in groups for cpu in group} if rank is None else set(groups[rank])
        os.sched_setaffinity(0, cpus)
        if set(os.sched_getaffinity(0)) != cpus:
            raise ValueError('native worker CPU affinity does not match its allocation')
        if args.role == 'launch' and args.cgroup_procs:
            Path(args.cgroup_procs).write_text(str(os.getpid()))
        if rank is not None and args.affinity_record:
            Path(args.affinity_record + f'.rank{rank}.affinity.json').write_text(json.dumps({
                'pid': os.getpid(), 'rank': rank, 'cpu_set': sorted(cpus),
                'omp_threads': int(os.environ.get('OMP_NUM_THREADS', '1'))}) + '\n')
        # The rank wrapper expands a launcher's narrower default binding only
        # to this rank's explicitly assigned subset, never to unrelated CPUs.
        os.execvpe(command[0], command, os.environ)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, 'worker resource allocation failed: ' + str(error) + '\n')


if __name__ == '__main__':
    main()
