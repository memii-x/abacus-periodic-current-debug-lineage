#!/usr/bin/env bash
# Emit reviewed commands for same-input Berry diagnostics regression runs.
# This script only prints commands. It never invokes a scheduler, MPI launcher,
# or ABACUS binary.

set -eu

if [[ "${1:-}" == "--help" ]]; then
    printf '%s\n' \
        'Usage: CASE_DIR=... UNINSTRUMENTED_BIN=... INSTRUMENTED_BIN=... OUTPUT_ROOT=... ./emit_layout_commands.sh' \
        '' \
        'The output is a command plan for the 64-core layouts 64x1, 32x2, and 16x4,' \
        'followed by fixed-MPI-rank OMP sweeps. Nothing is executed.'
    exit 0
fi

case_dir="${CASE_DIR:?set CASE_DIR to the frozen input directory}"
uninstrumented_bin="${UNINSTRUMENTED_BIN:?set UNINSTRUMENTED_BIN to the e7 binary}"
instrumented_bin="${INSTRUMENTED_BIN:?set INSTRUMENTED_BIN to the diagnostics binary}"
output_root="${OUTPUT_ROOT:?set OUTPUT_ROOT to a results directory}"
mpi_launcher="${MPI_LAUNCHER:-mpirun}"
extra_args="${ABACUS_EXTRA_ARGS:-}"

printf '%s\n' "export CASE_DIR=\"$case_dir\" UNINSTRUMENTED_BIN=\"$uninstrumented_bin\" INSTRUMENTED_BIN=\"$instrumented_bin\""
printf '%s\n' "export OUTPUT_ROOT=\"$output_root\""
printf '%s\n' '# Review these metadata commands on the allocated node before each run.'
printf '%s\n' 'env | sort | egrep "^(OMP|MKL|OPENBLAS|I_MPI|SLURM|MPI)" || true'
printf '%s\n' 'module list 2>&1 || true'
printf '%s\n' 'lscpu | egrep "^(CPU\(s\)|Thread|Core|Socket|NUMA)" || true'
printf '%s\n' 'ldd "$UNINSTRUMENTED_BIN" | sort'
printf '%s\n' 'ldd "$INSTRUMENTED_BIN" | sort'
printf '%s\n' 'sha256sum "$UNINSTRUMENTED_BIN" "$INSTRUMENTED_BIN"'
printf '%s\n' 'sha256sum "$CASE_DIR"/INPUT "$CASE_DIR"/STRU "$CASE_DIR"/KPT'
printf '%s\n' ''
printf '%s\n' '# Layout matrix: total allocated cores = MPI ranks x OMP threads = 64.'

emit_run() {
    local label="$1"
    local binary="$2"
    local mpi_ranks="$3"
    local omp_threads="$4"
    local output_dir="$5"

    if [[ "$mpi_ranks" == 8 && "$omp_threads" == 8 ]]; then
        printf '%s\n' '# Refusing the explicitly excluded 8x8 layout.' >&2
        return 1
    fi

    printf '%s\n' "mkdir -p \"$output_dir\""
    printf '%s\n' "export OMP_NUM_THREADS=$omp_threads OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=spread"
    printf '%s\n' "export MKL_NUM_THREADS=$omp_threads MKL_DYNAMIC=FALSE MKL_VERBOSE=0 OPENBLAS_NUM_THREADS=$omp_threads"
    printf '%s\n' "export UNINSTRUMENTED_BIN=\"$uninstrumented_bin\" INSTRUMENTED_BIN=\"$instrumented_bin\" CASE_DIR=\"$case_dir\""
    printf '%s\n' "cd \"$case_dir\""
    printf '%s\n' "$mpi_launcher -np $mpi_ranks \"$binary\" -d \"$output_dir\" $extra_args > \"$output_dir/stdout.log\" 2> \"$output_dir/stderr.log\""
    printf '%s\n' "printf '%s\\n' \"$label mpi=$mpi_ranks omp=$omp_threads\" > \"$output_dir/run-config.txt\""
    printf '%s\n' ''
}

for layout in '64 1 64x1' '32 2 32x2' '16 4 16x4'; do
    read -r mpi_ranks omp_threads layout_name <<< "$layout"
    emit_run "uninstrumented-$layout_name" "$uninstrumented_bin" "$mpi_ranks" "$omp_threads" "$output_root/uninstrumented-$layout_name"
    emit_run "instrumented-$layout_name" "$instrumented_bin" "$mpi_ranks" "$omp_threads" "$output_root/instrumented-$layout_name"
done

printf '%s\n' '# Fixed-MPI-rank sweep: set FIXED_MPI_RANKS before generating this section.'
fixed_mpi_ranks="${FIXED_MPI_RANKS:-1 16 32 64}"
for mpi_ranks in $fixed_mpi_ranks; do
    for omp_threads in 1 2 4; do
        layout_name="mpi${mpi_ranks}-omp${omp_threads}"
        emit_run "uninstrumented-$layout_name" "$uninstrumented_bin" "$mpi_ranks" "$omp_threads" "$output_root/uninstrumented-$layout_name"
        emit_run "instrumented-$layout_name" "$instrumented_bin" "$mpi_ranks" "$omp_threads" "$output_root/instrumented-$layout_name"
    done
done
