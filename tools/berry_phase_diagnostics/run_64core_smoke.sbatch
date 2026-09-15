#!/bin/bash
# HISTORICAL / DO NOT SUBMIT / DO NOT REUSE.
# This file intentionally preserves the first dt0050 attempt as evidence. It
# uses dt0050, ENABLE_LIBRI=ON, and abacus_std_para; see
# run_64core_dt0100_pair.sbatch for the reviewed asset.
echo "This historical smoke script is disabled; use run_64core_dt0100_pair.sbatch after review." >&2
exit 2

# Exploratory 64x1 smoke test for the Phase-2 Berry diagnostic channel.
# This script is intentionally not submitted by the repository tooling. Review
# the paths, hashes, and scheduler allocation before running it.

#SBATCH -J berry_diag_64x1
#SBATCH -o job.%j.out
#SBATCH -e job.%j.err
#SBATCH -p 64core
#SBATCH --account=hlx
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00

set -euo pipefail

stage=/public/home/hlx/zya/work/berry-phase-diagnostics-phase2-e7-20260910
source_root="$stage/source-tree"
build_root="$stage/build-diag"
test_root="$stage/test-64x1"
reference_case=/public/home/hlx/zya/work/hfoal_bec_pbesol_single_step_e7deb90d_20260909/pbesol_dir2_dt0050
baseline_binary=/public/home/hlx/zya/opt/abacus-patched/td-e7deb90d-20260909/bin/abacus_td_e7deb90d_obs_125
instrumented_binary="$build_root/abacus_std_para"

ulimit -s unlimited
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_DYNAMIC=FALSE
export MKL_VERBOSE=0

module purge
module load gcc/9.2.0 compiler/2022.1.0 mpi/2021.6.0 mkl/2022.1.0 elpa/2021.11.002 libxc/6.2.2
export PKG_CONFIG_PATH=/public/software/elpa/2021.11.002/lib/pkgconfig:${PKG_CONFIG_PATH:-}

mkdir -p "$stage"
if [[ ! -x "$instrumented_binary" ]]; then
    cmake -S "$source_root" -B "$build_root" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_COMPILER=icpx \
        -DMPI_CXX_COMPILER=mpiicpc \
        -DENABLE_MPI=ON \
        -DENABLE_OPENMP=ON \
        -DENABLE_LCAO=ON \
        -DENABLE_LIBXC=ON \
        -DENABLE_ELPA=ON \
        -DENABLE_LIBRI=ON \
        -DENABLE_FFT_TWO_CENTER=ON \
        -DENABLE_PEXSI=OFF \
        -DENABLE_RAPIDJSON=OFF \
        -DENABLE_DFTD4=OFF \
        -DENABLE_CNPY=OFF \
        -DENABLE_MLALGO=OFF \
        -DENABLE_NATIVE_OPTIMIZATION=OFF \
        -DENABLE_BERRY_DIAGNOSTICS=ON \
        -DELPA_DIR=/public/software/elpa/2021.11.002 \
        -DELPA_INCLUDE_DIRS=/public/software/elpa/2021.11.002/include \
        -DELPA_LINK_LIBRARIES=/public/software/elpa/2021.11.002/lib/libelpa_openmp.so
    cmake --build "$build_root" --target abacus_std_para -- -j64
fi

if [[ -e "$test_root" ]]; then
    echo "refusing to overwrite existing test directory: $test_root" >&2
    exit 2
fi
mkdir -p "$test_root"
ln -s "$reference_case/../resources" "$test_root/resources"

prepare_case() {
    local label="$1"
    local case_dir="$test_root/$label"
    mkdir -p "$case_dir"
    cp "$reference_case/INPUT" "$reference_case/STRU" "$reference_case/KPT" "$case_dir/"
    sed -i -E \
        -e 's/^scf_thr[[:space:]].*/scf_thr                 1.5e-1/' \
        -e 's/^md_nstep[[:space:]].*/md_nstep                1/' \
        -e 's/^estep_per_md[[:space:]].*/estep_per_md            4/' \
        -e 's/^suffix[[:space:]].*/suffix                  berry_diag_64x1/' \
        "$case_dir/INPUT"
    sha256sum "$case_dir/INPUT" "$case_dir/STRU" "$case_dir/KPT" > "$case_dir/input.sha256"
}

run_case() {
    local label="$1"
    local binary="$2"
    local case_dir="$test_root/$label"
    sha256sum "$binary" > "$case_dir/binary.sha256"
    (
        cd "$case_dir"
        /usr/bin/time -p -o walltime.txt \
            mpirun -env I_MPI_PIN_DOMAIN omp "$binary" > stdout.log 2> stderr.log
    )
}

prepare_case baseline
prepare_case instrumented
cmp "$test_root/baseline/INPUT" "$test_root/instrumented/INPUT"
cmp "$test_root/baseline/STRU" "$test_root/instrumented/STRU"
cmp "$test_root/baseline/KPT" "$test_root/instrumented/KPT"

printf 'source_commit=%s\n' e7deb90d789d58c72a920ff0628deba1e56be7b0 > "$test_root/provenance.txt"
printf 'slurm_job_id=%s\n' "$SLURM_JOB_ID" >> "$test_root/provenance.txt"
printf 'mpi_ranks=%s\n' "$SLURM_NTASKS" >> "$test_root/provenance.txt"
printf 'omp_threads=%s\n' "$OMP_NUM_THREADS" >> "$test_root/provenance.txt"
printf 'scf_thr=1.5e-1 (performance-only)\n' >> "$test_root/provenance.txt"
printf 'baseline_binary=%s\n' "$baseline_binary" >> "$test_root/provenance.txt"
printf 'instrumented_binary=%s\n' "$instrumented_binary" >> "$test_root/provenance.txt"
ldd "$baseline_binary" > "$test_root/baseline.ldd"
ldd "$instrumented_binary" > "$test_root/instrumented.ldd"
env | sort > "$test_root/environment.txt"

run_case baseline "$baseline_binary"
run_case instrumented "$instrumented_binary"

instrumented_log=$(find "$test_root/instrumented" -maxdepth 2 -name running_md.log -print -quit)
if [[ -z "$instrumented_log" ]]; then
    echo 'instrumented running_md.log was not produced' >&2
    exit 3
fi
grep -c 'BERRY_DIAGNOSTICS' "$instrumented_log" > "$test_root/diagnostics-line-count.txt"
sha256sum "$test_root"/baseline/INPUT "$test_root"/instrumented/INPUT > "$test_root/input-pair.sha256"
echo "completed test_root=$test_root diagnostics_log=$instrumented_log"
