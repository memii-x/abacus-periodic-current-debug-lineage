#!/usr/bin/env bash
#SBATCH --job-name=mos2-lowdin-endpointA
#SBATCH --partition=P107-RTX5090
#SBATCH --account=competition
#SBATCH --qos=qos_p107-rtx5090
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=6
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=/home/scc/sa25038033/abacus-runs/mos2-current1-endpointA-fullband-lowdin-f086-dt0010-k1212x1-2500-20260727/slurm-%j.out
#SBATCH --error=/home/scc/sa25038033/abacus-runs/mos2-current1-endpointA-fullband-lowdin-f086-dt0010-k1212x1-2500-20260727/slurm-%j.err

source /etc/profile
module purge
module load compiler/2026.0.0
module load mpi/2021.18
module load mkl/2026.0
set -uo pipefail

case_dir=/home/scc/sa25038033/abacus-runs/mos2-current1-endpointA-fullband-lowdin-f086-dt0010-k1212x1-2500-20260727
binary=/home/scc/sa25038033/opt/abacus-patched/current-endpoint-a-lowdin-f086-20260727/bin/abacus_current1_endpointA_fullband_lowdin_f086_7b6a281c6_107
work_dir="$case_dir/107-runs/$SLURM_JOB_ID"

mkdir -p "$work_dir"
cp "$case_dir/INPUT" "$case_dir/KPT" "$case_dir/STRU" "$work_dir/"
cp -a "$case_dir/pseudo" "$case_dir/orbital" "$work_dir/"
cd "$work_dir"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-6}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
date -Ins > started_at.txt
sha256sum "$binary" > binary.sha256
module list > modules.txt 2>&1

mpirun -np "${SLURM_NTASKS:-2}" "$binary" > run.log 2>&1
run_status=$?
printf '%s\n' "$run_status" > exit.code
date -Ins > finished_at.txt
exit "$run_status"
