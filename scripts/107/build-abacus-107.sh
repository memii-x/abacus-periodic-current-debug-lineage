#!/usr/bin/env bash
#SBATCH --job-name=abacus-ab-compile
#SBATCH --partition=P107-RTX5090
#SBATCH --account=competition
#SBATCH --qos=qos_p107-rtx5090
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/home/scc/sa25038033/opt/abacus-patched/build-107-%j.out
#SBATCH --error=/home/scc/sa25038033/opt/abacus-patched/build-107-%j.err

source /etc/profile
module purge
module load compiler/2026.0.0
module load mpi/2021.18
module load mkl/2026.0

set -euo pipefail

ROOT=/home/scc/sa25038033/opt/abacus-patched
CMAKE=/home/scc/sa25038033/opt/toolchain/cmake-3.31.12-linux-x86_64/bin/cmake
LEGACY_ROOT="$ROOT/ABACUS_fullband_Lowdin_f086_2cab0f7cf_20260727"
ENDPOINT_ROOT="$ROOT/current-endpoint-a-lowdin-f086-20260727"
LIBRI_DIR="$ENDPOINT_ROOT/build/_deps/libri-src"
LIBCOMM_DIR="$ENDPOINT_ROOT/build/_deps/libcomm-src"
CEREAL_INCLUDE_DIR="$ROOT/deps/include"
BUILD_TAG=build-107-gcc13-intelmpi-mkl-20260728

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export CMAKE_BUILD_PARALLEL_LEVEL="${SLURM_CPUS_PER_TASK:-8}"

COMMON_ARGS=(
  -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_C_COMPILER=mpicc
  -DCMAKE_CXX_COMPILER=mpicxx
  -DENABLE_MPI=ON
  -DUSE_OPENMP=ON
  -DENABLE_LCAO=ON
  -DENABLE_LIBRI=ON
  -DLIBRI_DIR="$LIBRI_DIR"
  -DLIBCOMM_DIR="$LIBCOMM_DIR"
  -DUSE_ELPA=OFF
  -DENABLE_LIBXC=OFF
  -DENABLE_FFT_TWO_CENTER=ON
  -DENABLE_NATIVE_OPTIMIZATION=OFF
  -DCEREAL_INCLUDE_DIR="$CEREAL_INCLUDE_DIR"
  -DCMAKE_INCLUDE_PATH="$MKLROOT/include/fftw;$CEREAL_INCLUDE_DIR"
  -DBUILD_TESTING=OFF
)

build_one() {
  local label=$1
  local source_dir=$2
  local output_dir=$3
  local binary_name=$4
  local build_dir="$output_dir/$BUILD_TAG"

  echo "=== $label configure: $(date --iso-8601=seconds) ==="
  "$CMAKE" -S "$source_dir" -B "$build_dir" "${COMMON_ARGS[@]}"

  echo "=== $label build: $(date --iso-8601=seconds) ==="
  "$CMAKE" --build "$build_dir" --parallel "${SLURM_CPUS_PER_TASK:-8}"

  mkdir -p "$output_dir/bin"
  local built_binary=
  if [[ -x "$build_dir/abacus" ]]; then
    built_binary="$build_dir/abacus"
  elif [[ -x "$build_dir/abacus_std_para" ]]; then
    built_binary="$build_dir/abacus_std_para"
  else
    echo "No ABACUS executable found in $build_dir" >&2
    return 1
  fi
  install -m 0755 "$built_binary" "$output_dir/bin/$binary_name"
  sha256sum "$output_dir/bin/$binary_name"
}

echo "=== environment ==="
hostname
date --iso-8601=seconds
"$CMAKE" --version | head -1
mpicxx --version | head -1
echo "MKLROOT=$MKLROOT"

build_one \
  legacy \
  "$LEGACY_ROOT/source" \
  "$LEGACY_ROOT" \
  abacus_current1_fullband_lowdin_f086_2cab0f7cf_107

build_one \
  endpoint-a \
  "$ENDPOINT_ROOT/source" \
  "$ENDPOINT_ROOT" \
  abacus_current1_endpointA_fullband_lowdin_f086_7b6a281c6_107

echo "=== completed: $(date --iso-8601=seconds) ==="
