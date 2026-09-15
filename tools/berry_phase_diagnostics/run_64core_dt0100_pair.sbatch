#!/bin/bash
# Reviewed exploratory pair runner. It never compiles, submits a child job, or
# discovers an unrecorded binary. All paths and receipts must be supplied.

#SBATCH -J berry_diag_dt0100_pair
#SBATCH -o job.%j.out
#SBATCH -e job.%j.err
#SBATCH -p 64core
#SBATCH --account=hlx
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00

set -Eeuo pipefail

python_bin=${PYTHON_BIN:-python3}
: "${BERRY_TOOL_DIR:?set the absolute reviewed Berry diagnostic tools directory}"
[[ "$BERRY_TOOL_DIR" == /* ]]
tool_dir=$(realpath -e "$BERRY_TOOL_DIR")
[[ -d "$tool_dir" ]]
for helper in verify_build_pair.py prepare_smoke_input.py compare_observables.py regression_tolerances.json current_tot_contract.json; do
    [[ -f "$tool_dir/$helper" ]]
done

if [[ "${BERRY_PREFLIGHT_ONLY:-0}" == "1" ]]; then
    printf 'RUNNER_PREFLIGHT_PASS tool_dir=%s\n' "$tool_dir"
    exit 0
fi

: "${BERRY_REFERENCE_CASE:?set the frozen dt0100 reference case}"
: "${BERRY_BASELINE_BINARY:?set the reviewed uninstrumented binary}"
: "${BERRY_INSTRUMENTED_BINARY:?set the reviewed diagnostics binary}"
: "${BERRY_SOURCE_IDENTITY:?set the external source identity manifest}"
: "${BERRY_BUILD_PAIR_RECEIPT:?set the same-source OFF/ON build receipt}"
: "${BERRY_BUILD_TARGET:?set the CMake target name}"
: "${BERRY_RUN_ROOT:?set a new, non-existing output directory}"

[[ "${SLURM_NTASKS_PER_NODE:-}" == "32" ]]
[[ "${SLURM_CPUS_PER_TASK:-}" == "2" ]]
[[ "$BERRY_BUILD_TARGET" == "abacus_basic_para" ]]
[[ -x "$BERRY_BASELINE_BINARY" ]]
[[ -x "$BERRY_INSTRUMENTED_BINARY" ]]
[[ -f "$BERRY_SOURCE_IDENTITY" ]]
[[ -f "$BERRY_BUILD_PAIR_RECEIPT" ]]
[[ ! -e "$BERRY_RUN_ROOT" ]]

ulimit -s unlimited
export OMP_NUM_THREADS=2
export OMP_DYNAMIC=FALSE
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export MKL_NUM_THREADS=1
export MKL_DYNAMIC=FALSE
export MKL_VERBOSE=0

module purge
module load gcc/9.2.0 compiler/2022.1.0 mpi/2021.6.0 mkl/2022.1.0 elpa/2021.11.002 libxc/6.2.2
export PKG_CONFIG_PATH=/public/software/elpa/2021.11.002/lib/pkgconfig:${PKG_CONFIG_PATH:-}

mkdir -p "$BERRY_RUN_ROOT"
ln -s "$BERRY_REFERENCE_CASE/../resources" "$BERRY_RUN_ROOT/resources"
cp "$BERRY_SOURCE_IDENTITY" "$BERRY_RUN_ROOT/source-identity.json"
cp "$BERRY_BUILD_PAIR_RECEIPT" "$BERRY_RUN_ROOT/build-pair-receipt.json"

ldd "$BERRY_BASELINE_BINARY" > "$BERRY_RUN_ROOT/baseline.ldd"
ldd "$BERRY_INSTRUMENTED_BINARY" > "$BERRY_RUN_ROOT/instrumented.ldd"
"$python_bin" "$tool_dir/verify_build_pair.py" \
    --check-receipt "$BERRY_BUILD_PAIR_RECEIPT" \
    --source-identity "$BERRY_SOURCE_IDENTITY" \
    --off-binary "$BERRY_BASELINE_BINARY" \
    --on-binary "$BERRY_INSTRUMENTED_BINARY" \
    --off-ldd "$BERRY_RUN_ROOT/baseline.ldd" \
    --on-ldd "$BERRY_RUN_ROOT/instrumented.ldd"

"$python_bin" - "$BERRY_SOURCE_IDENTITY" > "$BERRY_RUN_ROOT/source-identity.sha256" <<'PY'
import json
import sys
print(json.load(open(sys.argv[1], encoding="utf-8"))["identity_sha256"])
PY
{
    printf 'allocation_job_id=%s\n' "${SLURM_JOB_ID:-unknown}"
    printf 'node_list=%s\n' "${SLURM_JOB_NODELIST:-unknown}"
    printf 'mpi_ranks=32\nomp_threads=2\ntotal_cores=64\n'
    printf 'td_dt=0.10000000\ntd_tend=68\nscf_thr=1.5e-1 (performance-only)\n'
    printf 'build_target=%s\nENABLE_LIBRI=OFF\n' "$BERRY_BUILD_TARGET"
    printf 'baseline_binary=%s\ninstrumented_binary=%s\n' "$BERRY_BASELINE_BINARY" "$BERRY_INSTRUMENTED_BINARY"
} > "$BERRY_RUN_ROOT/provenance.txt"
sha256sum "$BERRY_BASELINE_BINARY" "$BERRY_INSTRUMENTED_BINARY" > "$BERRY_RUN_ROOT/binary.sha256"
module list > "$BERRY_RUN_ROOT/modules.txt" 2>&1 || true
scontrol show job "${SLURM_JOB_ID}" > "$BERRY_RUN_ROOT/scheduler-job.txt"
{
    taskset -cp "$$" || true
    grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status || true
} > "$BERRY_RUN_ROOT/cpu-binding.txt" 2>&1
printf 'OMP_NUM_THREADS=%s\nOMP_DYNAMIC=%s\nOMP_PLACES=%s\nOMP_PROC_BIND=%s\nMKL_NUM_THREADS=%s\nMKL_DYNAMIC=%s\nMKL_VERBOSE=%s\n' \
    "$OMP_NUM_THREADS" "$OMP_DYNAMIC" "$OMP_PLACES" "$OMP_PROC_BIND" "$MKL_NUM_THREADS" "$MKL_DYNAMIC" "$MKL_VERBOSE" \
    > "$BERRY_RUN_ROOT/selected-environment.txt"

prepare_case() {
    local label="$1"
    local case_dir="$BERRY_RUN_ROOT/$label"
    mkdir -p "$case_dir"
    cp "$BERRY_REFERENCE_CASE/STRU" "$BERRY_REFERENCE_CASE/KPT" "$case_dir/"
    "$python_bin" "$tool_dir/prepare_smoke_input.py" \
        --input "$BERRY_REFERENCE_CASE/INPUT" \
        --output "$case_dir/INPUT" \
        --td-dt 0.10000000 \
        --td-tend 68 \
        --scf-thr 1.5e-1 \
        --md-nstep 1 \
        --estep-per-md 4 \
        --suffix berry_diag_32x2
    sha256sum "$case_dir/INPUT" "$case_dir/STRU" "$case_dir/KPT" > "$case_dir/input.sha256"
}

run_case() {
    local label="$1"
    local binary="$2"
    local case_dir="$BERRY_RUN_ROOT/$label"
    sha256sum "$binary" > "$case_dir/binary.sha256"
    (
        cd "$case_dir"
        /usr/bin/time -p -o walltime.txt \
            mpirun -np 32 -ppn 32 -env I_MPI_PIN_DOMAIN omp "$binary" > stdout.log 2> stderr.log
    )
}

prepare_case baseline
prepare_case instrumented
cmp "$BERRY_RUN_ROOT/baseline/INPUT" "$BERRY_RUN_ROOT/instrumented/INPUT"
cmp "$BERRY_RUN_ROOT/baseline/STRU" "$BERRY_RUN_ROOT/instrumented/STRU"
cmp "$BERRY_RUN_ROOT/baseline/KPT" "$BERRY_RUN_ROOT/instrumented/KPT"

"$python_bin" - \
    "$BERRY_SOURCE_IDENTITY" \
    "$BERRY_BUILD_PAIR_RECEIPT" \
    "$BERRY_BASELINE_BINARY" \
    "$BERRY_INSTRUMENTED_BINARY" \
    "$BERRY_RUN_ROOT/baseline.ldd" \
    "$BERRY_RUN_ROOT/instrumented.ldd" \
    "$BERRY_RUN_ROOT/baseline" \
    "$BERRY_RUN_ROOT/instrumented" \
    "$BERRY_RUN_ROOT/run-identity.json" <<'PY'
import hashlib
import json
import re
import sys
from pathlib import Path

source_identity, build_receipt, baseline_binary, instrumented_binary, baseline_ldd, instrumented_ldd, baseline_dir, instrumented_dir, output = map(Path, sys.argv[1:])

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def normalized_ldd_digest(path):
    lines = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = re.sub(r"\s+\(0x[0-9a-fA-F]+\)", "", raw).strip()
        if line:
            lines.append(line)
    payload = "\n".join(sorted(lines)) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()

source = json.loads(source_identity.read_text(encoding="utf-8"))
files = {}
for label, directory in (("baseline", baseline_dir), ("instrumented", instrumented_dir)):
    for name in ("INPUT", "STRU", "KPT"):
        files[f"{label}/{name}"] = digest(directory / name)
bundle = hashlib.sha256(json.dumps(files, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
payload = {
    "schema": 1,
    "source_identity_sha256": source["identity_sha256"],
    "build_pair_receipt_sha256": digest(build_receipt),
    "baseline_binary_sha256": digest(baseline_binary),
    "instrumented_binary_sha256": digest(instrumented_binary),
    "baseline_ldd_normalized_sha256": normalized_ldd_digest(baseline_ldd),
    "instrumented_ldd_normalized_sha256": normalized_ldd_digest(instrumented_ldd),
    "input_bundle_sha256": bundle,
    "input_files": files,
}
output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
PY
run_case baseline "$BERRY_BASELINE_BINARY"
run_case instrumented "$BERRY_INSTRUMENTED_BINARY"

base_log="$BERRY_RUN_ROOT/baseline/OUT.berry_diag_32x2/running_md.log"
instrumented_log="$BERRY_RUN_ROOT/instrumented/OUT.berry_diag_32x2/running_md.log"
[[ -f "$base_log" && -f "$instrumented_log" ]]
grep -c 'BERRY_DIAGNOSTICS' "$instrumented_log" > "$BERRY_RUN_ROOT/diagnostics-line-count.txt"
sha256sum "$BERRY_RUN_ROOT"/baseline/INPUT "$BERRY_RUN_ROOT"/instrumented/INPUT > "$BERRY_RUN_ROOT/input-pair.sha256"

# A single pair has no repeatability receipt, so UNDETERMINED is an expected
# result here. A hard numeric/completeness failure remains fatal.
set +e
"$python_bin" "$tool_dir/compare_observables.py" \
    "$base_log" "$instrumented_log" \
    --baseline-current "$BERRY_RUN_ROOT/baseline/OUT.berry_diag_32x2/current_tot.txt" \
    --instrumented-current "$BERRY_RUN_ROOT/instrumented/OUT.berry_diag_32x2/current_tot.txt" \
    --tolerance-spec "$tool_dir/regression_tolerances.json" \
    --current-contract "$tool_dir/current_tot_contract.json" \
    --pair-manifest "$BERRY_BUILD_PAIR_RECEIPT" \
    --run-identity "$BERRY_RUN_ROOT/run-identity.json" \
    --require-diagnostics > "$BERRY_RUN_ROOT/compare.txt"
compare_status=$?
set -e
printf 'compare_exit=%s\n' "$compare_status" >> "$BERRY_RUN_ROOT/provenance.txt"
if [[ "$compare_status" -eq 1 ]]; then
    exit 5
fi
printf 'completed run_root=%s\n' "$BERRY_RUN_ROOT"
