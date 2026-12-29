#!/usr/bin/env bash
# Smoke test: postprocess pipeline with 1 vs 8 OpenMP threads must give identical output.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKSPACE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
POSTPROCESS="${WORKSPACE_DIR}/benchmark/run_scripts/post_process/postprocess_results.sh"
RESULTS_DIR="${SCRIPT_DIR}/results/postprocess"
SOURCE_CSV="${WORKSPACE_DIR}/benchmark/results_gem/sgcp_modcell3_clp_ecoli-gem_500_a8_b2_vendor_r1.csv"
INPUT_CSV="${RESULTS_DIR}/sgcp_modcell3_clp_ecoli-gem_500_a8_b2_vendor_r1.csv"

if [ ! -f "${POSTPROCESS}" ]; then
    echo "Error: ${POSTPROCESS} not found (benchmark/run_scripts/post_process/ is gitignored)." >&2
    exit 1
fi

mkdir -p "${RESULTS_DIR}"
cp -f "${SOURCE_CSV}" "${INPUT_CSV}"
export LD_LIBRARY_PATH="/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/Clp_install/lib:${LD_LIBRARY_PATH:-}"

run_one() {
    local label="$1" threads="$2"
    rm -f "${INPUT_CSV%.csv}_post.csv"
    OMP_NUM_THREADS="$threads" FORCE=1 bash "${POSTPROCESS}" "${INPUT_CSV}" \
        > "${RESULTS_DIR}/run_${label}.log" 2>&1
    cp "${INPUT_CSV%.csv}_post.csv" "${RESULTS_DIR}/output_${label}.csv"
}

run_one serial 1
run_one parallel 8

diff -q "${RESULTS_DIR}/output_serial.csv" "${RESULTS_DIR}/output_parallel.csv"
echo "PASS: 1-thread and 8-thread outputs are identical"
echo "Rows: $(tail -n +2 "${RESULTS_DIR}/output_serial.csv" | wc -l | tr -d ' ')"
