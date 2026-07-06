#!/bin/bash
# Test OpenMP parallelization in calculate_objectives() on ecoli-gem.
# Compares OMP_NUM_THREADS=1 (serial) vs OMP_NUM_THREADS=2 (parallel).

set -e

TEST_N="13"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
test_path="${MODCELLHPC3_PATH}/test/${TEST_N}"
modcell="${MODCELLHPC3_PATH}/src/modcell3"

run_case() {
    local tag=$1
    local threads=$2
    local out="${test_path}/out_omp_${tag}_wgcp.pop"
    local csv="${test_path}/out_omp_${tag}_wgcp.csv"
    local log="${test_path}/out_omp_${tag}_wgcp.log"

    echo "Running ${tag} (OMP_NUM_THREADS=${threads})..."
    OMP_NUM_THREADS="${threads}" timeout 300 "${modcell}" "${problem_path}" "${out}" \
        --objective_type=wgcp --alpha=2 --beta=0 \
        --population_size=10 --n_generations=2 --seed=0 \
        --solver=glpk --max_run_time=300 \
        > "${log}" 2>&1

    python "${MODCELLHPC3_PATH}/io/pop2csv.py" "${problem_path}" "${out}" -o "${csv}" -a 2 \
        > /dev/null

    grep -E 'Generation limit|Time:' "${log}" | tail -1
}

run_case serial 1
run_case parallel 2

echo "Comparing objectives (parallel vs serial)..."
python "${test_path}/check_scip_objectives.py" \
    --scip-csv "${test_path}/out_omp_parallel_wgcp.csv" \
    --ref-csv "${test_path}/out_omp_serial_wgcp.csv"

echo "PASS: OpenMP parallel objectives match serial reference on ecoli-gem"
