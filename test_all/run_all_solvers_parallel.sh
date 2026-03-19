#!/bin/bash
#
# Parallel batch script to run all test cases with all solvers
# Runs multiple tests in parallel for faster completion
#
# Usage: ./run_all_solvers_parallel.sh [max_parallel_jobs]
# Default: 6 parallel jobs
#

set -e

# Number of parallel jobs (default 6)
MAX_JOBS=${1:-6}

# Define solvers
SOLVERS=("glpk" "gurobi" "cplex" "highs" "scip" "mosek")
TEST_CASES=(1 2 3 4 5 6 7 8 9 10 11 12)

# Base paths
MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
TEST_ALL_PATH="${MODCELLHPC3_PATH}/test_all"

# Summary file
SUMMARY_FILE="${TEST_ALL_PATH}/run_summary_parallel.txt"
echo "Parallel Test Run Summary - $(date)" > "$SUMMARY_FILE"
echo "Max parallel jobs: ${MAX_JOBS}" >> "$SUMMARY_FILE"
echo "================================================================" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

echo "Starting parallel solver testing"
echo "12 test cases × 6 solvers = 72 total runs"
echo "Running up to ${MAX_JOBS} jobs in parallel"
echo ""

# Function to run a single test
run_single_test() {
    local TEST_N=$1
    local SOLVER=$2
    local TEST_DIR="${TEST_ALL_PATH}/${TEST_N}_${SOLVER}"
    
    mkdir -p "$TEST_DIR"
    
    # Copy and modify test script
    cp "${TEST_ALL_PATH}/${TEST_N}/test.sh" "${TEST_DIR}/test_${SOLVER}.sh"
    
    sed -i "s|test_path=\"\${MODCELLHPC3_PATH}/test/\${TEST_N}\"|test_path=\"${TEST_DIR}\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
    sed -i "s|output_file=\"\${test_path}/out.pop\"|output_file=\"\${test_path}/out_${SOLVER}.pop\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
    sed -i "s|output_file_csv=\"\${test_path}/out.csv\"|output_file_csv=\"\${test_path}/out_${SOLVER}.csv\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
    sed -i "s|modcell3 \$problem_path|modcell3 --solver=${SOLVER} \$problem_path|g" "${TEST_DIR}/test_${SOLVER}.sh"
    
    # Fix popmerge.sh call to use solver-specific base name (for MPI tests)
    sed -i "s|popmerge.sh \$test_path/|popmerge.sh \$test_path/ out_${SOLVER}|g" "${TEST_DIR}/test_${SOLVER}.sh"
    
    # Run the test
    cd "$TEST_DIR"
    if bash "./test_${SOLVER}.sh" > "out_${SOLVER}.log" 2>&1; then
        echo "✓ Test ${TEST_N} - ${SOLVER}: SUCCESS" >> "$SUMMARY_FILE"
        echo "[$(date '+%H:%M:%S')] ✓ Test ${TEST_N} with ${SOLVER} completed"
        return 0
    else
        echo "✗ Test ${TEST_N} - ${SOLVER}: FAILED" >> "$SUMMARY_FILE"
        echo "[$(date '+%H:%M:%S')] ✗ Test ${TEST_N} with ${SOLVER} FAILED"
        return 1
    fi
}

export -f run_single_test
export MODCELLHPC3_PATH TEST_ALL_PATH SUMMARY_FILE

# Build list of all test combinations
TEST_LIST=()
for TEST_N in "${TEST_CASES[@]}"; do
    for SOLVER in "${SOLVERS[@]}"; do
        TEST_LIST+=("${TEST_N} ${SOLVER}")
    done
done

# Run tests in parallel using GNU parallel or xargs
if command -v parallel &> /dev/null; then
    # Use GNU parallel if available
    printf '%s\n' "${TEST_LIST[@]}" | parallel -j "$MAX_JOBS" --colsep ' ' run_single_test {1} {2}
else
    # Fallback to xargs with shell
    printf '%s\n' "${TEST_LIST[@]}" | xargs -P "$MAX_JOBS" -I {} bash -c 'run_single_test {}'
fi

# Final summary
echo "" >> "$SUMMARY_FILE"
echo "================================================================" >> "$SUMMARY_FILE"
SUCCESSFUL=$(grep -c "✓" "$SUMMARY_FILE" || echo 0)
FAILED=$(grep -c "✗" "$SUMMARY_FILE" || echo 0)
echo "Total runs:       72" >> "$SUMMARY_FILE"
echo "Successful runs:  ${SUCCESSFUL}" >> "$SUMMARY_FILE"
echo "Failed runs:      ${FAILED}" >> "$SUMMARY_FILE"
echo "Completed at:     $(date)" >> "$SUMMARY_FILE"

echo ""
echo "================================================================"
echo "Testing Complete!"
echo "Total runs:       72"
echo "Successful runs:  ${SUCCESSFUL}"
echo "Failed runs:      ${FAILED}"
echo "================================================================"
echo ""
echo "Summary saved to: ${SUMMARY_FILE}"
echo "Individual results in: ${TEST_ALL_PATH}/<test>_<solver>/"
