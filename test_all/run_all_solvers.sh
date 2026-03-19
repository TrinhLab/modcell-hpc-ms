#!/bin/bash
#
# Master script to run all test cases (1-12) with all solvers
# Total: 12 cases × 6 solvers = 72 runs
#
# Usage: ./run_all_solvers.sh
#

set -e

# Define solvers
SOLVERS=("glpk" "gurobi" "cplex" "highs" "scip" "mosek")
TEST_CASES=(1 2 3 4 5 6 7 8 9 10 11 12)

# Colors for output
GREEN='\033[0;32m'
BLUE='\033[0;34m'
RED='\033[0;31m'
NC='\033[0m' # No Color

# Base paths
MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
TEST_ALL_PATH="${MODCELLHPC3_PATH}/test_all"

# Summary file
SUMMARY_FILE="${TEST_ALL_PATH}/run_summary.txt"
echo "Test Run Summary - $(date)" > "$SUMMARY_FILE"
echo "================================================================" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

# Counters
TOTAL_RUNS=0
SUCCESSFUL_RUNS=0
FAILED_RUNS=0

echo -e "${BLUE}Starting comprehensive solver testing${NC}"
echo -e "${BLUE}12 test cases × 6 solvers = 72 total runs${NC}"
echo ""

# Main test loop
for TEST_N in "${TEST_CASES[@]}"; do
    for SOLVER in "${SOLVERS[@]}"; do
        TOTAL_RUNS=$((TOTAL_RUNS + 1))
        
        echo -e "${BLUE}[${TOTAL_RUNS}/72]${NC} Running Test ${TEST_N} with ${SOLVER}..."
        
        # Create solver-specific directory
        TEST_DIR="${TEST_ALL_PATH}/${TEST_N}_${SOLVER}"
        mkdir -p "$TEST_DIR"
        
        # Copy original test script
        cp "${TEST_ALL_PATH}/${TEST_N}/test.sh" "${TEST_DIR}/test_${SOLVER}.sh"
        
        # Modify script for this solver
        sed -i "s|test_path=\"\${MODCELLHPC3_PATH}/test/\${TEST_N}\"|test_path=\"${TEST_DIR}\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
        sed -i "s|output_file=\"\${test_path}/out.pop\"|output_file=\"\${test_path}/out_${SOLVER}.pop\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
        sed -i "s|output_file_csv=\"\${test_path}/out.csv\"|output_file_csv=\"\${test_path}/out_${SOLVER}.csv\"|g" "${TEST_DIR}/test_${SOLVER}.sh"
        
        # Add solver flag to modcell3 command (before $problem_path)
        sed -i "s|modcell3 \$problem_path|modcell3 --solver=${SOLVER} \$problem_path|g" "${TEST_DIR}/test_${SOLVER}.sh"
        
        # Fix popmerge.sh call to use solver-specific base name (for MPI tests)
        sed -i "s|popmerge.sh \$test_path/|popmerge.sh \$test_path/ out_${SOLVER}|g" "${TEST_DIR}/test_${SOLVER}.sh"
        
        # Run the test
        cd "$TEST_DIR"
        if bash "./test_${SOLVER}.sh" > "out_${SOLVER}.log" 2>&1; then
            echo -e "${GREEN}  ✓ Test ${TEST_N} with ${SOLVER} completed successfully${NC}"
            echo "✓ Test ${TEST_N} - ${SOLVER}: SUCCESS" >> "$SUMMARY_FILE"
            SUCCESSFUL_RUNS=$((SUCCESSFUL_RUNS + 1))
        else
            echo -e "${RED}  ✗ Test ${TEST_N} with ${SOLVER} FAILED${NC}"
            echo "✗ Test ${TEST_N} - ${SOLVER}: FAILED" >> "$SUMMARY_FILE"
            FAILED_RUNS=$((FAILED_RUNS + 1))
        fi
        
        echo ""
    done
done

# Final summary
echo "================================================================" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"
echo "Total runs:       ${TOTAL_RUNS}" >> "$SUMMARY_FILE"
echo "Successful runs:  ${SUCCESSFUL_RUNS}" >> "$SUMMARY_FILE"
echo "Failed runs:      ${FAILED_RUNS}" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"
echo "Completed at: $(date)" >> "$SUMMARY_FILE"

echo -e "${BLUE}================================================================${NC}"
echo -e "${GREEN}Testing Complete!${NC}"
echo -e "Total runs:       ${TOTAL_RUNS}"
echo -e "Successful runs:  ${SUCCESSFUL_RUNS}"
echo -e "Failed runs:      ${FAILED_RUNS}"
echo -e "${BLUE}================================================================${NC}"
echo ""
echo "Summary saved to: ${SUMMARY_FILE}"
echo "Individual results in: ${TEST_ALL_PATH}/<test>_<solver>/"
