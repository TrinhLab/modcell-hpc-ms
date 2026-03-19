#!/bin/bash
#
# Quick test script - runs test 1 with all 6 solvers as a verification
# Total: 6 runs
#

set -e

SOLVERS=("glpk" "gurobi" "cplex" "highs" "scip" "mosek")
TEST_N=1

MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
TEST_ALL_PATH="${MODCELLHPC3_PATH}/test_all"

echo "Quick Test: Running test case ${TEST_N} with all 6 solvers"
echo "================================================================"
echo ""

for SOLVER in "${SOLVERS[@]}"; do
    echo "Testing ${SOLVER}..."
    
    TEST_DIR="${TEST_ALL_PATH}/${TEST_N}_${SOLVER}_quick"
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
        echo "  ✓ ${SOLVER} completed successfully"
    else
        echo "  ✗ ${SOLVER} FAILED"
        echo "  See log: ${TEST_DIR}/out_${SOLVER}.log"
    fi
    echo ""
done

echo "================================================================"
echo "Quick test complete!"
echo "Results in: ${TEST_ALL_PATH}/<test>_<solver>_quick/"
