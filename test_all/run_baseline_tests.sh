#!/bin/bash
#
# Run baseline tests using original modcell (not modcell3)
# Results saved in numbered directories: 1/, 2/, 3/, etc.
#

set -e

MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
TEST_ALL_PATH="${MODCELLHPC3_PATH}/test_all"
SUMMARY_FILE="${TEST_ALL_PATH}/run_summary_baseline.txt"

# Color codes
GREEN='\033[0;32m'
RED='\033[0;31m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Test cases
TEST_CASES=(1 2 3 4 5 6 7 8 9 10 11 12)

# Counters
SUCCESSFUL_RUNS=0
FAILED_RUNS=0
TOTAL_RUNS=0

# Initialize summary file
echo "Baseline Test Run Summary - $(date)" > "$SUMMARY_FILE"
echo "Using original modcell command" >> "$SUMMARY_FILE"
echo "================================================================" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

echo "Starting baseline test execution"
echo "12 test cases using original modcell"
echo ""

for TEST_N in "${TEST_CASES[@]}"; do
    TOTAL_RUNS=$((TOTAL_RUNS + 1))
    
    echo -e "${BLUE}[${TOTAL_RUNS}/12]${NC} Running baseline test ${TEST_N}..."
    
    TEST_DIR="${TEST_ALL_PATH}/${TEST_N}"
    
    # Create modified test script that uses 'modcell' instead of 'modcell3'
    cd "$TEST_DIR"
    cp test.sh test_baseline.sh
    sed -i 's|\${MODCELLHPC3_PATH}/src/modcell3|modcell|g' test_baseline.sh
    
    if bash "./test_baseline.sh" > "out.log" 2>&1; then
        echo -e "${GREEN}  ✓ Baseline test ${TEST_N} completed successfully${NC}"
        echo "✓ Test ${TEST_N} - baseline: SUCCESS" >> "$SUMMARY_FILE"
        SUCCESSFUL_RUNS=$((SUCCESSFUL_RUNS + 1))
    else
        echo -e "${RED}  ✗ Baseline test ${TEST_N} FAILED${NC}"
        echo "✗ Test ${TEST_N} - baseline: FAILED" >> "$SUMMARY_FILE"
        FAILED_RUNS=$((FAILED_RUNS + 1))
    fi
    
    echo ""
done

# Final summary
echo "" >> "$SUMMARY_FILE"
echo "================================================================" >> "$SUMMARY_FILE"
echo "Total runs:       12" >> "$SUMMARY_FILE"
echo "Successful runs:  ${SUCCESSFUL_RUNS}" >> "$SUMMARY_FILE"
echo "Failed runs:      ${FAILED_RUNS}" >> "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"
echo "Completed at: $(date)" >> "$SUMMARY_FILE"

echo "================================================================"
echo "Baseline test execution complete!"
echo "Total runs:       12"
echo "Successful runs:  ${SUCCESSFUL_RUNS}"
echo "Failed runs:      ${FAILED_RUNS}"
echo ""
echo "Summary saved to: ${SUMMARY_FILE}"
