#!/usr/bin/env bash
# ==============================================================================
# Modcell-HPC3 Comprehensive Test Suite
# ==============================================================================
# Tests all 7 LP solvers (GLPK, Gurobi, CPLEX, HiGHS, SCIP, MOSEK, Coin CLP)
# across:
#   1. wGCP (weighted Growth-Coupled Production) MOEA optimization
#   2. sGCP (sequential Growth-Coupled Production) MOEA optimization
#   3. Module Minimization (--minimize_modules)
#   4. Deletion Minimization (--deletion_minimizer)
#   5. Deletion Minimization with Priority (--deletion_priority)
#   6. Fast Deletion Minimization (--fast_deletions, priority mode)
#   7. Fast Deletion Minimization with Verify (--verify_fast_deletions)
#
# Uses the fast ecoli-core-fixed model for rapid, comprehensive validation.
# Validates logical and mathematical constraints in a solver-independent manner.
# ==============================================================================

# Exit on error during setup
set -e

# Define paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKSPACE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
SRC_DIR="${WORKSPACE_DIR}/src"
IO_DIR="${WORKSPACE_DIR}/io"
CASES_DIR="${WORKSPACE_DIR}/cases/ecoli-core-fixed"
RESULTS_DIR="${SCRIPT_DIR}/results"

# Ensure we are running from the workspace root or have correct paths
MODCELL3_BIN="${SRC_DIR}/modcell3"
POP2CSV_PY="${IO_DIR}/pop2csv.py"
VERIFY_PY="${SCRIPT_DIR}/verify_logical_correctness.py"

# Verify required files exist
if [ ! -f "$MODCELL3_BIN" ]; then
    echo "Error: modcell3 binary not found at $MODCELL3_BIN. Please compile the project first."
    exit 1
fi
if [ ! -d "$CASES_DIR" ]; then
    echo "Error: Test cases directory not found at $CASES_DIR."
    exit 1
fi

# Create results directory
mkdir -p "$RESULTS_DIR"

# ANSI color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0;0m' # No Color

# Test parameters
POP_SIZE=10
GENS=2
ALPHA=2
BETA=1
SEED=0

# Solvers to test
SOLVERS=("glpk" "gurobi" "cplex" "highs" "scip" "mosek" "clp")

# Track results
declare -A RESULTS_WGCP
declare -A RESULTS_SGCP
declare -A RESULTS_MIN_MOD
declare -A RESULTS_MIN_DEL
declare -A RESULTS_MIN_DEL_PRIO
declare -A RESULTS_MIN_DEL_FAST
declare -A RESULTS_MIN_DEL_FAST_VERIFY

# Initialize results to "SKIP"
for solver in "${SOLVERS[@]}"; do
    RESULTS_WGCP[$solver]="SKIP"
    RESULTS_SGCP[$solver]="SKIP"
    RESULTS_MIN_MOD[$solver]="SKIP"
    RESULTS_MIN_DEL[$solver]="SKIP"
    RESULTS_MIN_DEL_PRIO[$solver]="SKIP"
    RESULTS_MIN_DEL_FAST[$solver]="SKIP"
    RESULTS_MIN_DEL_FAST_VERIFY[$solver]="SKIP"
done

# Print Header
echo -e "${BLUE}======================================================================${NC}"
echo -e "${BLUE}             MODCELL-HPC3 COMPREHENSIVE TEST SUITE                    ${NC}"
echo -e "${BLUE}======================================================================${NC}"
echo -e "Workspace:      $WORKSPACE_DIR"
echo -e "Test Case:      $CASES_DIR"
echo -e "Results Dir:    $RESULTS_DIR"
echo -e "Parameters:     pop_size=$POP_SIZE, gens=$GENS, alpha=$ALPHA, beta=$BETA, seed=$SEED"
echo -e "Solvers:        ${SOLVERS[*]}"
echo -e "${BLUE}----------------------------------------------------------------------${NC}"

# Function to run a single test case
run_test_step() {
    local solver=$1
    local test_type=$2
    local cmd=$3
    local log_file=$4
    local out_pop=$5
    local out_csv=$6
    local verify_cmd=$7

    echo -n "  Running $test_type... "

    # Run the command and capture output
    if ! eval "$cmd" > "$log_file" 2>&1; then
        echo -e "${RED}FAILED (exit code $?)${NC}"
        echo "  --> Command: $cmd"
        echo "  --> Check log: $log_file"
        return 1
    fi

    # Check if GLPK fallback occurred (indicates solver not compiled/available)
    if grep -qi -E "Falling back to GLPK|not available" "$log_file"; then
        echo -e "${YELLOW}SKIPPED (Not compiled/available)${NC}"
        return 2
    fi

    # Verify output pop file exists and is non-empty
    if [ ! -s "$out_pop" ]; then
        echo -e "${RED}FAILED (empty or missing .pop output)${NC}"
        return 1
    fi

    # Convert to CSV to verify pop2csv works
    if ! python "$POP2CSV_PY" "${CASES_DIR}/" "$out_pop" -o "$out_csv" -a "$ALPHA" >> "$log_file" 2>&1; then
        echo -e "${RED}FAILED (pop2csv conversion failed)${NC}"
        return 1
    fi

    # Verify CSV file is non-empty
    if [ ! -s "$out_csv" ]; then
        echo -e "${RED}FAILED (empty or missing .csv output)${NC}"
        return 1
    fi

    # Run logical verification
    if ! eval "$verify_cmd" >> "$log_file" 2>&1; then
        echo -e "${RED}FAILED (logical verification failed)${NC}"
        return 1
    fi

    echo -e "${GREEN}PASSED${NC}"
    return 0
}

# Loop through each solver
for solver in "${SOLVERS[@]}"; do
    echo -e "\n${BLUE}Testing Solver: ${solver^^}${NC}"
    echo -e "${BLUE}----------------------------------------${NC}"

    # 1. wGCP MOEA Test
    out_pop="${RESULTS_DIR}/out_${solver}_wgcp.pop"
    out_csv="${RESULTS_DIR}/out_${solver}_wgcp.csv"
    log_file="${RESULTS_DIR}/log_${solver}_wgcp.txt"
    
    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$out_pop\" --solver=$solver --objective_type=wgcp --population_size=$POP_SIZE --n_generations=$GENS --seed=$SEED --alpha=$ALPHA --beta=$BETA"
    verify_cmd="python \"$VERIFY_PY\" moea \"$out_pop\" --alpha=$ALPHA --beta=$BETA --pop-size=$POP_SIZE"
    
    run_test_step "$solver" "wGCP" "$cmd" "$log_file" "$out_pop" "$out_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_WGCP[$solver]="PASS"
    elif [ $status -eq 2 ]; then
        RESULTS_WGCP[$solver]="SKIP"
        continue # Skip other tests for this solver if it's not compiled in
    else
        RESULTS_WGCP[$solver]="FAIL"
    fi

    # 2. sGCP MOEA Test
    out_pop_sgcp="${RESULTS_DIR}/out_${solver}_sgcp.pop"
    out_csv_sgcp="${RESULTS_DIR}/out_${solver}_sgcp.csv"
    log_file_sgcp="${RESULTS_DIR}/log_${solver}_sgcp.txt"
    
    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$out_pop_sgcp\" --solver=$solver --objective_type=sgcp --population_size=$POP_SIZE --n_generations=$GENS --seed=$SEED --alpha=$ALPHA --beta=$BETA"
    verify_cmd="python \"$VERIFY_PY\" moea \"$out_pop_sgcp\" --alpha=$ALPHA --beta=$BETA --pop-size=$POP_SIZE"
    
    run_test_step "$solver" "sGCP" "$cmd" "$log_file_sgcp" "$out_pop_sgcp" "$out_csv_sgcp" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_SGCP[$solver]="PASS"
    else
        RESULTS_SGCP[$solver]="FAIL"
    fi

    # 3. Module Minimization Test (using wGCP pop as input)
    min_mod_pop="${RESULTS_DIR}/min_mod_${solver}.pop"
    min_mod_csv="${RESULTS_DIR}/min_mod_${solver}.csv"
    log_file_min_mod="${RESULTS_DIR}/log_${solver}_min_mod.txt"
    
    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$min_mod_pop\" --solver=$solver --initial_population=\"$out_pop\" --objective_type=wgcp --population_size=$POP_SIZE --alpha=$ALPHA --beta=$BETA --minimize_modules"
    verify_cmd="python \"$VERIFY_PY\" minimize_modules \"$out_pop\" \"$min_mod_pop\""
    
    run_test_step "$solver" "ModMin" "$cmd" "$log_file_min_mod" "$min_mod_pop" "$min_mod_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_MIN_MOD[$solver]="PASS"
    else
        RESULTS_MIN_MOD[$solver]="FAIL"
    fi

    # 4. Deletion Minimization Test (using wGCP pop as input)
    min_del_pop="${RESULTS_DIR}/min_del_${solver}.pop"
    min_del_csv="${RESULTS_DIR}/min_del_${solver}.csv"
    log_file_min_del="${RESULTS_DIR}/log_${solver}_min_del.txt"
    
    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$min_del_pop\" --solver=$solver --initial_population=\"$out_pop\" --objective_type=wgcp --population_size=$POP_SIZE --alpha=$ALPHA --beta=$BETA --deletion_minimizer"
    verify_cmd="python \"$VERIFY_PY\" minimize_deletions \"$out_pop\" \"$min_del_pop\""
    
    run_test_step "$solver" "DelMin" "$cmd" "$log_file_min_del" "$min_del_pop" "$min_del_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_MIN_DEL[$solver]="PASS"
    else
        RESULTS_MIN_DEL[$solver]="FAIL"
    fi

    # 5. Deletion Minimization with Priority Test (using wGCP pop as input)
    min_del_prio_pop="${RESULTS_DIR}/min_del_prio_${solver}.pop"
    min_del_prio_csv="${RESULTS_DIR}/min_del_prio_${solver}.csv"
    log_file_min_del_prio="${RESULTS_DIR}/log_${solver}_min_del_prio.txt"
    
    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$min_del_prio_pop\" --solver=$solver --initial_population=\"$out_pop\" --objective_type=wgcp --population_size=$POP_SIZE --alpha=$ALPHA --beta=$BETA --deletion_minimizer --deletion_priority=ETH"
    verify_cmd="python \"$VERIFY_PY\" minimize_deletions \"$out_pop\" \"$min_del_prio_pop\" --priority-model=ETH"
    
    run_test_step "$solver" "DelMinPrio" "$cmd" "$log_file_min_del_prio" "$min_del_prio_pop" "$min_del_prio_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_MIN_DEL_PRIO[$solver]="PASS"
    else
        RESULTS_MIN_DEL_PRIO[$solver]="FAIL"
    fi

    # 6. Fast Deletion Minimization (priority mode)
    min_del_fast_pop="${RESULTS_DIR}/min_del_fast_${solver}.pop"
    min_del_fast_csv="${RESULTS_DIR}/min_del_fast_${solver}.csv"
    log_file_min_del_fast="${RESULTS_DIR}/log_${solver}_min_del_fast.txt"

    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$min_del_fast_pop\" --solver=$solver --initial_population=\"$out_pop\" --objective_type=wgcp --population_size=$POP_SIZE --alpha=$ALPHA --beta=$BETA --deletion_minimizer --deletion_priority=ETH --fast_deletions"
    verify_cmd="python \"$VERIFY_PY\" minimize_deletions \"$out_pop\" \"$min_del_fast_pop\" --priority-model=ETH"

    run_test_step "$solver" "DelMinFast" "$cmd" "$log_file_min_del_fast" "$min_del_fast_pop" "$min_del_fast_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        RESULTS_MIN_DEL_FAST[$solver]="PASS"
    else
        RESULTS_MIN_DEL_FAST[$solver]="FAIL"
    fi

    # 7. Fast Deletion Minimization with Verify (acceptance gate: zero mismatches)
    min_del_fast_verify_pop="${RESULTS_DIR}/min_del_fast_verify_${solver}.pop"
    min_del_fast_verify_csv="${RESULTS_DIR}/min_del_fast_verify_${solver}.csv"
    log_file_min_del_fast_verify="${RESULTS_DIR}/log_${solver}_min_del_fast_verify.txt"

    cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$min_del_fast_verify_pop\" --solver=$solver --initial_population=\"$out_pop\" --objective_type=wgcp --population_size=$POP_SIZE --alpha=$ALPHA --beta=$BETA --deletion_minimizer --deletion_priority=ETH --fast_deletions --verify_fast_deletions"
    verify_cmd="python \"$VERIFY_PY\" minimize_deletions \"$out_pop\" \"$min_del_fast_verify_pop\" --priority-model=ETH"

    run_test_step "$solver" "DelMinFastVerify" "$cmd" "$log_file_min_del_fast_verify" "$min_del_fast_verify_pop" "$min_del_fast_verify_csv" "$verify_cmd"
    status=$?
    if [ $status -eq 0 ]; then
        if grep -q "MISMATCH:" "$log_file_min_del_fast_verify"; then
            echo -e "  ${RED}FAILED (MISMATCH lines in verify log)${NC}"
            RESULTS_MIN_DEL_FAST_VERIFY[$solver]="FAIL"
        else
            RESULTS_MIN_DEL_FAST_VERIFY[$solver]="PASS"
        fi
    else
        RESULTS_MIN_DEL_FAST_VERIFY[$solver]="FAIL"
    fi
done

# Print Summary Table
echo -e "\n${BLUE}======================================================================${NC}"
echo -e "${BLUE}                           TEST SUMMARY                               ${NC}"
echo -e "${BLUE}======================================================================${NC}"
printf "%-10s | %-8s | %-8s | %-8s | %-8s | %-8s | %-10s | %-12s\n" "SOLVER" "wGCP" "sGCP" "MOD_MIN" "DEL_MIN" "DEL_PRIO" "DEL_FAST" "DEL_FAST_V"
echo -e "------------------------------------------------------------------------------------------------------------------------"

any_fail=0
for solver in "${SOLVERS[@]}"; do
    # Colorize statuses
    fmt_status() {
        local val=$1
        if [ "$val" == "PASS" ]; then
            echo -e "${GREEN}PASS${NC}"
        elif [ "$val" == "FAIL" ]; then
            echo -e "${RED}FAIL${NC}"
            any_fail=1
        else
            echo -e "${YELLOW}SKIP${NC}"
        fi
    }

    s_wgcp=$(fmt_status "${RESULTS_WGCP[$solver]}")
    s_sgcp=$(fmt_status "${RESULTS_SGCP[$solver]}")
    s_min_mod=$(fmt_status "${RESULTS_MIN_MOD[$solver]}")
    s_min_del=$(fmt_status "${RESULTS_MIN_DEL[$solver]}")
    s_min_del_prio=$(fmt_status "${RESULTS_MIN_DEL_PRIO[$solver]}")
    s_min_del_fast=$(fmt_status "${RESULTS_MIN_DEL_FAST[$solver]}")
    s_min_del_fast_verify=$(fmt_status "${RESULTS_MIN_DEL_FAST_VERIFY[$solver]}")

    printf "%-10s | %-17s | %-17s | %-17s | %-17s | %-17s | %-19s | %-21s\n" \
        "${solver^^}" "$s_wgcp" "$s_sgcp" "$s_min_mod" "$s_min_del" "$s_min_del_prio" "$s_min_del_fast" "$s_min_del_fast_verify"
done
echo -e "========================================================================================================================"

if [ $any_fail -eq 0 ]; then
    echo -e "${GREEN}ALL TESTS PASSED SUCCESSFULLY!${NC}"
    exit 0
else
    echo -e "${RED}SOME TESTS FAILED. Please inspect the log files in $RESULTS_DIR.${NC}"
    exit 1
fi
