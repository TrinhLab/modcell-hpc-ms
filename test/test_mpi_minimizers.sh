#!/usr/bin/env bash
# MPI consistency test: serial (-np 1) vs parallel (-np 3, -np 4) minimizer outputs must match.
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKSPACE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
SRC_DIR="${WORKSPACE_DIR}/src"
CASES_DIR="${WORKSPACE_DIR}/cases/ecoli-core-fixed"
RESULTS_DIR="${SCRIPT_DIR}/results/mpi_min"
VERIFY_PY="${SCRIPT_DIR}/verify_logical_correctness.py"
MODCELL3_BIN="${SRC_DIR}/modcell3"
MPIRUN="${MPIRUN:-mpirun}"

POP_SIZE=10
ALPHA=2
BETA=1
SEED=0
GENS=2
SOLVER="${SOLVER:-glpk}"

RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
NC='\033[0;0m'

if [ ! -f "$MODCELL3_BIN" ]; then
    echo "Error: modcell3 not found at $MODCELL3_BIN"
    exit 1
fi

mkdir -p "$RESULTS_DIR"

echo -e "${BLUE}MPI Minimizer Consistency Test (solver=$SOLVER)${NC}"

# Generate input population via wGCP (serial)
INPUT_POP="${RESULTS_DIR}/input_wgcp.pop"
"$MODCELL3_BIN" "${CASES_DIR}/" "$INPUT_POP" \
    --solver="$SOLVER" --objective_type=wgcp \
    --population_size=$POP_SIZE --n_generations=$GENS --seed=$SEED \
    --alpha=$ALPHA --beta=$BETA > "${RESULTS_DIR}/log_wgcp.txt" 2>&1

run_minimizer() {
    local mode=$1       # serial | mpi3 | mpi4
    local min_flag=$2   # --minimize_modules | --deletion_minimizer ...
    local out_pop=$3
    local extra_args=${4:-}

    local cmd="\"$MODCELL3_BIN\" \"${CASES_DIR}/\" \"$out_pop\" \
        --solver=$SOLVER --initial_population=\"$INPUT_POP\" \
        --objective_type=wgcp --population_size=$POP_SIZE \
        --alpha=$ALPHA --beta=$BETA $min_flag $extra_args"

    case "$mode" in
        serial) eval "$cmd" > "${out_pop%.pop}.log" 2>&1 ;;
        mpi3)   $MPIRUN -np 3 bash -c "$cmd" > "${out_pop%.pop}.log" 2>&1 ;;
        mpi4)   $MPIRUN -np 4 bash -c "$cmd" > "${out_pop%.pop}.log" 2>&1 ;;
        *) echo "Unknown mode: $mode"; exit 1 ;;
    esac
}

compare_pops() {
    local serial_pop=$1
    local mpi_pop=$2
    local label=$3

    if diff -q "$serial_pop" "$mpi_pop" > /dev/null; then
        echo -e "  ${GREEN}PASS${NC}: $label (serial == MPI output)"
        return 0
    fi
    echo -e "  ${RED}FAIL${NC}: $label — serial vs MPI pop differ"
    diff "$serial_pop" "$mpi_pop" | head -20
    return 1
}

verify_logical() {
    local input_pop=$1
    local output_pop=$2
    local mode=$3
    local extra=${4:-}

    if python "$VERIFY_PY" "$mode" "$input_pop" "$output_pop" $extra >> "${output_pop%.pop}.verify.log" 2>&1; then
        echo -e "  ${GREEN}PASS${NC}: logical verify ($mode, MPI output)"
        return 0
    fi
    echo -e "  ${RED}FAIL${NC}: logical verify ($mode)"
    tail -5 "${output_pop%.pop}.verify.log"
    return 1
}

any_fail=0

# --- Module minimizer ---
echo -e "\n${BLUE}Module minimizer${NC}"
run_minimizer serial --minimize_modules "${RESULTS_DIR}/mod_serial.pop"
run_minimizer mpi3   --minimize_modules "${RESULTS_DIR}/mod_mpi3.pop"
run_minimizer mpi4   --minimize_modules "${RESULTS_DIR}/mod_mpi4.pop"
compare_pops "${RESULTS_DIR}/mod_serial.pop" "${RESULTS_DIR}/mod_mpi3.pop" "ModMin np3" || any_fail=1
compare_pops "${RESULTS_DIR}/mod_serial.pop" "${RESULTS_DIR}/mod_mpi4.pop" "ModMin np4" || any_fail=1
verify_logical "$INPUT_POP" "${RESULTS_DIR}/mod_mpi4.pop" minimize_modules || any_fail=1

# --- Deletion minimizer (plain) ---
echo -e "\n${BLUE}Deletion minimizer (plain)${NC}"
run_minimizer serial --deletion_minimizer "${RESULTS_DIR}/del_serial.pop"
run_minimizer mpi3   --deletion_minimizer "${RESULTS_DIR}/del_mpi3.pop"
run_minimizer mpi4   --deletion_minimizer "${RESULTS_DIR}/del_mpi4.pop"
compare_pops "${RESULTS_DIR}/del_serial.pop" "${RESULTS_DIR}/del_mpi3.pop" "DelMin np3" || any_fail=1
compare_pops "${RESULTS_DIR}/del_serial.pop" "${RESULTS_DIR}/del_mpi4.pop" "DelMin np4" || any_fail=1
verify_logical "$INPUT_POP" "${RESULTS_DIR}/del_mpi4.pop" minimize_deletions || any_fail=1

# --- Deletion minimizer (priority) ---
echo -e "\n${BLUE}Deletion minimizer (priority=ETH)${NC}"
PRIO_ARGS="--deletion_minimizer --deletion_priority=ETH"
run_minimizer serial --deletion_minimizer "${RESULTS_DIR}/del_prio_serial.pop" "--deletion_priority=ETH"
run_minimizer mpi3   --deletion_minimizer "${RESULTS_DIR}/del_prio_mpi3.pop" "--deletion_priority=ETH"
compare_pops "${RESULTS_DIR}/del_prio_serial.pop" "${RESULTS_DIR}/del_prio_mpi3.pop" "DelMinPrio np3" || any_fail=1
verify_logical "$INPUT_POP" "${RESULTS_DIR}/del_prio_mpi3.pop" minimize_deletions "--priority-model=ETH" || any_fail=1

# --- Fast deletion minimizer with verify ---
echo -e "\n${BLUE}Fast deletion minimizer (verify)${NC}"
FAST_ARGS="--deletion_minimizer --deletion_priority=ETH --fast_deletions --verify_fast_deletions"
run_minimizer serial --deletion_minimizer "${RESULTS_DIR}/del_fast_serial.pop" "--deletion_priority=ETH --fast_deletions --verify_fast_deletions"
run_minimizer mpi4   --deletion_minimizer "${RESULTS_DIR}/del_fast_mpi4.pop" "--deletion_priority=ETH --fast_deletions --verify_fast_deletions"
compare_pops "${RESULTS_DIR}/del_fast_serial.pop" "${RESULTS_DIR}/del_fast_mpi4.pop" "DelMinFast np4" || any_fail=1
verify_logical "$INPUT_POP" "${RESULTS_DIR}/del_fast_mpi4.pop" minimize_deletions "--priority-model=ETH" || any_fail=1

echo ""
if [ $any_fail -eq 0 ]; then
    echo -e "${GREEN}ALL MPI MINIMIZER TESTS PASSED${NC}"
    exit 0
else
    echo -e "${RED}SOME MPI MINIMIZER TESTS FAILED${NC}"
    exit 1
fi
