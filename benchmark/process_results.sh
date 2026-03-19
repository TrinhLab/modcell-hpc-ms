#!/bin/bash
# Post-process benchmark CSVs: csv2pop → module minimization → pop2csv
#                               → mc_coalesce_modules → mc_shiftindex
#
# Input CSVs are already non-dominated and genotype-unique (output of pop2csv).
# Each case uses its own binary/solver so that module minimization LP evaluations
# match the solver that produced the population.
#
# Usage:
#   bash process_results.sh [results_path]
#   results_path defaults to ${MODCELLHPC3_PATH}/benchmark/results
#
# Outputs (in results_path/processed/):
#   modcell.csv          – modcell (C, GLPK)
#   modcell3.csv         – modcell3 (C++, GLPK)
#   modcell3_grb.csv     – modcell3 (C++, Gurobi)
# Intermediates saved to results_path/processed/backup/ for inspection.

set -e

PY="/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python"
PROBLEM_PATH="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
RESULTS_PATH="${1:-${MODCELLHPC3_PATH}/benchmark/results}"
OUT_PATH="${RESULTS_PATH}/processed"
BACKUP="${OUT_PATH}/backup"

ALPHA=6
BETA=2
OBJECTIVE_TYPE="wgcp"

mkdir -p "$OUT_PATH" "$BACKUP"
LOG="${BACKUP}/process.log"
echo "=== Starting processing - $(date) ===" | tee "$LOG"

# ── Case definitions: "label  input_csv  binary  extra_solver_args" ────────────
declare -a LABELS=("modcell"    "modcell3"    "modcell3_grb")
declare -a INPUTS=("out_modcell.csv" "out_modcell3.csv" "out_modcell3_grb.csv")
declare -a BINS=("${MODCELLHPC_PATH}/src/modcell"
                 "${MODCELLHPC3_PATH}/src/modcell3"
                 "${MODCELLHPC3_PATH}/src/modcell3")
declare -a SOLVER_ARGS=(""  "--solver=glpk"  "--solver=gurobi")

# ── Per-case processing ─────────────────────────────────────────────────────────
for i in 0 1 2; do
    LABEL="${LABELS[$i]}"
    INPUT_CSV="${RESULTS_PATH}/${INPUTS[$i]}"
    BINARY="${BINS[$i]}"
    SOLVER_ARG="${SOLVER_ARGS[$i]}"

    echo "" | tee -a "$LOG"
    echo "=== Processing ${LABEL} - $(date) ===" | tee -a "$LOG"

    if [ ! -f "$INPUT_CSV" ]; then
        echo "Warning: ${INPUT_CSV} not found, skipping." | tee -a "$LOG"
        continue
    fi

    # Temp files (unique per case to allow future parallelisation)
    INTERM_POP="${BACKUP}/t_interm_${LABEL}.pop"
    MINIMIZED_POP="${BACKUP}/t_min_${LABEL}.pop"

    # Step 1 – CSV → pop (csv2pop uses the already-clean CSV as initial population)
    echo "[1/4] csv2pop..." | tee -a "$LOG"
    $PY "${MODCELLHPC3_PATH}/io/csv2pop.py" \
        "$PROBLEM_PATH" "$INPUT_CSV" \
        -o "$INTERM_POP" 2>&1 | tee -a "$LOG"

    # Step 2 – Module minimization (beta >= 1)
    POPULATION_SIZE=$(grep -c "#INDIVIDUAL" < "$INTERM_POP")
    echo "[2/4] Module minimizer (${POPULATION_SIZE} individuals)..." | tee -a "$LOG"
    $BINARY \
        "$PROBLEM_PATH" "$MINIMIZED_POP" \
        --initial_population="$INTERM_POP" \
        --objective_type="$OBJECTIVE_TYPE" \
        --alpha="$ALPHA" --beta="$BETA" \
        --population_size="$POPULATION_SIZE" \
        --minimize_modules \
        $SOLVER_ARG \
        < /dev/null 2>&1 | tee -a "$LOG"

    # Step 3 – Minimized pop → CSV (re-applies non-domination filter)
    MINIMIZED_CSV="${BACKUP}/${LABEL}_minimized.csv"
    echo "[3/4] pop2csv..." | tee -a "$LOG"
    $PY "${MODCELLHPC3_PATH}/io/pop2csv.py" \
        "$PROBLEM_PATH" "$MINIMIZED_POP" \
        --alpha="$ALPHA" \
        -o "$MINIMIZED_CSV" 2>&1 | tee -a "$LOG"

    # Step 4a – Coalesce modules
    COALESCED_CSV="${BACKUP}/${LABEL}_coal.csv"
    echo "[4/4] mc_coalesce_modules..." | tee -a "$LOG"
    $PY "${MODCELLHPC3_PATH}/tools/mc_coalesce_modules.py" \
        "$MINIMIZED_CSV" \
        -o "$COALESCED_CSV" 2>&1 | tee -a "$LOG"

    # Step 4b – Shift index (1-based for downstream tools)
    SHIFTED_CSV="${BACKUP}/${LABEL}_shift.csv"
    $PY "${MODCELLHPC3_PATH}/tools/mc_shiftindex.py" \
        "$COALESCED_CSV" \
        -o "$SHIFTED_CSV" 2>&1 | tee -a "$LOG"

    # Move final file to output directory
    mv "$SHIFTED_CSV" "${OUT_PATH}/${LABEL}.csv"

    echo "Completed ${LABEL} - $(date)" | tee -a "$LOG"
done

echo "" | tee -a "$LOG"
echo "=== All processing completed - $(date) ===" | tee -a "$LOG"
echo "Final CSVs: ${OUT_PATH}/"
echo "Intermediates + log: ${BACKUP}/"
