#!/bin/bash
#
# Unified benchmark script for both modcell and modcell3
# Runs MPI jobs with 16 cores
#
# Usage: ./run_benchmark.sh <csv_file>
# Example: ./run_benchmark.sh ../run_files/ecoli-gem-148/wgcp/wgcp_short/run_file_1.csv
#

set -e

if [ $# -eq 0 ]; then
    echo "Error: No CSV file specified"
    echo "Usage: $0 <csv_file>"
    echo "Example: $0 ../run_files/run_file_1.csv"
    exit 1
fi

BATCH_FILE="$1"

if [ ! -f "$BATCH_FILE" ]; then
    echo "Error: File '$BATCH_FILE' not found"
    exit 1
fi

MODCELLHPC_PATH="/nfs/home/gkhan2/ModCell/modcell-hpc"
MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
BENCHMARK_BASE="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark"
CLP_LIB="/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/Clp_install/lib"

# Clp (and other optional solvers) are linked dynamically; ensure runtime lookup works under srun.
export LD_LIBRARY_PATH="${CLP_LIB}:${LD_LIBRARY_PATH:-}"

CROSSOVER_PROB=0.8
MUTATION_PROB=0.05
N_CORES=4

cleanup_pop_shards() {
    local output_base="$1"
    rm -f "${output_base}.pop_"*
}

wgcp_alpha_beta() {
    case "$1" in
        ecoli-gem) echo "4 1" ;; # change this with matching alpha-beta according to case
        ecoli-gem-148) echo "6 2" ;; # change this with matching alpha-beta according to case
        *)
            echo "ERROR: Unknown prob_name for wgcp initial population: $1" >&2
            return 1
            ;;
    esac
}

build_run_stem() {
    local objective="$1"
    local prog="$2"
    local solv="$3"
    local prob="$4"
    local pop="$5"
    local a="$6"
    local b="$7"
    local profile="$8"
    local rep="$9"

    if [ -n "$profile" ]; then
        echo "${objective}_${prog}_${solv}_${prob}_${pop}_a${a}_b${b}_${profile}_r${rep}"
    else
        echo "${objective}_${prog}_${solv}_${prob}_${pop}_a${a}_b${b}_r${rep}"
    fi
}

NUM_CASES=$(tail -n +2 "$BATCH_FILE" | wc -l)

echo "========================================"
echo "Starting Benchmark Runs"
echo "CSV File: ${BATCH_FILE}"
echo "Number of cases: ${NUM_CASES}"
echo "========================================"
echo ""

echo "Processing ${BATCH_FILE}..."

tail -n +2 "${BATCH_FILE}" | tr -d '\r' | while IFS=, read -r program objective_type solver population_size prob_name alpha beta solver_params_profile solver_params_folder problem_folder output_folder n_generations runtime replicate; do
    INPUT_PATH="${problem_folder%/}/"
    RESULTS_PATH="${output_folder%/}/"
    mkdir -p "$RESULTS_PATH"

    if [ -n "$solver_params_profile" ]; then
        RUN_STEM=$(build_run_stem "$objective_type" "$program" "$solver" "$prob_name" "$population_size" "$alpha" "$beta" "$solver_params_profile" "$replicate")
    else
        RUN_STEM=$(build_run_stem "$objective_type" "$program" "$solver" "$prob_name" "$population_size" "$alpha" "$beta" "" "$replicate")
    fi
    OUTPUT_BASE="${RESULTS_PATH}${RUN_STEM}"
    OUTPUT_POP="${OUTPUT_BASE}.pop"
    OUTPUT_CSV="${OUTPUT_BASE}.csv"
    OUTPUT_LOG="${OUTPUT_BASE}.log"

    SOLVER_PARAMS_ARGS=()
    if [ -n "$solver_params_folder" ] && [ "$solver" != "glpk" ] && [ "$solver" != "clp" ]; then
        SOLVER_PARAMS_ARGS=(--solver-params-dir="$solver_params_folder")
    fi

    if [ "$program" = "modcell" ]; then
        echo "Running: ${RUN_STEM}"
        echo "  input=${INPUT_PATH}  runtime=${runtime}s  replicate=${replicate}"

        srun --export=ALL -n ${N_CORES} modcell "$INPUT_PATH" "$OUTPUT_POP" \
            --objective_type="$objective_type" \
            --alpha="$alpha" \
            --beta="$beta" \
            --population_size="$population_size" \
            --n_generations="$n_generations" \
            --max_run_time="$runtime" \
            --crossover_probability="$CROSSOVER_PROB" \
            --mutation_probability="$MUTATION_PROB" \
            < /dev/null > "$OUTPUT_LOG" 2>&1

        sh "${MODCELLHPC_PATH}/io/popmerge.sh" "$RESULTS_PATH" "$RUN_STEM"
        cleanup_pop_shards "$OUTPUT_BASE"
        python "${MODCELLHPC_PATH}/io/pop2csv.py" "$INPUT_PATH" "$OUTPUT_POP" -o "$OUTPUT_CSV" --alpha="$alpha"

    elif [ "$program" = "modcell3" ]; then
        echo "Running: ${RUN_STEM}"
        echo "  input=${INPUT_PATH}  solver=${solver}  runtime=${runtime}s  replicate=${replicate}  params=${solver_params_folder:-none}"

        INITIAL_POP_ARGS=()
        if [ "$objective_type" = "sgcp" ]; then
            read -r wgcp_alpha wgcp_beta <<< "$(wgcp_alpha_beta "$prob_name")"
            if [ -n "$solver_params_profile" ]; then
                WGCP_STEM=$(build_run_stem "wgcp" "$program" "$solver" "$prob_name" "$population_size" "$wgcp_alpha" "$wgcp_beta" "$solver_params_profile" "$replicate")
            else
                WGCP_STEM=$(build_run_stem "wgcp" "$program" "$solver" "$prob_name" "$population_size" "$wgcp_alpha" "$wgcp_beta" "" "$replicate")
            fi
            results_suffix=$(echo "${prob_name#ecoli-}" | tr '-' '_')
            INITIAL_POP_BASE="${BENCHMARK_BASE}/results_${results_suffix}"
            INITIAL_POP="${INITIAL_POP_BASE}/${WGCP_STEM}.pop"
            if [ ! -f "$INITIAL_POP" ]; then
                echo "  ERROR: wgcp initial population not found: ${INITIAL_POP}"
                exit 1
            fi
            echo "  initial_population=${INITIAL_POP}"
            INITIAL_POP_ARGS=(--initial_population="$INITIAL_POP")
        fi

        srun --export=ALL -n ${N_CORES} "${MODCELLHPC3_PATH}/src/modcell3" "$INPUT_PATH" "$OUTPUT_POP" \
            --solver="$solver" \
            --objective_type="$objective_type" \
            --alpha="$alpha" \
            --beta="$beta" \
            --population_size="$population_size" \
            --n_generations="$n_generations" \
            --max_run_time="$runtime" \
            --crossover_probability="$CROSSOVER_PROB" \
            --mutation_probability="$MUTATION_PROB" \
            --print-interval=1 \
            "${SOLVER_PARAMS_ARGS[@]}" \
            "${INITIAL_POP_ARGS[@]}" \
            < /dev/null > "$OUTPUT_LOG" 2>&1

        sh "${MODCELLHPC3_PATH}/io/popmerge.sh" "$RESULTS_PATH" "$RUN_STEM"
        cleanup_pop_shards "$OUTPUT_BASE"
        python "${MODCELLHPC3_PATH}/io/pop2csv.py" "$INPUT_PATH" "$OUTPUT_POP" -o "$OUTPUT_CSV" --alpha="$alpha"

    else
        echo "Error: Unknown program '${program}' in ${BATCH_FILE}"
        exit 1
    fi

    echo "  ✓ Completed: ${OUTPUT_BASE}"
done

echo ""
echo "========================================"
echo "All benchmark runs completed!"
echo "========================================"
