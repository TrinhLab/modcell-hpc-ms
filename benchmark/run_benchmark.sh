#!/bin/bash
#
# Unified benchmark script for both modcell and modcell3
# Runs MPI jobs with 32 cores
# 
# Usage: ./run_benchmark.sh <csv_file>
# Example: ./run_benchmark.sh cases_batch1.csv
#

set -e

# Check if CSV file argument is provided
if [ $# -eq 0 ]; then
    echo "Error: No CSV file specified"
    echo "Usage: $0 <csv_file>"
    echo "Example: $0 cases_batch1.csv"
    exit 1
fi

BATCH_FILE="$1"

# Check if the file exists
if [ ! -f "$BATCH_FILE" ]; then
    echo "Error: File '$BATCH_FILE' not found"
    exit 1
fi

MODCELLHPC_PATH="/nfs/home/gkhan2/ModCell/modcell-hpc"
MODCELLHPC3_PATH="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3"
BENCHMARK_PATH="${MODCELLHPC3_PATH}/benchmark"
RESULTS_PATH="${BENCHMARK_PATH}/results"

# Fixed parameters
N_GENERATIONS=10000000000
MAX_RUN_TIME=3600
CROSSOVER_PROB=0.8
MUTATION_PROB=0.05
N_CORES=32

# Create results directory
mkdir -p "$RESULTS_PATH"

# Count number of cases (excluding header)
NUM_CASES=$(tail -n +2 "$BATCH_FILE" | wc -l)

echo "========================================"
echo "Starting Benchmark Runs"
echo "CSV File: ${BATCH_FILE}"
echo "Number of cases: ${NUM_CASES}"
echo "========================================"
echo ""

# Process the CSV file
echo "Processing ${BATCH_FILE}..."

tail -n +2 "${BATCH_FILE}" | while IFS=, read -r program objective_type solver population_size prob_name alpha beta; do
        
        # Construct input path using prob_name from CSV (with trailing slash)
        INPUT_PATH="${MODCELLHPC3_PATH}/cases/${prob_name}/"
        
        if [ "$program" = "modcell" ]; then
            echo "Running: ${objective_type} with modcell (glpk) pop=${population_size} alpha=${alpha} prob=${prob_name}"
            
            OUTPUT_BASE="${RESULTS_PATH}/${objective_type}_modcell_glpk_${prob_name}_${population_size}"
            OUTPUT_POP="${OUTPUT_BASE}.pop"
            OUTPUT_CSV="${OUTPUT_BASE}.csv"
            OUTPUT_LOG="${OUTPUT_BASE}.log"
            
            srun --export=ALL -n ${N_CORES} modcell "$INPUT_PATH" "$OUTPUT_POP" \
                --objective_type="$objective_type" \
                --alpha="$alpha" \
                --beta="$beta" \
                --population_size="$population_size" \
                --n_generations="$N_GENERATIONS" \
                --max_run_time="$MAX_RUN_TIME" \
                --crossover_probability="$CROSSOVER_PROB" \
                --mutation_probability="$MUTATION_PROB" \
                < /dev/null > "$OUTPUT_LOG" 2>&1
            
            sh "${MODCELLHPC_PATH}/io/popmerge.sh" "$RESULTS_PATH/" "${objective_type}_modcell_glpk_${prob_name}_${population_size}"
            python "${MODCELLHPC_PATH}/io/pop2csv.py" "$INPUT_PATH" "$OUTPUT_POP" -o "$OUTPUT_CSV" --alpha="$alpha"
            
        else  # modcell3
            echo "Running: ${objective_type} with modcell3 --solver=${solver} pop=${population_size} alpha=${alpha} prob=${prob_name}"
            
            OUTPUT_BASE="${RESULTS_PATH}/${objective_type}_modcell3_${solver}_${prob_name}_${population_size}"
            OUTPUT_POP="${OUTPUT_BASE}.pop"
            OUTPUT_CSV="${OUTPUT_BASE}.csv"
            OUTPUT_LOG="${OUTPUT_BASE}.log"
            
            srun --export=ALL -n ${N_CORES} ${MODCELLHPC3_PATH}/src/modcell3 "$INPUT_PATH" "$OUTPUT_POP" \
                --solver="$solver" \
                --objective_type="$objective_type" \
                --alpha="$alpha" \
                --beta="$beta" \
                --population_size="$population_size" \
                --n_generations="$N_GENERATIONS" \
                --max_run_time="$MAX_RUN_TIME" \
                --crossover_probability="$CROSSOVER_PROB" \
                --mutation_probability="$MUTATION_PROB" \
                < /dev/null > "$OUTPUT_LOG" 2>&1
            
            sh "${MODCELLHPC3_PATH}/io/popmerge.sh" "$RESULTS_PATH/" "${objective_type}_modcell3_${solver}_${prob_name}_${population_size}"
            python "${MODCELLHPC3_PATH}/io/pop2csv.py" "$INPUT_PATH" "$OUTPUT_POP" -o "$OUTPUT_CSV" --alpha="$alpha"
        fi
        
        echo "  ✓ Completed: ${OUTPUT_BASE}"
    done

echo ""
echo "========================================"
echo "All benchmark runs completed!"
echo "Results saved in: ${RESULTS_PATH}"
echo "========================================"
