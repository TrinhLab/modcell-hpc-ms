#!/bin/bash
#
# Run module minimizer with all solvers (modcell + modcell3 with 6 solvers)
# Total: 7 runs
#

set -e

test_path="${MODCELLHPC3_PATH}/test_all/min_1"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-core/"
input_csv="${test_path}/out.csv"
output_pop="${test_path}/out.pop"

# Test parameters
objective_type="sgcp"
alpha=5
beta=2

# Generate .pop file from input CSV
echo "Generating initial population from CSV..."
python "${MODCELLHPC3_PATH}/io/csv2pop.py" "$problem_path" "$input_csv" -o "$output_pop"

population_size=$(grep -c "#INDIVIDUAL" < "$output_pop")
echo "Population size: $population_size"
echo ""

# Array of solvers: modcell (glpk only) + modcell3 (6 solvers)
SOLVERS=("modcell" "glpk" "gurobi" "cplex" "highs" "scip" "mosek")

for SOLVER in "${SOLVERS[@]}"; do
    if [ "$SOLVER" = "modcell" ]; then
        echo "========================================"
        echo "Running module minimizer with modcell (glpk)"
        echo "========================================"
        
        minimized_pop="${test_path}/min_out_modcell.pop"
        output_csv="${test_path}/min_out_modcell.csv"
        output_log="${test_path}/min_out_modcell.log"
        
        modcell "$problem_path" "$minimized_pop" \
            --initial_population="$output_pop" \
            --objective_type="$objective_type" \
            --alpha="$alpha" \
            --beta="$beta" \
            --population_size="$population_size" \
            --minimize_modules \
            > "$output_log" 2>&1
        
    else
        echo "========================================"
        echo "Running module minimizer with modcell3 --solver=${SOLVER}"
        echo "========================================"
        
        minimized_pop="${test_path}/min_out_${SOLVER}.pop"
        output_csv="${test_path}/min_out_${SOLVER}.csv"
        output_log="${test_path}/min_out_${SOLVER}.log"
        
        "${MODCELLHPC3_PATH}/src/modcell3" "$problem_path" "$minimized_pop" \
            --solver="$SOLVER" \
            --initial_population="$output_pop" \
            --objective_type="$objective_type" \
            --alpha="$alpha" \
            --beta="$beta" \
            --population_size="$population_size" \
            --minimize_modules \
            > "$output_log" 2>&1
    fi
    
    # Generate CSV from minimized population
    python "${MODCELLHPC3_PATH}/io/pop2csv.py" "$problem_path" "$minimized_pop" -o "$output_csv" -a "$alpha"
    
    # Show results
    echo "Output files:"
    echo "  - $minimized_pop"
    echo "  - $output_csv"
    echo "  - $output_log"
    
    rawlines=$(wc -l < "$output_csv")
    lines=$((rawlines-1))
    echo "Solutions: $lines"
    echo "Checksum: $(sha256sum "$output_csv" | awk '{print $1}')"
    echo ""
done

echo "========================================"
echo "All module minimizer runs completed!"
echo "Total runs: 7 (1 modcell + 6 modcell3)"
echo "========================================"
