#!/bin/bash
# Benchmark script comparing modcell (C version) vs modcell3 (C++ version)
# Tests on ecoli-gem problem set

# Parameters
benchmark_path="${MODCELLHPC3_PATH}/benchmark"
results_path="${benchmark_path}/results"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"

# Run parameters
objective_type="wgcp"
alpha=6
beta=2
population_size=300
n_generations=10000000000
crossover_probability=0.8
mutation_probability=0.05
max_run_time=3600
n_cores=32

# Create results directory
mkdir -p "$results_path"

# output_pop="${results_path}/out_modcell.pop"
# output_csv="${results_path}/out_modcell.csv"
# log_file="${results_path}/modcell_c.log"

# Run modcell with srun
# srun -n $n_cores ${MODCELLHPC_PATH}/src/modcell "$problem_path" "$output_pop" \
#     --objective_type="$objective_type" \
#     --alpha="$alpha" \
#     --beta="$beta" \
#     --population_size=$population_size \
#     --n_generations=$n_generations \
#     --max_run_time=$max_run_time \
#     --crossover_probability=$crossover_probability \
#     --mutation_probability=$mutation_probability \
#     < /dev/null 2>&1 | tee "$log_file"

# echo "Merging population files..."
# sh ${MODCELLHPC_PATH}/io/popmerge.sh "$results_path/" "out_modcell" | tee -a "$log_file"

# echo "Cleaning up individual population files..."
# rm -f "${results_path}/out_modcell.pop_"*

# echo "Converting to CSV..."
# python ${MODCELLHPC_PATH}/io/pop2csv.py "$problem_path" "$output_pop" -o "$output_csv" --alpha="$alpha" 2>&1 | tee -a "$log_file"

# echo "modcell (C version) completed at $(date)"
# echo "Output saved to: $output_csv"
# echo "Log saved to: $log_file"

output_pop="${results_path}/out_modcell3_grb.pop"
output_csv="${results_path}/out_modcell3_grb.csv"
log_file="${results_path}/modcell_cpp_grb.log"

# Run modcell3 with srun
srun -n $n_cores ${MODCELLHPC3_PATH}/src/modcell3 "$problem_path" "$output_pop" \
    --objective_type="$objective_type" \
    --solver=gurobi \
    --alpha="$alpha" \
    --beta="$beta" \
    --population_size=$population_size \
    --n_generations=$n_generations \
    --max_run_time=$max_run_time \
    --crossover_probability=$crossover_probability \
    --mutation_probability=$mutation_probability \
    < /dev/null 2>&1 | tee "$log_file"

echo "Merging population files..."
sh ${MODCELLHPC3_PATH}/io/popmerge.sh "$results_path/" "out_modcell3_grb" | tee -a "$log_file"

echo "Cleaning up individual population files..."
rm -f "${results_path}/out_modcell3_grb.pop_"*

echo "Converting to CSV..."
python ${MODCELLHPC3_PATH}/io/pop2csv.py "$problem_path" "$output_pop" -o "$output_csv" --alpha="$alpha" 2>&1 | tee -a "$log_file"

echo "modcell3 (C++ version) completed at $(date)"
echo "Output saved to: $output_csv"
echo "Log saved to: $log_file"

# ============================================
# Summary
# ============================================
echo ""
echo "=========================================="
echo "Benchmark Complete!"
echo "=========================================="
echo "Results directory: $results_path"
echo ""
# echo "modcell (C) outputs:"
# echo "  - ${results_path}/out_modcell.pop"
# echo "  - ${results_path}/out_modcell.csv"
# echo "  - ${results_path}/modcell_c.log"
echo ""
echo "modcell3 (C++) outputs:"
echo "  - ${results_path}/out_modcell3_grb.pop"
echo "  - ${results_path}/out_modcell3_grb.csv"
echo "  - ${results_path}/modcell_cpp_grb.log"
echo ""

echo "=========================================="
