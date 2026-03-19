#!/bin/bash
# Test dependent
TEST_N="13"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
prodnet_path="${MODCELL2_PATH}/problems/ecoli-gem/prodnet-known-l.mat"
ini_pop_file=""

# Parameters
objective_type="sgcp"
alpha=8
beta=1
population_size=100
n_generations=100
seed=0
crossover_probability=0.8
mutation_probability=0.05
max_run_time=7200

#
test_path="${MODCELLHPC3_PATH}/test_gurobi/${TEST_N}"
output_file="${test_path}/out.pop"
output_file_csv="${test_path}/out.csv"

# # Run modcell
# eval "${MODCELLHPC3_PATH}/src/modcell3 $problem_path $output_file --solver=gurobi --initial_population=$ini_pop_file --objective_type=$objective_type --alpha=$alpha --beta=$beta --population_size=$population_size --n_generations=$n_generations --seed=$seed --crossover_probability=$crossover_probability --mutation_probability=$mutation_probability --max_run_time=$max_run_time" || exit

# # Convert ouput
# eval "python ${MODCELLHPC3_PATH}/io/pop2csv.py $problem_path $output_file -o $output_file_csv -a $alpha" || exit

# Check with matlab
eval "matlab -batch \"addpath(genpath('${MODCELL2_PATH}')); addpath(genpath('${MODCELLHPC3_PATH}/test_gurobi')); initCobraToolbox(false); test_objectives('${output_file_csv}', '${prodnet_path}', 'sGCP');\""
