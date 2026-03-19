#!/bin/bash
# Quick 5-minute test to validate Gurobi optimization

problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
results_path="${MODCELLHPC3_PATH}/benchmark/quick_test_results"
mkdir -p "$results_path"

# Test parameters
objective_type="wgcp"
alpha=6
beta=2
population_size=100
n_generations=10000000000
crossover_probability=0.8
mutation_probability=0.05
max_run_time=300  # 5 minutes

echo "============================================"
echo "Quick Performance Test (5 min each)"
echo "============================================"
echo ""

# Test 1: GLPK
echo "Test 1/2: ModCell C++ with GLPK..."
${MODCELLHPC3_PATH}/src/modcell3 "$problem_path" "${results_path}/out_glpk.pop" \
    --objective_type="$objective_type" --solver=glpk \
    --alpha="$alpha" --beta="$beta" --population_size=$population_size \
    --n_generations=$n_generations --max_run_time=$max_run_time \
    --crossover_probability=$crossover_probability \
    --mutation_probability=$mutation_probability \
    < /dev/null 2>&1 | tee "${results_path}/glpk.log"

glpk_gens=$(grep "Generation:" "${results_path}/glpk.log" | tail -1 | awk '{print $3}' | sed 's/Generation://')
echo "GLPK: $glpk_gens generations"

# Test 2: Gurobi
echo ""
echo "Test 2/2: ModCell C++ with Gurobi..."
${MODCELLHPC3_PATH}/src/modcell3 "$problem_path" "${results_path}/out_grb.pop" \
    --objective_type="$objective_type" --solver=gurobi \
    --alpha="$alpha" --beta="$beta" --population_size=$population_size \
    --n_generations=$n_generations --max_run_time=$max_run_time \
    --crossover_probability=$crossover_probability \
    --mutation_probability=$mutation_probability \
    < /dev/null 2>&1 | tee "${results_path}/grb.log"

grb_gens=$(grep "Generation:" "${results_path}/grb.log" | tail -1 | awk '{print $3}' | sed 's/Generation://')
echo "Gurobi: $grb_gens generations"

# Results
echo ""
echo "============================================"
echo "GLPK:   $glpk_gens gen"
echo "Gurobi: $grb_gens gen"
if [ ! -z "$glpk_gens" ] && [ ! -z "$grb_gens" ]; then
    speedup=$(echo "scale=2; $grb_gens / $glpk_gens" | bc)
    echo "Speedup: ${speedup}x"
fi
