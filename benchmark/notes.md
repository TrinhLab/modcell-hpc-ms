In benchmark folder, create a run_benchmark.sh file. Where this needs to be done:
run several tests using ecoli-gem in cases folder. That is the problem path.

take inspiration from test_all folder and run_benchmark_primary script.

objective_type='wgcp','sgcp'
alpha=6
beta=2
population_size=100,200,300
n_generations=10000000000
crossover_probability=0.8
mutation_probability=0.05
max_run_time=3600
prob_name = "ec20"
solvers are glpk, gurobi, cplex, highs, mosek, scip
for modcell, only glpk available and no need to specify solver in the run.
for modcell3, glpk, gurobi, cplex, highs, mosek, scip are available. will need to specify solver=solver_name

In total, there will be 7x2=14 runs in total. You can do a loop if you want.

the outputs should be saved as {objective_type}_modcell_glpk_{prob_name}.csv, {objective_type}_modcell_glpk_{prob_name}_{population_size}.pop for modcell 
{objective_type}_modcell3_{solver}_{prob_name}_{population_size}.csv, {objective_type}_modcell3_{prob_name}_{population_size}.pop in the benchmark folder. create a subfolder called results to save all results.

use 32 cores 
# example command:
srun -n 32 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size=200 --n_generations=100000000 --max_run_time=3600 --crossover_probability=0.8 --mutation_probability=0.05 < /dev/null 

srun -n 32 ${MODCELLHPC3_PATH}/src/modcell "$input_path" "$output_path" --solver=gurobi --alpha="$alpha" --beta="$beta" --population_size=200 --n_generations=100000000 --max_run_time=3600 --crossover_probability=0.8 --mutation_probability=0.05 < /dev/null

# merge pop files into one
sh /nfs/home/gkhan2/ModCell/modcell-hpc/io/popmerge.sh "$output_folder" "${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}"

# convert to csv
python "/nfs/home/gkhan2/ModCell/modcell-hpc/io/pop2csv.py" $input_path $output_path -o $output_csv_path --alpha="$alpha"

At the end a log file is needed to save all the output from command line. Which will be needed for analysis. its name can be formatted like the csv and pop files.

Create a folder holding the script. Create a csv file with all the case description, I think there would be 42 of them. Write the main script in a way that it can read from csv and perform mdocell/modcell3 runs. There needs to be 2 csvs each csv should have 21 cases.