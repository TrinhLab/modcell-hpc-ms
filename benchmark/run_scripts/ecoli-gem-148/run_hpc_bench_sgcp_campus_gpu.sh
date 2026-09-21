#!/bin/bash
#SBATCH -J modcell_bench_ecoli_gem_148_sgcp_campus_gpu
#SBATCH --account=ISAAC-UTK0336
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --partition=campus-gpu
#SBATCH --time=3:00:00
#SBATCH --array=26-28
#SBATCH --error=/lustre/isaac24/scratch/gkhan2/modcell_temp/ecoli-gem-148_sgcp_campus_gpu.e%A_%a
#SBATCH --output=/lustre/isaac24/scratch/gkhan2/modcell_temp/ecoli-gem-148_sgcp_campus_gpu.o%A_%a
#SBATCH --qos=campus-gpu
#SBATCH --gpus=0
#SBATCH --constraint=cascadelake

module load openmpi

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

BENCHMARK_DIR="/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark"
RUN_FILE="${BENCHMARK_DIR}/run_files/ecoli-gem-148/sgcp/sgcp_short/run_file_${SLURM_ARRAY_TASK_ID}.csv"

if [ ! -f "${RUN_FILE}" ]; then
    echo "Skipping missing run file (archived or absent): ${RUN_FILE}"
    exit 0
fi


hostname
echo "Case ecoli-gem-148, array task ${SLURM_ARRAY_TASK_ID}: ${RUN_FILE}"

cd "${BENCHMARK_DIR}"
bash "${BENCHMARK_DIR}/run_scripts/run_benchmark.sh" "${RUN_FILE}"
