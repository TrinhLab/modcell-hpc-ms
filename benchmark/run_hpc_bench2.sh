#!/bin/bash
#SBATCH -J modcell_benchmark_part2
#SBATCH --account=ISAAC-UTK0336
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --partition=long-gpu
#SBATCH --time=24:00:00
#SBATCH --error=/lustre/isaac24/scratch/gkhan2/modcell_temp/job.e%J
#SBATCH --output=/lustre/isaac24/scratch/gkhan2/modcell_temp/job.o%J
#SBATCH --qos=long-gpu
#SBATCH --gpus=0

# Now list your executable command/commands.
# Example for code compiled with a software module:

module load openmpi

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
# export SLURM_ACCOUNT="ISAAC-UTK0336"
# export SLURM_JOB_ACCOUNT="ISAAC-UTK0336"

hostname

cd /lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark
bash /lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark/run_benchmark.sh /lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark/cases_batch2.csv