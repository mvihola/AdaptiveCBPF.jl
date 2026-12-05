#!/bin/bash
#SBATCH --job-name=noisy_ar1_scenario
#SBATCH --account=project_2001274
#SBATCH --partition=small            # max 72h, 384 CPU, 1 node, 1500GB max mem; test for max 15min
#SBATCH --time=48:00:00              # Max. duration of the job
#SBATCH --nodes=1                    # Compute nodes
#SBATCH --ntasks=1                   # Number of tasks
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=1000M
#SBATCH --output=slurm-%j.out

# Run on roihu-cpu.csc.fi M/L node (AMD Turin 9965, 2 x 192 cores (x86) @ 2.25 GHz)
# sbatch noisy_ar1_scenario_bootstrap.sh

module load julia

srun julia -t 14 --project=. -e 'N=76:375; include("linear_gaussian/noisy_ar1_scenario_bootstrap_sweep_N.jl")'
