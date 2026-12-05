#!/bin/bash
#SBATCH --job-name=sv_scenario_fixed
#SBATCH --account=project_2001274
#SBATCH --partition=small            # max 72h, 384 CPU, 1 node, 1500GB max mem; test for max 15min
#SBATCH --time=48:00:00              # Max. duration of the job
#SBATCH --nodes=1                    # Compute nodes
#SBATCH --ntasks=1                   # Number of tasks
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=3000M
#SBATCH --output=slurm-%j.out

# Run on roihu-cpu.csc.fi M/L node (AMD Turin 9965, 2 x 192 cores (x86) @ 2.25 GHz)

module load julia

srun julia -t 14 --project=. -e 'N=43; include("stochastic_volatility_leverage/sv_scenario_fixed_N.jl")'
