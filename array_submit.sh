#!/bin/bash
#SBATCH --job-name=HGGA_5k_array
#SBATCH --account=ossama
#SBATCH --array=1-600%30         # Throttled to 30 concurrent tasks -- adjust %K to your
                                  # available concurrent MATLAB + Global Optimization Toolbox
                                  # + Optimization Toolbox license seats. Ask your admin if unsure.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1        # Each task is one lightweight independent MATLAB process now;
                                  # parallelism comes from the array, not an in-task parpool.
#SBATCH --mem=4G
#SBATCH --time=02:00:00          # Per-campaign two-phase budget; raise if phase1+phase2 runs long.
#SBATCH --output=/work/ossama/tylersch/HGGA_V4/logs/campaign_%A_%a.out
#SBATCH --error=/work/ossama/tylersch/HGGA_V4/logs/campaign_%A_%a.err

cd /work/ossama/tylersch/HGGA_V4 || exit 1
mkdir -p logs partial_archives

module load matlab/R2025a || module load matlab

matlab -batch "run_one_campaign(${SLURM_ARRAY_TASK_ID})"
