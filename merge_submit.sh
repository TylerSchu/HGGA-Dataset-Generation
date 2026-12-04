#!/bin/bash
#SBATCH --job-name=HGGA_5k_merge
#SBATCH --account=ossama
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G                # Merge loads every partial archive into memory; bump if needed.
#SBATCH --time=01:00:00
#SBATCH --output=/work/ossama/tylersch/HGGA_V4/logs/merge_%j.out
#SBATCH --error=/work/ossama/tylersch/HGGA_V4/logs/merge_%j.err
# Submit AFTER the array job, chained on its job id:
#   ARRAY_ID=$(sbatch --parsable array_submit.sh)
#   sbatch --dependency=afterany:${ARRAY_ID} merge_submit.sh

cd /work/ossama/tylersch/HGGA_V4 || exit 1

module load matlab/R2025a || module load matlab

matlab -batch "merge_archives('partial_archives', 'mgadsm_pilot_5k.h5', 'archive_checkpoint_5k.mat')"
