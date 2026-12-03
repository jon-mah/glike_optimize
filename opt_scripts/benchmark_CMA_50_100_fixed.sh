#!/bin/sh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --job-name=CMA_fix
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=20
#SBATCH --mem=50G
#SBATCH --array=50-100:10
#SBATCH --output=CMA_fixed_50_100_%A_%a.log

SLURM_ARRAY_TASK_ID=50

NUM_TREE=${SLURM_ARRAY_TASK_ID}
NUM_TREE_PREFIX="ntree_${NUM_TREE}_rep_${SLURM_ARRAY_TASK_ID}"

python simulate_and_fit_ARG.py --OPTIMIZER CMA_ES ../opt_results_CMA_ES_3G09_no_m1_50_100_fixed/$NUM_TREE_PREFIX --NUM_TREES $NUM_TREE --MODEL '3G09_no_m' --SEED 1 --KAPPA 10000 --FIXED_START
