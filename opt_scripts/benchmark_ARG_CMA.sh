#!/bin/sh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --job-name=bench_CMA
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=20
#SBATCH --mem=25G
#SBATCH --output=bench_CMA.log

python benchmark_ARG_trees.py --CMA_params ../Analysis/
