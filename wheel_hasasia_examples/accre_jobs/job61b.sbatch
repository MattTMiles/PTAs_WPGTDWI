#!/bin/bash
#SBATCH -J hsymt_61b
#SBATCH -A taylor_group
#SBATCH -p batch
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 06:00:00
#SBATCH --array=0-4
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/job61b_%a_%A.log
# Part 5b: Job 61b, one arm per array task (5 processes x 3 threads)
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
cd $WHE
ARMS=(n34 n68 n135 n270 n540 ipta)
export JOB61_THREADS=3
$PY_JAX -c "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__)"
$PY_JAX job61b_fisher.py run ${ARMS[$SLURM_ARRAY_TASK_ID]}
