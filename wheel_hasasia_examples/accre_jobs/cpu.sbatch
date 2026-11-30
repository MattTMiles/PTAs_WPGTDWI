#!/bin/bash
#SBATCH -J hsymt_cpu
#SBATCH -A taylor_group
#SBATCH -p batch
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 04:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/%x_%j.log
# Generic CPU step:   sbatch -J NAME accre_jobs/cpu.sbatch 'COMMAND run in wheel_hasasia_examples (may use $PY_AN, $PY_JAX, $PY_HOLO)'
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
cd $WHE
echo "$1"; time bash -c "$1"
