#!/bin/bash
#SBATCH -J hsymt_t2
#SBATCH -A taylor_group
#SBATCH -p batch
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/t2_map_%j.log
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
cd $WHE
$PY_JAX -c "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__)"
$PY_JAX accre_jobs/t2_map.py 16
