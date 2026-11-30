#!/bin/bash
#SBATCH -J hsymt_48c
#SBATCH -A dsi_dgx_iacc
#SBATCH -p interactive_gpu
#SBATCH --qos=dgx_iacc
#SBATCH --gres=gpu:nvidia_a100-sxm4-80gb:1
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/job48c_%j.log
# Part 5a: Job 48c (135 pulsars, per-pulsar R)
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
cd $HSYMT_ROOT/PAPER_figures
$PY_JAX -c "import jax;print('jax',jax.__version__,jax.devices())"
time $PY_JAX job48c_run.py
