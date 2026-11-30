#!/bin/bash
#SBATCH -J hsymt_t1
#SBATCH -A dsi_dgx_iacc
#SBATCH -p interactive_gpu
#SBATCH --qos=dgx_iacc
#SBATCH --gres=gpu:nvidia_a100-sxm4-80gb:1
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/t1_fisher_%j.log
# T1: PAPER_figures/job48b_run.py as it stands (116 pulsars, 200 realisations, five arms)
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
cd $HSYMT_ROOT/PAPER_figures
$PY_JAX -c "import jax;print('jax',jax.__version__,jax.devices())"
time $PY_JAX job48b_run.py
