#!/bin/bash
#SBATCH -J j70_gpu
#SBATCH -A dsi_dgx_iacc
#SBATCH -p interactive_gpu
#SBATCH --qos=dgx_iacc
#SBATCH --gres=gpu:nvidia_a100-sxm4-80gb:1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/%x_%j.log
# Generic GPU step in the wheelgpu environment:   sbatch -J NAME accre_jobs/gpu.sbatch 'COMMAND run in wheel_hasasia_examples (may use $PY_GPU)'
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_jobs/job70_env.sh
cd $WHE
nvidia-smi --query-gpu=name,driver_version,memory.used,memory.total --format=csv,noheader
echo "$1"; time bash -c "$1"
