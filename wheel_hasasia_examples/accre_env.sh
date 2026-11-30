# ACCRE port: source this in every job script (bash).  Cronus needs none of it: with HSYMT_ROOT unset the scripts use the cronus root.
export HSYMT_ROOT="${HSYMT_ROOT:-/data/taylor_group/matt_miles/HSYMT}"       # the ACCRE clone (group storage; the home quota is full)
export HSYMT_NB="${HSYMT_NB:-/data/taylor_group/matt_miles/HSYMT_env}"   # environments and caches (regenerable).  Group storage: /nobackup is not mounted on the DGX GPU nodes
export WHE="$HSYMT_ROOT/wheel_hasasia_examples"
# interpreters (cronus name -> ACCRE).  conda activate does not take effect in batch shells here: call by absolute path.
export PY_HOLO="$HSYMT_NB/envs/holodeck/bin/python"     # CW_lnL_check/.venv-holodeck : holodeck 1.5.2, Python 3.11 (skies)
export PY_GPU="$HSYMT_NB/envs/wheelgpu/bin/python"      # venvs/wheelgpu : the machine + cupy-cuda12x 14.2.0 (GPU fit); also discotech's role
export PY_AN="$HSYMT_NB/envs/wheelgpu/bin/python"       # conda sculpt, CPU side: numpy, scipy, matplotlib (analysis, CPU Fisher)
export PY_JAX="$HOME/miniforge3/envs/jug-gpu/bin/python"   # JAX GPU stack of REQUIREMENTS_FROZEN.md (jax 0.10.1, CUDA 12, Python 3.12)
export GPUPORT_NVIDIA="$HSYMT_NB/envs/wheelgpu/lib/python3.12/site-packages/nvidia"   # CUDA 12 wheels for gpuport_common.preload()
# ~/.bashrc points the JAX cache at a directory that does not exist on ACCRE; GPU JAX then dies in autotune.
export JAX_COMPILATION_CACHE_DIR="$HSYMT_NB/cache/jax"; mkdir -p "$JAX_COMPILATION_CACHE_DIR"
export CUPY_CACHE_DIR="$HSYMT_NB/cache/cupy"; mkdir -p "$CUPY_CACHE_DIR"
export MPLCONFIGDIR="$HSYMT_NB/cache/mpl"; mkdir -p "$MPLCONFIGDIR"
export MPLBACKEND=Agg
