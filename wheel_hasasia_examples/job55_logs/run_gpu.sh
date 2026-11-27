#!/bin/bash
# one GPU process at a time: every GPU launch goes through this wrapper (flock on one lock file)
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
export XLA_PYTHON_CLIENT_PREALLOCATE=false MPLBACKEND=Agg OMP_NUM_THREADS=4; unset DISPLAY
exec flock job55_logs/gpu.lock /home/mattm/miniforge3/envs/sculpt/bin/python "$@"
