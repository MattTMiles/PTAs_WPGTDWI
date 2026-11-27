#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
for T in 45 15 20; do flock job58b_logs/gpu.lock $PY job59_run.py 3 $T 100 300 > job59_logs/run_std_$T.log 2>&1; done
for T in 45 15; do flock job58b_logs/gpu.lock $PY job59_run.py 3 $T 100 200 pat > job59_logs/run_pat_$T.log 2>&1; done
date > job59_logs/CHAIN_DONE
