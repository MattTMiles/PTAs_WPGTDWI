#!/bin/sh
# Job 58b second pass: skies 200-299 at 45 and 15 yr, and the 20-yr span on skies 100-299; own noise and 100 ns.
# Waits for Part C, then takes the shared GPU lock for each config (agents for Parts D and E use the same lock).
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
while [ ! -f job58b_logs/CHAIN_C_DONE ]; do sleep 20; done
for nz in own flat; do
  for c in B45 B15; do JOB58B_NOISE=$nz flock job58b_logs/gpu.lock $PY job58b_run.py 2 $c 200 300 > job58b_logs/run2_${nz}_$c.log 2>&1; done
  JOB58B_NOISE=$nz flock job58b_logs/gpu.lock $PY job58b_run.py 2 B20 100 300 > job58b_logs/run2_${nz}_B20.log 2>&1
done
date > job58b_logs/CHAIN_2_DONE
