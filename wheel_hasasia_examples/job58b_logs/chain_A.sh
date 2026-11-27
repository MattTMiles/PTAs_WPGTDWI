#!/bin/sh
# Job 58b Part A: real array, 100 holodeck skies; one GPU process at a time
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
for nz in own flat; do for c in B45 B15; do
  JOB58B_NOISE=$nz $PY job58b_run.py 2 $c 100 200 > job58b_logs/run_${nz}_$c.log 2>&1
done; done
date > job58b_logs/CHAIN_A_DONE
