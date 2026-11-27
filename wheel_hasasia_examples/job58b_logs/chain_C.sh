#!/bin/sh
# Job 58b Part C: IPTA rows resampled to 60, 120, 240, 480 pulsars; 40 holodeck skies each; 45 yr; own noise and 100 ns
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
for nz in own flat; do for n in 60 120 240 480; do
  JOB58B_NOISE=$nz JOB58B_NPSR=$n $PY job58b_run.py 2 C45 100 140 > job58b_logs/run_${nz}_C45_n$n.log 2>&1
done; done
date > job58b_logs/CHAIN_C_DONE
