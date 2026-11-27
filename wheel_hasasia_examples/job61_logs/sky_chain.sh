#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
date > job61_logs/sky_start
flock job58b_logs/gpu.lock $PY job61_run.py 3 45:100:300 15:100:300 20:100:300 30:100:300 > job61_logs/run_main.log 2>&1
date > job61_logs/MAIN_DONE
flock job58b_logs/gpu.lock $PY job61_run.py 3 45:100:140:0:0 15:100:140:0:0 45:100:140:60 15:100:140:60 45:100:140:240 15:100:140:240 100:100:120 200:100:110 45:100:140:480 15:100:140:480 > job61_logs/run_main2.log 2>&1
for v in s07 s14 raw heavy; do JOB61_VAR=$v flock job58b_logs/gpu.lock $PY job61_run.py 3 45:100:140 15:100:140 > job61_logs/run_$v.log 2>&1; done
date > job61_logs/SKY_DONE
