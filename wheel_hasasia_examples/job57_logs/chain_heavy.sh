#!/bin/sh
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
JOB57_VAR=heavy python job57_run.py 4 H45 100 140 > job57_logs/run_heavy_H45.log 2>&1
JOB57_VAR=heavy python job57_six.py 4 100 140 > job57_logs/six_heavy.log 2>&1
JOB57_VAR=heavy python job57_run.py 4 H15 100 140 > job57_logs/run_heavy_H15.log 2>&1
JOB57_VAR=main python job57_six.py 4 100 300 > job57_logs/six_main.log 2>&1
date > job57_logs/CHAIN_HEAVY_DONE
