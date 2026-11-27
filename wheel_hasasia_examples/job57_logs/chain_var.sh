#!/bin/sh
# Part 5 variants and long spans, after the main and heavy chains
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
while [ ! -f job57_logs/CHAIN_MAIN_DONE ] || [ ! -f job57_logs/CHAIN_HEAVY_DONE ]; do sleep 30; done
for v in s07 s14 raw; do for c in S45 S15; do JOB57_VAR=$v python job57_run.py 20 $c 100 140 > job57_logs/run_${v}_$c.log 2>&1; done; done
for c in S45 S15; do JOB57_VAR=natr JOB57_NAT_K=0.2360 python job57_run.py 20 $c 100 140 > job57_logs/run_natr_$c.log 2>&1; done
JOB57_VAR=main python job57_run.py 20 S100 100 120 > job57_logs/run_main_S100.log 2>&1
JOB57_VAR=main python job57_run.py 10 S200 100 110 > job57_logs/run_main_S200.log 2>&1
date > job57_logs/CHAIN_VAR_DONE
