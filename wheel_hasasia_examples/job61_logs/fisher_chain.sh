#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/miniforge3/envs/sculpt/bin/python
date > job61_logs/fisher_start
for a in n116 n30 n58 n232 n464; do JOB61_THREADS=3 $PY job61_fisher.py run $a 200 5 > job61_logs/fisher_$a.log 2>&1; done
date > job61_logs/fisher_step1_done
JOB61_THREADS=3 $PY job61_fisher.py run ipta 100 5 > job61_logs/fisher_ipta.log 2>&1
date > job61_logs/FISHER_DONE
