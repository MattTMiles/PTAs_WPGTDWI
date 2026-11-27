#!/bin/sh
# 160 more holodeck realisations (40..199), 8 batches at a time, same model as Job 56
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python
for start in 40 80 120 160; do
  for k in 0 1 2 3 4 5 6 7; do r0=$((start+5*k)); $PY job57_holo_gen.py $r0 5 > job57_logs/gen_$r0.log 2>&1 & done
  wait
done
date > job57_logs/GEN_DONE
