#!/bin/sh
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python
for r0 in 0 5 10 15; do $PY job57_holo_gen.py $r0 5 job57_data/holo_heavy 0.10 9.30 > job57_logs/gen_heavy_$r0.log 2>&1 & done; wait
for r0 in 20 25 30 35; do $PY job57_holo_gen.py $r0 5 job57_data/holo_heavy 0.10 9.30 > job57_logs/gen_heavy_$r0.log 2>&1 & done; wait
ls job57_data/holo_heavy | wc -l > job57_logs/GENHEAVY_DONE
