#!/bin/sh
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python
for r0 in 115 190 195; do $PY job57_holo_gen.py $r0 5 > job57_logs/gen_$r0.log 2>&1 & done; wait
n=$(ls job56_data/holodeck | wc -l); echo "realisations: $n" > job57_logs/REGEN_DONE
[ "$n" -eq 200 ] || exit 1
for c in T45 T15 T30 T20; do python job57_run.py 20 $c > job57_logs/run_main_$c.log 2>&1; done
date > job57_logs/CHAIN_MAIN_DONE
PY=/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python
