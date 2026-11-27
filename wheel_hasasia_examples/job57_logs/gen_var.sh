#!/bin/sh
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python
for sc in "s07 0.49" "s14 1.96"; do set -- $sc
  for r0 in 0 5 10 15 20 25 30 35; do
    $PY job57_holo_gen.py $r0 5 job57_data/holo_$1 $2 > job57_logs/gen_$1_$r0.log 2>&1 &
    [ $((r0 % 10)) -eq 5 ] && wait
  done; wait
done
echo "$(ls job57_data/holo_s07 | wc -l) $(ls job57_data/holo_s14 | wc -l)" > job57_logs/GENVAR_DONE
