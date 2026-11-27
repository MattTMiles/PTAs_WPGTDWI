#!/bin/sh
# Joint-fit stage of the remaining Job 57 runs on the GPU (gpuport_run.py, mode gpu2, validated: flags identical to the CPU).
# Ranking parts (stat_XXX.pkl) are made by the CPU chain; this script waits for them, then writes joint parts into the same
# production directories.  Both sides skip skies that already exist.
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/venvs/wheelgpu/bin/python
run() { var=$1; cfg=$2; a=$3; b=$4; n=$((b-a)); dir=job57_data/parts_${var}_${cfg}
  while [ "$(ls $dir 2>/dev/null | grep -c '^stat_')" -lt "$n" ]; do sleep 20; done
  JOB57_VAR=$var JOB57_NAT_K=0.2360 GPUPORT_OUT=$dir $PY gpuport_run.py 2 $cfg $a $b gpu2 >> job57_logs/gpu_${var}_${cfg}.log 2>&1
}
run main T30 100 300
run main T20 100 300
for v in s07 s14 raw; do run $v S45 100 140; run $v S15 100 140; done
run natr S45 100 140; run natr S15 100 140
run main S100 100 120; run main S200 100 110
date > job57_logs/GPU_CHAIN_DONE
