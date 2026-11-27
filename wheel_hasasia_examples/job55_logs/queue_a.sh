#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
echo $$ > job55_logs/queue_a.pid
S=0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19
job55_logs/run_gpu.sh job55_loc_sky.py eq 10 $S 8e6
job55_logs/run_gpu.sh job55_loc_sky.py uneq 10 $S 1.5e7
job55_logs/run_gpu.sh job55_loc_sky.py eq 20 $S 4e6
job55_logs/run_gpu.sh job55_loc_sky.py eq 30 $S 4e6
job55_logs/run_gpu.sh job55_loc_sky.py eq 15 $S 4e6
job55_logs/run_gpu.sh job55_loc_sky.py eq 50 $S 4e6
echo QUEUE_A_DONE
