#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
echo $$ > job55_logs/queue_c.pid
job55_logs/run_gpu.sh job55_loc_profile.py 20 6,7,8,9,10,11,12,13,14,15,16,17,18,19 10
job55_logs/run_gpu.sh job55_loc_profile.py 10 4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19 10 "" 1.5
echo QUEUE_C_DONE
