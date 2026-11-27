#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
echo $$ > job55_logs/queue_b.pid
while kill -0 2478102 2>/dev/null; do sleep 5; done
job55_logs/run_gpu.sh job55_loc_profile.py 20 0,1,2,3,4,5 10
job55_logs/run_gpu.sh job55_loc_profile.py 10 0,1,2,3 10 "" 1.5
job55_logs/run_gpu.sh job55_loc_profile.py 20 0 10 _s15 1.5
job55_logs/run_gpu.sh job55_loc_profile.py 20 0 10 _s05 0.5
echo QUEUE_B_DONE
