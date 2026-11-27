#!/bin/sh
# Job 58b Part D steps 4-5: GPU passes, one process at a time under the shared lock
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
PY=/home/mattm/miniforge3/envs/sculpt/bin/python
LOCK=/home/mattm/projects/HSYMT/wheel_hasasia_examples/job58b_logs/gpu.lock
while ! test -f job58b_logs/CHAIN_C_DONE; do sleep 20; done
date
flock $LOCK $PY job58b_tjp_run.py c4 20 0,1,2,3,4,5,6,7
flock $LOCK $PY job58b_tjp_run.py c4 10 0,1,2,3,4,5,6,7
date
flock $LOCK $PY job58b_tjp_run.py c3 20 0,1,2,3,4,5,6,7
flock $LOCK $PY job58b_tjp_run.py c3 10 0,1,2,3,4,5,6,7
date > job58b_logs/TJP_GPU_DONE
