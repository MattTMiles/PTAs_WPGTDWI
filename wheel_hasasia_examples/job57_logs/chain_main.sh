#!/bin/sh
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
while [ ! -f job57_logs/GEN_DONE ]; do sleep 20; done
for c in T45 T15 T30 T20; do python job57_run.py 20 $c > job57_logs/run_main_$c.log 2>&1; done
date > job57_logs/CHAIN_MAIN_DONE
