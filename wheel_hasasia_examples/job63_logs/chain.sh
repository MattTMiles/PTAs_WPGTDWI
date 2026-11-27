#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
flock job58b_logs/gpu.lock /home/mattm/venvs/wheelgpu/bin/python job63_run.py 4 20 15 30 45 > job63_logs/run.log 2>&1
date > job63_logs/ALL_DONE
