#!/bin/bash
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
flock job58b_logs/gpu.lock /home/mattm/venvs/wheelgpu/bin/python job62_stack.py run 3 100 300 > job62_logs/run.log 2>&1
