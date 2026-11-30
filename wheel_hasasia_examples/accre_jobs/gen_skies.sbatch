#!/bin/bash
#SBATCH -J hsymt_gen
#SBATCH -A taylor_group
#SBATCH -p batch
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_logs/gen_%a_%A.log
# Job 66 skies.  Sky j of the paper = realisation j-100 (job50_common.HOLO_J0), file real_<j-100>.npz.  One array task = one block of 5
# realisations, R0 = 5 x task id, seed 66000 + R0 (the block structure of Jobs 56 and 57; checked against job66_data/amp_ng15.json).
#   Job 70: skies go to job66_data/holo_ng15_accre (never holo_ng15, which is cronus's name).  --array=0-39 = skies 100-299
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
cd $WHE
R0=$((5*SLURM_ARRAY_TASK_ID))
$PY_HOLO job66_holo_gen.py $R0 5 $WHE/job66_data/holo_ng15_accre -2.18
