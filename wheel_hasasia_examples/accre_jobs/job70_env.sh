# Job 70 (the paper run again on ACCRE's own 200 skies): source instead of accre_env.sh.  Outputs go to PAPER_figures/paper_v3, never paper_v2.
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh
export HSYMT_PAPER=paper_v3                              # every table and figure-data file
export JOB66_NG_DIR=job66_data/holo_ng15_accre           # the 200 skies of Job 70 (gsmf_phi0_log10 = -2.18)
export JOB66_HEAVY_DIR=job66_data/holo_heavy_accre       # heavy-binary skies, regenerated
export JOB70_OLD_DIR=$WHE/job66_data/holo_old_accre      # gsmf_phi0_log10 = -2.0 skies, regenerated ("louder population"); used as JOB57_HOLO_DIR for JOB61_VAR=main runs
export JOB66_SFX=_v3                                     # job66_data/an_ng_v3/, figsel_ng_v3.json, amp_<name>_v3.json
