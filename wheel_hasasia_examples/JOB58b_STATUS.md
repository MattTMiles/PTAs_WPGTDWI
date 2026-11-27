# JOB 58b status (refreshed 2026-11-26 00:50)

HEAD 31d823b; Jobs 55-58 files staged, nothing committed (Matt commits).

- Part A DONE: JOB58b_partA.md (staged). Real array PAPER_figures/ipta_array.csv (135), built by job58b_array.py.
  Machine option: job50_common.collect50(array=...) ; loader + ranking hook job58b_common.py ; test job58b_test.py.
  Runs: job58b_run.py NW CFG SKY0 SKY1 with /home/mattm/venvs/wheelgpu/bin/python (GPU, ~4 s per sky);
  env JOB58B_NOISE=own|flat, JOB58B_NPSR=n (Part C resample).  CFG: B45, B15, B20, C45.
  Analysis job58b_partA.py -> job58b_logs/partA.log, job58b_data/partA.json, PAPER_figures/job58b_A3_*, job58b_A4_by_pulsar.csv
  Headline (100 skies, 45 yr, N=12): own noise 0.073, 100 ns 0.133; certified 1.8 / 3.2 per sky.
- Part C DONE: chain_C.sh (own, flat x 60/120/240/480 pulsars, 40 skies); job58b_partC.py -> job58b_logs/partC.log
  analysis job58b_partC.py (written, tested on n60) -> PAPER_figures/job58b_C_*, job58b_data/partC.json
- Part D DONE (agent): files job58b_tjp_*.py, draft job58b_data/PARTD_DRAFT.md
- Part E DONE (agent): files job58b_taylor_*.py, draft job58b_data/PARTE_DRAFT.md
  GPU rule for agents: wait for CHAIN_C_DONE, then flock job58b_logs/gpu.lock
- Second pass DONE (skies 100-299; B45, B15, B20): JOB58B_SKIES=100,300 JOB58B_SFX=_200 python job58b_partA.py
- JOB58b.md DONE (assembled by job58b_report.py). Nothing running.
- Open question to Matt: inflate MPTA par-file parallax errors? Default used: rules as written.
