# JOB 57 status (refreshed 2026-11-25 22:25)

HEAD 31d823b; Jobs 55-58a files staged, nothing committed (Matt commits).

ALL PARTS DONE. Report: JOB57.md (Parts 0-6, addendum A-D, verdicts Z1-Z7, H1-H4, supersession list).
Nothing still running. All chains finished: CHAIN_MAIN_DONE, CHAIN_HEAVY_DONE, CHAIN_VAR2_DONE, GPU_CHAIN_DONE.

- Part 0: sea scaling was a bug (job50_common bsea x T_OBS/Ts; switch sea_scale="fixed"). Holodeck fit_A 3.07e-15.
- Parts 1-4: job57_analysis.py -> job57_logs/analysis.log, job57_data/analysis.json, PAPER_figures/job57_P1..P4
  200 skies, spans 45/30/20/15 yr. N=12 45 yr 0.120; strict detectable set 0.100; every candidate 0.730.
- Part 5: job57_part5.py -> job57_data/part5.json, PAPER_figures/job57_P5_population_variants.csv
  variants (40 skies) N=12 45 yr 0.071-0.130; 100 yr (20 skies) 0.364; 200 yr (10 skies) 0.742.
- Part 6: job57_data/HOUSEKEEPING_DRAFT.md, PAPER_figures/README.md
- Addendum: job57_heavy.py -> job57_logs/heavy.log, PAPER_figures/dotplot_{standard,heavy}.{json,png}
  heavy N=12 45 yr 0.216; six-binaries pass: standard 200 skies, heavy 40.
- Runs: job57_run.py (CPU ranking + joint), gpuport_run.py (GPU joint, mode gpu2, wheelgpu venv).
  Data: job57_data/run_{stat,joint}_<var>_<cfg>.pkl; parts dirs kept.
- Next: Job 58b Part A (A2-A4) -> JOB58b_partA.md.
