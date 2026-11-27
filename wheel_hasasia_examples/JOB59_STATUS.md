# JOB 59 status — DONE 2026-11-26 15:24

- Report: `JOB59.md`. All staged, nothing committed. Nothing running.
- Noise: 100 ns for all, real 135-pulsar array. Skies 100–299 (Part 3: 100–199).
- Flag columns `par_chi2r`, `par_chi2r_gt2` added to `PAPER_figures/ipta_array.csv` (`job59_flag.py`); backup `job59_data/ipta_array.before59.csv`.
- Part 1 (common-count detectable set): 45 yr median 5 per sky, fraction right 0.051; 20 yr 0.017; 15 yr 0.014; 71% of skies have one at 15 yr.
- Part 2 (posterior test): twelve known 45 yr 2.50 per sky at p = 0.1 (gate 3.7), 1.33 at p = 0.01; honest in every row.
- Part 3 (antenna patterns): 0.134 → 0.132 (45 yr), 0.038 → 0.044 (15 yr).
- Verdicts: J1 count wrong / fraction at edge; J2 wrong; J3 partly; J4 holds.
- Rerun: `job59_logs/chain.sh` (29 min GPU), then `python job59_analysis.py`.
