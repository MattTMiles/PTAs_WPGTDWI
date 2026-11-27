# JOB 55 status (refreshed 2026-11-13 00:35)

HEAD 31d823b (MM_playground). Nothing committed; Job 55 files staged.

- Part 1: DONE (job55_run.py, job55_main.py; 200 natural skies, corrected machine, enlarged pool)
  detectable per sky 12.15 (arr_bg) / 29.73 (arr_bg_opt); two thirds above 15 nHz
  reference N=12 0.041 (old pool 0.041), N=13 0.044, N=30 0.098 (0.072), all 0.597 (0.238)
  Earth terms removed: N=12 0.086, N=30 0.234; timing x10: N=30 0.098 -> 0.114
  certified: none at N=12/13; 1.30 per sky at N=30 (62% K<3)
  N=30 ladder: 1.000 -> 0.996 -> 0.361 -> 0.098 -> 0.114
  talk_data/curve_full_detectable.csv, ladder_N30.csv written; check.py passes
- Part 2: DONE. sources_strain.csv 1,553 rows; counts 11 / 17 verified
- Part 3: DONE (job55_loc_*.py; Figures job55_fig1, fig2). Tenfold fall in area when phased pulsars'
  summed pulsar-term SNR reaches ~3.5: 34 equal-noise pulsars at SNR 10, 6 at 20, 4 at 30;
  2 pulsars with unequal noise and the best ones phased. Frequency free: x1.1 instead of x1.5 (10 phased)
- Part 4: DONE. supersession line at top of JOB51_MAIN, JOB52_MAIN, JOB52_REST, JOB53_MAIN,
  JOB53_REST; harness-prior list in JOB55_MAIN.md
- JOB55_MAIN.md: COMPLETE
- X1: 3 of 5 hold; X2 holds; X3 wrong (favourable), X4 holds roughly, X5 mostly holds
