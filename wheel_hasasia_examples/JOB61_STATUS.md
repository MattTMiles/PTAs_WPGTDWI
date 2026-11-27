# Job 61 — status (2026-11-26, done)

- Report: `JOB61.md`. Deliverables: `../PAPER_figures/paper/` (README.md lists every file).
- Configuration: holodeck standard skies 100–299, real 135 array, 100 ns, antenna patterns on (fit, ranking, count), common-background ranking, posterior-probability certification.
- Headline 45 yr: detectable set (median 5) 0.064 [0.057, 0.071]; twelve known 0.160 [0.151, 0.168]; every candidate 0.823; prior 0.012.
- Certified per sky p = 0.1: detectable 1.72, twelve 3.45. 15 yr: detectable 0.017, twelve 0.049.
- Mechanism: median share 0.23 (detectable) / 0.14 (twelve); exact relation 8/8 and 6/8 bins; per-bin model within 0.013 (right), 0.022 (certified).
- Robustness (40 skies): twelve known 0.130–0.172; heavy case 0.259; array size moves it by at most 0.012.
- Fisher: knee 109 / 211 / 429 / 867 / 1,733 at 30 / 58 / 116 / 232 / 464 pulsars; fit 3.46 N^1.013; paper's array, 45 yr: 1,852.
- Verdicts: L1 wrong (favourable), L2 wrong, L3 mostly holds, L4 fails narrowly (heavy), L5 holds, L6 holds.
- Flags: certification slightly over-confident with 1–2 known binaries (J0437-4715, 15 yr: 5.7% wrong vs 1.8% claimed); detectable-count noise level has no patterns.
- Fisher CSV units: kpc^-2 everywhere in paper/. `talk_data/fisher_curves.csv` header still says pc^-2 (not touched).
- Run: `job61_logs/sky_chain.sh` (GPU, ~1 h 30 min), `job61_logs/fisher_chain.sh` (CPU, ~40 min), then `job61_analysis.py`, `job61_dot.py`, `job61_supersede.py`, `job61_fisher_fig.py`, `job61_readme.py`.
- Staged: code, logs, summaries, fisher npz, paper/. Not staged: `job61_data/parts_*` (per-sky pickles, ~600 MB).
- Nothing running. Nothing committed (Matt commits).
