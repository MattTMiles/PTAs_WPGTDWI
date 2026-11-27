# JOB 55 — The corrected headline with the full detectable set, and three loose ends

HEAD: `31d823b` (branch `MM_playground`, in sync with `origin`). Job 55 files are uncommitted (staged), written 2026-11-12/13.

Everything in Part 1 uses the **corrected machine** (`job54_common.Joint54(randph=True)`: every candidate's pulsar term carries its own random phase), **natural skies**, 200 populations (skies 100–299), each source's own mass, census priors, 45-year span.

## Five-line summary

1. **The paper's sentence:** with every binary an array can detect (12 to 30 per sky) known exactly, **4.1% to 9.8% of pulsars get the right distance** (3.2 to 7.7 of 79 per sky; prior alone 0.6%), and **none to 1.3 per sky can be certified**; of those certified, 62% were already decided by their prior.
2. **The detectable set is 12.2 binaries per sky** (range 9–16) by the stricter definition and **29.7** (23–36) with optimal combination, not 4.7 and 10.2. Two thirds of them are above 15 nHz. Job 54's 40-sky estimate (12.6, 30.5) holds.
3. **Choosing the known set from the full detectable pool changes nothing at N ≤ 13 and helps beyond:** N = 12: 0.041 (old pool 0.041); N = 30: 0.098 (0.072); N = 100: 0.260 (0.119). With all 1,494 candidates known: 0.597 (0.238). The old "every candidate" ceiling was set by which sources were allowed in the pool.
4. **Timing now matters a little.** With high-frequency sources in the known set, ten times better timing lifts N = 30 from 0.098 to 0.114 and N = 12 from 0.041 to 0.048. Removing unknown Earth terms still doubles everything (N = 30: 0.234).
5. **"A few phased pulsars buy nothing" holds only for equal noise at array signal-to-noise 10.** The 90% area falls tenfold when the phased pulsars together carry a pulsar-term signal-to-noise of about 3.5: 34 equal-noise pulsars at array signal-to-noise 10, 6 at 20, 4 at 30, or **2 pulsars if the array's noise is unequal and the best-timed ones are phased**. If the frequency is not handed over, ten phased pulsars buy ×1.1 instead of ×1.5 (signal-to-noise 10) and ×6 instead of ×77 (20).

## Where the prompt and the code disagree

- **X1's "every candidate within 0.02 of 0.238" is wrong by a wide margin: 0.597.** "Every candidate" is not a fixed set. The enlarged pool adds 194 sources per sky (1,494 against 1,300), nearly all at 15–30 nHz, and with all of them known the fraction right is 2.5 times higher. Quote results at a stated N, not "every candidate".
- **"Flat with timing" no longer holds exactly** once the known set contains sources above 15 nHz (summary point 4). Those sources are limited by timing noise in their own bins, not by other binaries.
- **`sources_strain.csv` in Job 54 was sorted by timing-residual amplitude h/(2πf), not by strain** (`job54_sens.py`: `top = np.argsort(-h2/(2*np.pi*f2))[:3000]`). That is why it stopped at 15.9 nHz. The rewrite uses strain, as the brief says.
- **Part 4, "which numbers `JOB54_DATA.md` supersedes":** for `JOB51_MAIN.md`, `JOB52_MAIN.md` and `JOB52_REST.md` the first supersession is by `JOB53_SKIES.md` (constructed skies), not Job 54; the added lines say both.
- **No per-pulsar white-noise distribution exists in the machine. Confirmed.** `job50_common.py:165`: `rp_all = (h2/(2*np.pi*f2))*np.sqrt(nt/2)/(100.0*1e-9)*sens_n`. `job43c_rebooking.py:491`: `rp=(h2/(2*np.pi*f2))*np.sqrt(nt/2)/(100.0*1e-9)`. Every pulsar has 100 ns; `sens_n` is one scale factor for all (`job50_common.py:115`, `sens_n=1.0` in the signature of `collect50`). The only per-pulsar noise difference is the red-noise flag, `job50_common.py:149`: `Arn, _g = rn_draw(Np); rncl = Arn == 0.0`. I did not trace how `rncl` is used further down. So sigma was drawn log-uniform between 30 ns and 1 us, seed 5501, one draw (`job55_loc_sky.sigma_unequal`): 10/50/90% = 47 / 189 / 701 ns.
- **X3 is contradicted in the favourable direction.** With the best pulsars phased the 10x fall comes at n_ph = 2, not 10–30.
- **Job 54's interpolated n_ph = 30 value was wrong by 2.4x.** Job 54 quoted "about 11x" at n_ph = 30 (SNR 10, nearest-first), interpolated across the cliff. Run directly: 60.3 deg^2, a gain of 4.6x.
- **"Earth-term-only Fisher uncertainty" of the chirp mass.** The Earth term alone does not measure the chirp mass at all here (no drift inside the span in the model). The n_ph = 0 Fisher value used (0.24–0.36 in ln Mc at SNR 10) comes from the unphased pulsar terms: their frequencies and amplitudes. Five sigma is then a factor ~4 in chirp mass at SNR 10 and ~2 at SNR 20. The frequency uncertainty is 0.013 in ln f (0.13 nHz) at SNR 10 and half that at SNR 20.
- **Task 4 was not run at n_ph = 20 and 40 for the joint (frequency, chirp mass) search.** The search grid grows with the square of the farthest phased distance. The frequency-only search was run at all six n_ph. Where both exist (n_ph <= 10) the chirp mass adds at most a few percent to the frequency-only result.
- **Island counts for the "best pulsars" ordering are mostly not resolved.** The best pulsars are far (median distance of the ten best 1370 pc, farthest of the ten typically 4.4 kpc), so their fringes are finer than the base grid. Areas pass the acceptance rule; islands do not.

## Method and provenance

| Item | Where |
|---|---|
| Runs | `job55_run.py` (uncommitted): `statbg` (ranking, enlarged pool), `mainbg` (curve, timing, N = 30 ladder), `old13` (old pool, N = 13) → `job55_data/run_*.pkl`. Wall time 53 min, 18 workers |
| Enlarged pool | `job50_common.collect50(cand_bg=300)` (commit `31d823b`): the 1,300 candidates of Jobs 50–54 plus the 300 in-band sources loudest against timing noise and background, whatever their single-pulsar signal-to-noise |
| Fit | `job54_common.Joint54(randph=True)` (commit `31d823b`) |
| Old pool, same skies | `job54_data/run_mainr.pkl` (Job 54's corrected run) plus `old13` |
| Analysis | `job55_main.py` → `job55_logs/main.log`, `job55_data/main.json`, `talk_data/curve_full_detectable.csv`, `talk_data/ladder_N30.csv` |

Checks: the two pools are on the same 15,800 pulsars with the same priors and K (asserted in `job55_main.py`); the old-pool column reproduces `talk_data/curve.csv` (N = 12: 0.0405; `talk_data/check.py`).

---

## Part 1 — The curve with the full detectable set

### 1.2 Binaries per sky detectable against the background (200 natural skies)

| Definition | Old pool | **Enlarged pool** | Enlarged: 10th–90th percentile (min, max) | Enlarged: above 15 nHz | Enlarged: frequency, 10th / 50th / 90th percentile |
|---|---|---|---|---|---|
| `arr_bg` ≥ 3 (every other gravitational-wave contribution counted as noise in each pulsar) | 4.66 | **12.15** | 9–16 (5, 21) | 8.3 per sky (68%) | 9.4 / 18.5 / 27.0 nHz |
| `arr_bg_opt` ≥ 3 (only what combining pulsars cannot remove) | 10.15 | **29.73** | 23–36 (19, 47) | 17.7 per sky (59%) | 8.4 / 16.7 / 25.6 nHz |

Candidates per sky: 1,300 (old), 1,494 (enlarged). Of the 12 top-ranked sources, 7.7 are above 15 nHz; of the top 30, 17.8.

### 1.1 and 1.3 Fraction right, both pools side by side (all pulsars [95% interval] / K ≥ 60 / K ≥ 600; right per sky of 79)

Prior only: 0.006 / 0.001 / 0.000. **Reference:**

| N known | **Enlarged pool** | per sky | Old pool | per sky |
|---|---|---|---|---|
| 1 | 0.008 [0.007, 0.010] / 0.001 / 0.000 | 0.7 | 0.009 [0.008, 0.010] / 0.001 / 0.000 | 0.7 |
| 2 | 0.011 [0.010, 0.013] / 0.002 / 0.001 | 0.9 | 0.012 / 0.002 / 0.000 | 0.9 |
| 3 | 0.013 [0.011, 0.015] / 0.002 / 0.000 | 1.0 | 0.015 / 0.003 / 0.000 | 1.2 |
| 5 | 0.020 [0.018, 0.022] / 0.004 / 0.000 | 1.6 | 0.022 / 0.005 / 0.001 | 1.7 |
| 7 | 0.025 [0.022, 0.027] / 0.007 / 0.002 | 2.0 | 0.028 [0.025, 0.030] / 0.008 / 0.001 | 2.2 |
| **12** | **0.041 [0.038, 0.044] / 0.014 / 0.004** | **3.2** | 0.041 [0.037, 0.044] / 0.014 / 0.002 | 3.2 |
| **13** | **0.044 [0.041, 0.048] / 0.016 / 0.004** | **3.5** | 0.043 [0.040, 0.046] / 0.015 / 0.004 | 3.4 |
| 20 | 0.069 [0.064, 0.073] / 0.032 / 0.009 | 5.4 | 0.056 [0.052, 0.060] / 0.024 / 0.007 | 4.4 |
| **30** | **0.098 [0.092, 0.103] / 0.054 / 0.016** | **7.7** | 0.072 [0.067, 0.077] / 0.036 / 0.010 | 5.7 |
| 60 | 0.178 [0.171, 0.187] / 0.122 / 0.041 | 14.1 | 0.098 [0.093, 0.103] / 0.055 / 0.017 | 7.7 |
| 100 | 0.260 [0.250, 0.269] / 0.195 / 0.075 | 20.5 | 0.119 [0.112, 0.126] / 0.074 / 0.026 | 9.4 |
| 300 | 0.475 [0.464, 0.485] / 0.410 / 0.217 | 37.5 | 0.174 [0.166, 0.182] / 0.122 / 0.048 | 13.7 |
| every candidate (1,494 / 1,300) | 0.597 [0.586, 0.606] / 0.541 / 0.326 | 47.1 | 0.238 [0.229, 0.247] / 0.180 / 0.082 | 18.8 |

**Unknown Earth terms removed perfectly:**

| N known | Enlarged pool | per sky | Old pool | per sky |
|---|---|---|---|---|
| 7 | 0.045 [0.041, 0.049] / 0.016 / 0.003 | 3.6 | 0.047 / 0.018 / 0.005 | 3.7 |
| 12 | 0.086 [0.080, 0.091] / 0.044 / 0.010 | 6.8 | 0.079 / 0.041 / 0.010 | 6.2 |
| 13 | 0.095 [0.089, 0.101] / 0.050 / 0.013 | 7.5 | 0.083 / 0.045 / 0.015 | 6.6 |
| 20 | 0.157 [0.148, 0.166] / 0.101 / 0.032 | 12.4 | 0.117 / 0.070 / 0.022 | 9.3 |
| 30 | 0.234 [0.224, 0.244] / 0.170 / 0.067 | 18.5 | 0.152 / 0.101 / 0.036 | 12.0 |
| 60 | 0.408 / 0.342 / 0.161 | 32.3 | 0.219 / 0.161 / 0.066 | 17.3 |
| 100 | 0.552 / 0.491 / 0.277 | 43.6 | 0.271 / 0.210 / 0.096 | 21.4 |
| 300 | 0.787 / 0.752 / 0.547 | 62.2 | 0.382 / 0.319 / 0.166 | 30.2 |
| every candidate | 0.878 [0.871, 0.884] / 0.855 / 0.699 | 69.3 | 0.492 / 0.434 / 0.249 | 38.9 |

All rows with intervals for every class: `talk_data/curve_full_detectable.csv`, `job55_logs/main.log`.

**Timing, enlarged pool, reference (all pulsars / K ≥ 60 / K ≥ 600):**

| N known | ×1 | ×10 | timing noise ÷ 10⁶ |
|---|---|---|---|
| 12 | 0.041 / 0.014 / 0.004 | 0.048 [0.044, 0.051] / 0.018 / 0.004 | 0.048 / 0.018 / 0.004 |
| 30 | 0.098 / 0.054 / 0.016 | 0.114 [0.108, 0.120] / 0.066 / 0.020 | 0.114 / 0.065 / 0.020 |
| every candidate | 0.597 / 0.541 / 0.326 | 0.626 [0.616, 0.637] / 0.574 / 0.355 | 0.626 / 0.573 / 0.356 |

Old pool for comparison: N = 12: 0.041 → 0.042; N = 30: 0.072 → 0.073; every candidate 0.238 → 0.241. All of the gain is reached at ×10.

**Why the pools agree at N ≤ 13 and part afterwards.** The typical known pulsar term has the same share either way (median β_unmod 0.060 against 0.055; 90th percentile 0.23 against 0.18), so a dozen sources give the same result whichever dozen they are. The high-frequency sources have finer teeth (median K of the finest tooth 3,300 against 2,200), which does not help at this level. Beyond the first dozen the old pool runs out of sources with a usable share (it adds low-frequency sources holding under 1% of their bins), while the enlarged pool keeps adding sources at 15–30 nHz that hold 5% or more.

### 1.4 Certification (Job 52 Part 3 gate, unchanged; census priors; pulsars per sky of 79 at held-out purity)

| N known | Enlarged pool, reference | Enlarged pool, Earth terms removed | Old pool, reference | Old pool, Earth terms removed |
|---|---|---|---|---|
| 12 | none (best 0.75) | 1.34 [1.14, 1.53] at 0.963 | none | 0.67 at 0.910 |
| **13** | **none (best 0.80)** | 1.38 [1.17, 1.60] at 0.964 | none | 1.11 at 0.910 |
| **30** | **1.30 [1.08, 1.51] at 0.923**; 62% of them K < 3, 8% K ≥ 60 | 5.85 [5.27, 6.47] at 0.937; 25% K < 3, 37% K ≥ 60 | none (best 0.86) | 2.64 at 0.898 |
| every candidate | 40.4 at 0.890 | 76.3 at 0.901 | 5.3 at 0.882 | 25.4 at 0.887 |

### 1.5 The ladder for N = 30, enlarged pool (`talk_data/ladder_N30.csv`)

Fraction right, all pulsars [95% interval] / K ≥ 60 / count out of 80:

| Step | Sea first | Binaries first |
|---|---|---|
| 1. known binaries + timing noise only | 1.000 / 1.000 / 80.0 | 1.000 / 1.000 / 80.0 |
| 2. add the sea \| add every other binary | 0.996 [0.994, 0.997] / 0.995 / 79.7 | 0.387 [0.372, 0.403] / 0.337 / 31.0 |
| 3. add every other binary \| add the sea | 0.361 [0.346, 0.376] / 0.310 / 28.9 | 0.361 / 0.310 / 28.9 |
| 4. add retardation (the reference) | **0.098 [0.092, 0.103] / 0.054 / 7.8** | the same |
| 5. step 4, timing ×10 better | 0.114 [0.108, 0.120] / 0.066 / 9.2 | the same |
| 6. step 4, timing noise ÷ 10⁶ | 0.114 / 0.065 / 9.1 | the same |

Compared with the N = 12 ladder of Job 54 (0.999 → 0.744 → 0.071 → 0.041): with 30 known sources the sea alone costs nothing (0.996), the other binaries cost two thirds, and **retardation is now the largest single step in ratio (0.361 → 0.098, a factor 3.7)**, because most of the 30 are high-frequency sources whose pulsar terms chirp furthest.

### 1.7 The sentence

**With every binary an array can detect (12 to 30 per sky, by the stricter and the looser definition of detection against the background) known exactly, 4.1% to 9.8% of pulsars get the right distance (3 to 8 of 79 per sky; prior alone 0.6%), and none to 1.3 per sky can be certified at 90% purity, most of those being pulsars whose prior already decided them; if the unknown binaries' Earth terms could also be removed perfectly the figures are 8.6% to 23% and 1.3 to 5.9 certified.**

---

## Part 2 — `talk_data/sources_strain.csv` rewritten

- **1,553 rows** (`job55_sources.py` → `job55_logs/sources.log`): every binary of the first natural sky (sky 100) with Earth-term frequency 2–35 nHz that has signal-to-noise ≥ 1 against the background at any n_ph (198 binaries), or is among the 1,500 loudest by strain in that band (145 are both). Same columns; frequencies 2.00 to 34.96 nHz; 104 rows above 15.9 nHz.
- **Check:** binaries with signal-to-noise ≥ 3 against the background, 2–30 nHz: **11 at n_ph = 0 and 17 with all phased**, in the file and in the full sky, equal to Job 54's table (asserted in the script). The 11 sit at 3.7, 8.5, 13.7, 15.9, 19.4, 20.7, 22.3, 23.8, 26.1, 26.8 and 26.9 nHz. One more is in 30–35 nHz.
- Signal-to-noise values are computed by `job54_sens.py`'s own functions (exec'd from the file), machine timing, 116 pulsars, nearest-first. Sky positions remain assigned at random.

---

## Part 3 — Is "a few phased pulsars buy nothing" robust?

Source: `job55_loc_sky.py`, `job55_loc_profile.py`, `job55_loc_post.py` (uncommitted; they import Job 54's `job54_loc_*.py`, commit `31d823b`) → `job55_data/numbers.json`, `job55_data/tables.md`, `job55_data/sky/`, `job55_data/profile/`. Full working notes: `job55_data/LOCALISATION_ROBUSTNESS_DRAFT.md`. One source, no background, 116 pulsars, 15 yr, 10 nHz, measure (b) on 20 sources (indices 0–19) throughout. GPU runs one at a time, no preallocation.

**In one line: the Job 54 statement holds only for an equal-noise array at array signal-to-noise 10. The area falls tenfold when the phased pulsars' summed pulsar-term signal-to-noise reaches 3.3 to 3.7, in every configuration run.**

### What was run

| run | script, function | sources | grid |
|---|---|---|---|
| equal noise, SNR 10, nearest-first + 5 random orderings | `job55_loc_sky.run_pass` (mode `eq`) | 20 | 8e6 cells, step 0.007–0.013 deg, 64x zoom at truth |
| equal noise, SNR 15, 20, 30, 50, nearest-first | same | 20 each | 4e6 cells |
| unequal noise, SNR 10, nearest-first and best-first | same (mode `uneq`) | 20 | 1.5e7 cells, step 0.006–0.011 deg |
| frequency / chirp-mass profile, SNR 10 and 20 | `job55_loc_profile.run` | 20 each | 6000 weighted random sky points per source |

n_ph list: 0, 1, 2, 3, 4, 6, 10, 20, 30, 40, 80, all. Array SNR is the summed matched-filter SNR with per-pulsar noise weights, Earth plus pulsar terms (`job55_loc_sky.h_for_snr`). "Best" ordering: pulsars sorted by their own pulsar-term SNR for that source, nested, per source (`job55_loc_sky.make_par` returns the per-pulsar pulsar-term SNR^2). Acceptance rule for areas and islands: unchanged from Job 54 (`job55_loc_post.load`).
Regression check: source 2, SNR 10, nearest-first at 2.6e7 cells reproduced the Job 54 areas to three figures at every n_ph (366 … 45.5, 7.41e-5, 1.03e-5 deg^2). The 20-source medians here (278, 260, 253, 234, 221, 184, 115, 8.61 deg^2 for n_ph = 0–40) equal Job 54's although the grid is 4x coarser.

### Tables

**Table 1. Unequal noise (30 ns – 1 us, log-uniform), array SNR 10, 10 nHz, 20 sources.** 90% area in deg^2, median [16th, 84th]; islands = median count (n.r. = not resolved).

| n_ph | equal noise, nearest | unequal, nearest | islands | unequal, best pulsar-term SNR | islands | truth-island area, best (deg^2) | unresolved near/best |
|---|---|---|---|---|---|---|---|
| 0 | 278 [175, 377] | 400 [330, 505] | 1 | 400 [330, 505] | 1 | 401 | 0/0 |
| 1 | 278 [169, 366] | 400 [329, 502] | 4 | 115 [87.3, 168] | 11701 | 0.615 | 0/0 |
| 2 | 260 [168, 358] | 348 [214, 439] | 46 | 41.9 [31.7, 63.4] | 74338 | 0.0012 | 0/0 |
| 3 | 253 [161, 358] | 348 [214, 438] | 70 | 15.9 [9.7, 24] | 43027 | 0.000999 | 0/0 |
| 4 | 234 [149, 340] | 348 [214, 438] | 124 | 7.43 [4.27, 11.5] | 43401 | 0.000627 | 0/0 |
| 6 | 221 [144, 315] | 348 [214, 437] | 141 | 2.12 [0.912, 3.12] | 22306 | 0.000477 | 0/0 |
| 10 | 184 [109, 238] | 307 [191, 383] | 812 | 0.465 [0.182, 0.798] | n.r. | nan | 0/3 |
| 20 | 115 [57.2, 172] | 174 [32.3, 341] | 7282 | 3.22e-05 [2.84e-05, 4.91e-05] | 1 | 3.22e-05 | 0/0 |
| 30 | 60.3 [13.1, 106] | 46.5 [7.93, 94.7] | 30696 | 2.73e-05 [2.2e-05, 3.8e-05] | 1 | 2.72e-05 | 0/0 |
| 40 | 8.61 [0.00883, 59.4] | 19.4 [4.95, 58.8] | 34496 | 2.59e-05 [2.1e-05, 3.62e-05] | 1 | 2.59e-05 | 0/0 |
| 80 | 0.000105 [8.83e-05, 0.000129] | 9.82e-05 [7.7e-05, 0.000208] | 1 | 2.41e-05 [1.96e-05, 3.31e-05] | 1 | 2.41e-05 | 2/0 |
| all | 1.4e-05 [1.07e-05, 2.03e-05] | 2.4e-05 [1.96e-05, 3.28e-05] | 1 | 2.4e-05 [1.96e-05, 3.28e-05] | 1 | 2.4e-05 | 0/0 |

**Table 2. Equal noise, nearest-first, 10 nHz: median 90% area (deg^2) against n_ph and array SNR.**

| n_ph | SNR 10 | SNR 15 | SNR 20 | SNR 30 | SNR 50 |
|---|---|---|---|---|---|
| 0 | 278 | 145 | 79.1 | 27.9 | 9.3 |
| 1 | 278 | 120 | 53 | 17.4 | 2.94 |
| 2 | 260 | 96.1 | 41.5 | 9.97 | 0.889 |
| 3 | 253 | 90.5 | 37.4 | 5.3 | 0.362 |
| 4 | 234 | 76.7 | 19.9 | 1.93 | 0.118 |
| 6 | 221 | 59.1 | 10.5 | 0.563 | 0.00381 |
| 10 | 184 | 24 | 0.981 | 0.00318 | 0.000771 |
| 20 | 115 | 0.595 | 0.000699 | 0.000291 | 0.000103 |
| 30 | 60.3 | 0.000518 | 0.000257 | 0.000111 | 3.96e-05 |
| 40 | 8.61 | 0.000237 | 0.000128 | 5.58e-05 | 1.99e-05 |
| 80 | 0.000105 | 4.48e-05 | 2.49e-05 | 1.1e-05 | 3.94e-06 |
| all | 1.4e-05 | 4.07e-06 | 1.8e-06 | 7.49e-07 | 2.64e-07 |

**Table 2b. n_ph at which the area first falls 10x and 1000x below n_ph = 0** (log–log interpolation between run values; 'median curve' uses the median area over sources, 'per source' is median [16th, 84th] of the per-source crossings).

| array SNR | sources | per-pulsar pulsar-term SNR, 10/50/90% | pulsars holding half the pulsar-term SNR^2 | n_ph for 10x (median curve) | per source | n_ph for 1000x (median curve) | per source | 10x n_ph times (SNR/10)^2 | cases unresolved |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 20 | 0.12 / 0.56 / 1.02 | 23 | 33.6 | 34.2 [24.9, 41.3] | 49.4 | 49.1 [34.6, 52.4] | 34 | 0 |
| 15 | 20 | 0.18 / 0.84 / 1.53 | 23 | 11.0 | 10.6 [9.66, 20] | 21.7 | 21.2 [14.2, 24.9] | 25 | 0 |
| 20 | 20 | 0.23 / 1.12 / 2.04 | 23 | 6.4 | 6.15 [4.95, 10.1] | 12.7 | 12.7 [10.6, 17.9] | 25 | 0 |
| 30 | 20 | 0.35 / 1.68 / 3.06 | 23 | 3.6 | 3.68 [2.54, 5.87] | 8.1 | 7.97 [6.22, 9.79] | 32 | 0 |
| 50 | 20 | 0.59 / 2.80 / 5.11 | 23 | 1.9 | 2.32 [1.25, 3.63] | 5.4 | 5.71 [4.5, 8.17] | 49 | 0 |

**Table 3. Ordering: equal noise, SNR 10, 10 nHz, 20 sources.** Median 90% area (deg^2) for nearest-first and five random nested orderings (seeds 5500–5504).

| n_ph | nearest | random 1 | random 2 | random 3 | random 4 | random 5 | min–max of the five | max/min | cases unresolved (of 100) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 278 | 278 | 278 | 278 | 278 | 278 | 278–278 | 1.00 | 0 |
| 1 | 278 | 267 | 264 | 270 | 265 | 267 | 264–270 | 1.03 | 0 |
| 2 | 260 | 261 | 253 | 270 | 239 | 261 | 239–270 | 1.13 | 0 |
| 3 | 253 | 232 | 247 | 262 | 226 | 241 | 226–262 | 1.16 | 0 |
| 4 | 234 | 223 | 235 | 237 | 219 | 220 | 219–237 | 1.08 | 0 |
| 6 | 221 | 179 | 205 | 222 | 198 | 212 | 179–222 | 1.24 | 0 |
| 10 | 184 | 143 | 165 | 171 | 162 | 177 | 143–177 | 1.24 | 0 |
| 20 | 115 | 84.8 | 112 | 96.7 | 97.8 | 103 | 84.8–112 | 1.33 | 0 |
| 30 | 60.3 | 45.7 | 62.5 | 67.6 | 62.9 | 55 | 45.7–67.6 | 1.48 | 0 |
| 40 | 8.61 | 22.3 | 28 | 28.5 | 23.4 | 11.5 | 11.5–28.5 | 2.47 | 1 |

**Table 4, SNR 10.** 10 nHz, nearest-first, sources [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]. Areas from 6000 weighted random sky points per source. (b): f and Mc at truth. (b2-f): maximised over f. (b2): maximised over f and Mc. Ratios are per source, median [16th, 84th].

| n_ph | (b) area, sampled (deg^2) | sampled (b) / grid (b) | (b2-f) / (b) | (b2) / (b) | (b2) area (deg^2) | sources with >= 30 points in the (b) set |
|---|---|---|---|---|---|---|
| 0 | 275 [174, 373] | 0.993 [0.984, 1.01] | 1.07 [1.03, 1.19] | 1.08 [1.04, 1.21] | 299 [211, 408] | 20 of 20 |
| 3 | 252 [162, 356] | 1 [0.98, 1.01] | 1.13 [1.06, 1.26] | 1.14 [1.06, 1.27] | 291 [187, 402] | 20 of 20 |
| 6 | 221 [150, 315] | 1 [0.974, 1.02] | 1.24 [1.15, 1.43] | 1.27 [1.17, 1.46] | 282 [185, 412] | 20 of 20 |
| 10 | 181 [104, 238] | 0.996 [0.972, 1.03] | 1.48 [1.26, 1.68] | 1.5 [1.3, 1.7] | 270 [182, 380] | 20 of 20 |
| 20 | 110 [57.4, 172] | 1 [0.944, 1.09] | 2.16 [1.51, 2.81] | not run | not run | 20 of 20 |
| 40 | 5.92 [0.0137, 62.4] | 1.05 [0.884, 1.27] | 32.3 [3.97, 5.45e+03] | not run | not run | 20 of 20 |

**Table 4, SNR 20.** 10 nHz, nearest-first, sources [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]. Areas from 6000 weighted random sky points per source. (b): f and Mc at truth. (b2-f): maximised over f. (b2): maximised over f and Mc. Ratios are per source, median [16th, 84th].

| n_ph | (b) area, sampled (deg^2) | sampled (b) / grid (b) | (b2-f) / (b) | (b2) / (b) | (b2) area (deg^2) | sources with >= 30 points in the (b) set |
|---|---|---|---|---|---|---|
| 0 | 78.9 [48, 111] | 0.994 [0.982, 1] | 1.05 [1, 1.13] | 1.06 [1.02, 1.16] | 85.7 [52.6, 113] | 20 of 20 |
| 3 | 37.1 [11.5, 84.5] | 0.991 [0.972, 1.02] | 1.84 [1.12, 2.68] | 1.86 [1.14, 2.73] | 68.6 [22.7, 113] | 20 of 20 |
| 6 | 8.51 [1.89, 31.1] | 1.01 [0.76, 1.14] | 3.93 [2.05, 6.28] | 4.07 [2.07, 6.54] | 33.7 [12.3, 77.5] | 20 of 20 |
| 10 | 1.3 [0.104, 7.55] | 1.06 [0.822, 1.47] | 10.7 [3.36, 40.3] | 11.4 [3.48, 46.4] | 16.2 [2.25, 38.5] | 20 of 20 |
| 20 | 0.000691 [0.000519, 0.0582] | 0.989 [0.952, 1.1] | 1.71 [1.21, 225] | not run | not run | 20 of 20 |
| 40 | 0.00013 [0.000105, 0.000155] | 0.996 [0.964, 1.03] | 1.01 [1, 1.04] | not run | not run | 20 of 20 |
Sources of the table numbers: Tables 1–3 `job55_loc_sky.run_pass` (files `job55_data/sky/*.npz`), medians and crossings `job55_loc_post.main`, `cross`, `snr_stats`; Table 4 `job55_loc_profile.run`, `area90` (files `job55_data/profile/*.npz`). All numbers are also in `job55_data/numbers.json` and `job55_data/coherent_snr.json`.

### 3.1 Unequal noise (Table 1, Figure 1: `job55_fig1_area_unequal_noise.png`)

- Per-pulsar pulsar-term SNR at array SNR 10, unequal noise, 10 / 50 / 90% over pulsars (median over sources): 0.04 / 0.24 / 1.09. The best pulsar has 2.5. Seven pulsars [5, 8] hold half the pulsar-term SNR^2. For equal noise the same numbers are 0.12 / 0.56 / 1.02, best 1.2, and 23 pulsars hold half.
- Best pulsars phased: area gain over n_ph = 0 is 3.5x with 1, 9.5x with 2, 25x with 3, 54x with 4, 190x with 6, 860x with 10, and the full 1.2e7x with 20. The 10x fall is at n_ph = 2.0 (per source 2.1 [1.7, 2.2]); the 1000x fall at 10.1 (10.0 [7.6, 10.4]).
- Nearest pulsars phased, same noise: 1.0x, 1.15x, 1.15x, 1.15x, 1.15x, 1.3x for 1, 2, 3, 4, 6, 10. The 10x fall is at n_ph = 32 (32 [19, 41]). So unequal noise by itself changes nothing; it is the choice of pulsars that matters.
- Islands, best-first: resolved for 15, 11, 9, 3, 1, 0 of 20 sources at n_ph = 1, 2, 3, 4, 6, 10. Where resolved there are 10^4–10^5 islands and the island holding the truth is small (0.6 deg^2 at n_ph = 1, ~1e-3 deg^2 at n_ph = 2–6). So with 1–10 of the best pulsars the answer is still many candidate patches, each small, with total area 115 → 0.5 deg^2. A single region appears at n_ph = 20.
- Three of 20 best-first cases at n_ph = 10 and two nearest-first cases at n_ph = 80 failed the acceptance rule and are excluded from those medians.
- The ten best pulsars have median noise 45 ns and are not near (median 1370 pc). The n_ph = 0 area is larger than for equal noise (400 against 278 deg^2) because fewer pulsars carry the Earth term.

### 3.2 Array signal-to-noise (Tables 2, 2b, Figure 2: `job55_fig2_area_vs_snr.png`)

- The n_ph for a 10x fall is 34, 11, 6.4, 3.6, 1.9 at array SNR 10, 15, 20, 30, 50. A power-law fit gives SNR^-1.7 (`snr_slope_n10`). Between SNR 10 and 20 the local slope is -2.4; above SNR 30 it flattens (n_ph x (SNR/10)^2 = 34, 25, 25, 32, 49). So SNR^-2 is right to within a factor 1.5 from SNR 10 to 30 and too steep beyond.
- The n_ph for a 1000x fall is 49, 22, 13, 8.1, 5.4: slope -1.4.
- Summed pulsar-term SNR of the phased set at the 10x crossing (`job55_data/coherent_snr.json`): 3.7, 3.3, 3.4, 3.4, 3.4 for SNR 10–50; 3.7 for unequal noise nearest-first; 3.4 for unequal noise best-first. This is the one number that carries across all cases. At the 1000x crossing it is 4.6–7.6, less constant.
- Per-pulsar pulsar-term SNR scales linearly with array SNR: median 0.56, 0.84, 1.12, 1.68, 2.80.
- No case failed the acceptance rule in these runs.

### 3.3 Ordering (Table 3)

- Five random nested orderings, equal noise, SNR 10. The median area differs between orderings by a factor 1.03–1.24 for n_ph <= 10, 1.33 at 20, 1.48 at 30 and 2.5 at 40 (on the cliff). Nearest-first lies inside or just above the random range for n_ph <= 30.
- The 10x fall is at n_ph = 37, 40, 40, 38, 34 for the five random orderings and 34 for nearest-first.
- One case of 100 failed the acceptance rule (n_ph = 40). Island counts were not computed for random orderings.

### 3.4 Frequency and chirp mass not handed over (Table 4)

Method (`job55_loc_profile.py`). At each sky point the log-likelihood is maximised over GW frequency and chirp mass inside ±5 sigma of the n_ph = 0 Fisher uncertainties (`sigmas`, from Job 54's `fisher_blocks.npz` with all pulsar-term phases free). Grid search, no optimiser. Per phased pulsar the coherent term is written as base + Re[G e^{-i dPhi}] - Re[H e^{-2i dPhi}]; base, G, H vary slowly with frequency and chirp mass and are computed exactly on a 17 x 33 grid and interpolated bilinearly (`coarse_batch`, `lin_w`); the phase dPhi is evaluated exactly on the fine grid (`make_fine`). Fine step: the fastest phased-pulsar phase (worst-case geometry, tau = 2L/c) changes by at most 1.0 rad (SNR 20) or 1.5 rad (SNR 10) per step in each direction (`grids`). Fine grids: 6e4–1.5e5 points at SNR 10, 2.4e4–4.6e4 at SNR 20, built for the ten nearest pulsars; the frequency-only search uses its own 1-D grid built for the 40 nearest (450–750 points). Amplitude, phase, inclination and polarisation stay at truth. Sky: 6000 random points per source, 3000 over the n_ph = 0 99.9% region and 375 in each of eight nested squares around the truth (3 deg down to 0.001 deg), weighted by stratum area (`sample_sky`); the 90% area is the weighted area of the highest points holding 90% of the weight (`area90`). (b) and (b2) use the same points.
Results, per-source ratio (b2)/(b), median [16th, 84th], 20 sources:

| n_ph | SNR 10 | SNR 20 |
|---|---|---|
| 0 | 1.08 [1.04, 1.21] | 1.06 [1.02, 1.16] |
| 3 | 1.14 [1.06, 1.27] | 1.86 [1.14, 2.73] |
| 6 | 1.27 [1.17, 1.46] | 4.07 [2.07, 6.54] |
| 10 | 1.50 [1.30, 1.70] | 11.4 [3.5, 46] |
| 20 (frequency only) | 2.16 [1.51, 2.81] | 1.71 [1.21, 225] |
| 40 (frequency only) | 32 [4.0, 5.5e3] | 1.01 [1.00, 1.04] |

- Almost all of the loss comes from the frequency. Frequency-only and frequency-plus-chirp-mass differ by 1–7% at n_ph <= 10.
- Gain over its own n_ph = 0 with frequency and chirp mass free: SNR 10: 1.01x, 1.05x, 1.13x for n_ph = 3, 6, 10 (against 1.04x, 1.28x, 1.54x with them handed over). SNR 20: 1.09x, 2.4x, 6.0x (against 2.0x, 9.7x, 77x).
- Once the truth peak dominates, a free frequency no longer hurts: ratio 1.01 at n_ph = 40, SNR 20. At SNR 10 that point is not reached by n_ph = 40.
- Checks. The sampled (b) area agrees with the Job 55 grid (b) area per source: median ratio 0.99–1.06 at every n_ph and both SNRs (Table 4, third column); 16–84% within 0.76–1.47. Source 0 at SNR 20 with fine steps 0.5, 1.0 and 1.5 rad gave the same areas to 1% (163/164, 144, 144, 127 deg^2 for (b2); logs `job55_logs/queue_b.log`). The (b2) n_ph = 0 area is 33% (at most 41%) of the sampled region, so truncation by the region is not expected to matter.
- Not resolved or not done: joint search at n_ph = 20 and 40; step test at SNR 10 (only 1.5 rad was run there); no other ordering; alternative fringe solutions outside ±5 sigma are excluded by construction. The profile is a maximum, not a marginal: it is an upper bound on how much a free frequency hurts compared with marginalising.

### 3.5 When a handful of phased pulsars does localise a source

A handful works when those few pulsars by themselves carry a summed pulsar-term SNR of about 3.5 or more for that source (10x smaller area), or about 5–8 (1000x). In this study that happened in two ways: a strong source in an equal-noise array (array SNR 50: two pulsars; SNR 30: four), or an ordinary source (array SNR 10) in an array where a few pulsars have several times lower noise and it is exactly those pulsars whose distances are known (two pulsars at 35–50 ns in an array whose median is 190 ns). It does not happen when the phased pulsars are chosen because they are near or because they are the ones with good distances, unless they are also the ones with high pulsar-term SNR: at array SNR 10 the ten nearest pulsars give 1.3–1.5x. Three more conditions sit behind every number here. The distances must be good to a fraction of a wavelength (Job 54: 0.3 pc costs 3.5x, 1 pc loses it). The GW frequency must be known better than the Earth term alone gives it at these SNRs; otherwise a handful buys 1.1x at SNR 10 and 6x instead of 77x at SNR 20 with ten pulsars. And even when the area falls, with fewer than about 20 phased pulsars it is many small patches, not one. So an anchor-pulsar claim should be read for: the pulsar-term SNR in each anchor pulsar (not the array SNR), whether the anchors are the best-timed pulsars, the assumed distance error against the GW wavelength, and whether frequency (and chirp mass) are fitted or fixed.

### Verified by a test, and not

Verified:
- The generalised pipeline reproduces Job 54 (source 2 to three figures; 20-source medians equal).
- The exact (frequency, chirp mass) pieces against a brute-force sum over TOAs at 30 random (sky, f, Mc) points: max error 2e-11 in lnL at SNR 10, 3e-10 at SNR 20 (`job55_loc_profile.selftest`). Against Job 54's `parts_fn` at the true f, Mc: 2e-12.
- Bilinear interpolation of the smooth pieces: max error 0.11 in the total lnL (n_ph = 10, 4 sky points, ~1200 grid nodes each, both SNRs). This is the size of the systematic error in (b2).
- Sampled areas against grid areas, and fine-step independence at SNR 20, as listed under Task 4.
Not verified:
- No half-step test of the sky grid was repeated here; Job 54's test (one source) is relied on, plus the agreement of the 8e6-cell medians with Job 54's 3e7-cell medians.
- One noise draw only for the unequal-noise array. A different draw moves the numbers; the summed-SNR rule is what should carry over, and it was not tested on a second draw.
- The summed pulsar-term SNR rule (3.3–3.7) is an empirical regularity across seven configurations at one frequency. Not tested at 20 nHz.
- Island counts for best-first and random orderings.
- 20 nHz was not run in this part.

---

## Part 4 — Housekeeping

**One line added at the top of each of** `JOB51_MAIN.md`, `JOB52_MAIN.md`, `JOB52_REST.md`, `JOB53_MAIN.md`, `JOB53_REST.md`, saying what is superseded and by which report. Nothing else in those files was changed.

**Everything in those reports that used harness priors** (constructed skies and the phase defect both apply; the phase defect is largest for these priors, which are about 1 pc for 70% of pulsars). Do not quote any of it.

| Report | Where | What |
|---|---|---|
| `JOB51_MAIN.md` | Part 1, "Retardation arms under both conventions" | every fraction in the table (harness priors, skies 100–199) and the reproduction line "harness 0.236 / 0.133 / 0.651" |
| `JOB51_MAIN.md` | Part 2 | the table "Harness priors, skies 100–199" (joint fit 0.238 / 0.076 / 0.803 and the stacking arms), and the share-of-bin-power table beside it |
| `JOB51_MAIN.md` | Part 4 | the rows labelled harness in both count tables (pulsar-term shares; K classes) |
| `JOB51_MAIN.md` | Part 3 | the array signal-to-noise statistics were computed on harness-run skies; they do not depend on the priors, but they are constructed skies and the old candidate pool (superseded by Part 1 above) |
| `JOB52_MAIN.md` | Part 1, "Harness priors (for comparison)" | the whole table (0.275 … 0.803), the harness timing line, the detectability marks 6.8 and 11.1 |
| `JOB52_MAIN.md` | Part 2, "Harness priors" | the whole arms table (Arm D 0.889 / 0.532 / 0.395 etc.) |
| `JOB52_MAIN.md` | Part 2, "By class of K" | the harness table |
| `JOB52_MAIN.md` | "Arm D at zero timing noise" | the test numbers (harness skies 100–103); the conclusion about bins above 33 nHz does not depend on the priors |
| `JOB52_MAIN.md` | Verdicts P2–P7 | every number marked harness |
| `JOB52_REST.md` | Part 3 | the table "Harness priors (50 / 50 skies)" (catalogues of 34 to 78 pulsars per sky) |
| `JOB52_REST.md` | Part 6 and **Figure 3** (`job52_fig3_information.png`) | half of the arms pooled in the fit and drawn in the figure are harness arms; the "by prior set" offsets |
| `JOB52_REST.md` | verdict P8 | "Harness: 96–97% in all four cases" |
| `JOB53_MAIN.md`, `JOB53_REST.md` | — | none (harness priors are only mentioned) |

Figures: `job52_fig1_fraction_vs_N.png` and `job52_fig2_phase_error.png` are census-only but on constructed skies with the phase defect; `job53_fig3_curve.png` and `job53_fig4_prior_width.png` are natural skies with the phase defect. For the paper use `talk_data/curve_full_detectable.csv`, `prior_slice.csv` and the heatmap files. Not in the five reports but the same applies: all of `JOB50_*.md` is harness priors.

---

## Verdicts

| | Prediction | Result | Verdict |
|---|---|---|---|
| X1 | Enlarged pool, corrected: N = 12 within 0.005 of 0.041; N = 30 between 0.08 and 0.11; every candidate within 0.02 of 0.238. No 0.90 catalogue at N = 13; at N = 30 fewer than 1 pulsar per sky | 0.041; 0.098; **0.597**; none at N = 13; **1.30** per sky at N = 30 | **Three of five hold.** The every-candidate figure and the N = 30 catalogue are wrong |
| X2 | Detectable per sky within 10% of 12.6 and 30.5 | 12.15 and 29.73 (−3.6%, −2.5%) | **Holds** |
| X3 | Unequal noise, best pulsars phased: tenfold fall in area at signal-to-noise 10 comes at n_ph between 10 and 30 | n_ph = 2.0 (per source 2.1 [1.7, 2.2]); ×860 by n_ph = 10. Nearest-first in the same array: 32 | **Wrong, in the favourable direction** |
| X4 | n_ph for a tenfold fall scales as (signal-to-noise)⁻²: about 40 at 10, 10 at 20, 4 at 30 | 34, 6.4, 3.6 (and 11 at 15, 1.9 at 50); fitted exponent −1.7 | **Holds roughly** (within a factor 1.5 from 10 to 30; too steep beyond) |
| X5 | Frequency and chirp mass free: area at n_ph ≤ 10 within a factor 2 of (b) at signal-to-noise 10, at least 3 times larger at 20 | signal-to-noise 10: ×1.14, 1.27, 1.50 at n_ph = 3, 6, 10. Signal-to-noise 20: ×1.86, 4.1, 11.4 | **Holds at 10; at 20 holds for n_ph = 6 and 10, not for 3** |

## Limits
- Part 3: one source, no background, one draw of the unequal noise, 10 nHz only; the frequency search is a maximum, not a marginal, so it bounds the damage from above; the joint frequency and chirp-mass search was not run at n_ph = 20 and 40 (frequency-only there); island counts for the best-pulsar ordering are mostly unresolved.

- "Known exactly" grants frequency, sky position, amplitude and chirp mass with no error; removing Earth terms perfectly is a bound.
- The enlarged pool is the old pool plus 300; a still larger pool would move "every candidate" again. Results at a stated N ≤ 30 do not depend on this (the known set is the top N by `arr_bg_opt` either way, once the pool contains them).
- The fit treats bins as independent and stops at 33 nHz; sources above 30 nHz in Earth frequency are not candidates.
- Each pulsar–source angle is drawn independently (no real geometry).
