# JOB 58a — Certification on the map, and the two comparison baselines

HEAD: `31d823b` (branch `MM_playground`); Job 58a files uncommitted (staged). Written 2026-11-25. Nothing here uses simulated skies, a real array, or any result of Job 57.

**Time taken.** Part B: 20 min of computing for the reported pass on 5 CPU cores (plus two discarded passes of 40 min each). Part D: about 65 min wall, 58 min of it on the GPU (one process, at most 1.5 GB). Part E: 17 s of computing.

## Five-line summary

1. **Part B.** The certified region of the map is 1.5 to 4.7 times narrower in prior width than the "right" region; for 12 binaries at a share of 0.3: 0.60 pc → 0.19 pc. The exact certification is calibrated (fraction right among certified equals the claimed probability). The margin gate used on the skies tracks "right", not "certified".
2. **Part D, as published.** Tsai, Jow & Pen's construction reproduces: the area falls by 0.73 dex per known distance at signal-to-noise 10, the dependence on signal-to-noise is (1/SNR)^(N/2) as they say, and the diffraction floor is reached at 11 known distances (theirs: about 10).
3. **Part D, Change 1 (true weights).** The scaling is lost at once. In one map of 100 equal pulsars the area falls 0.09 dex per known distance, not 0.73; the tenfold fall needs 13 known distances at signal-to-noise 10 (7 at 20). With their 4,800 pulsars, 16 known distances change the area by 4%.
4. **Part D, Change 2 (noise, 90% credible area).** A threshold, not a scaling: the area stays near its Earth-term value, broken into thousands of islands, until the known set's own pulsar-term signal-to-noise squared reaches about 15; the tenfold fall is at 34 known distances at signal-to-noise 10 and 7 at 20.
5. **Part E.** Taylor's Fisher area reproduces: it falls as σ_L² (slope 2.00), from a plateau of 362 deg² to a floor of 4.8 × 10⁻⁵ deg² (his Eq. 64 gives 5.0 × 10⁻⁵) for 20 pulsars on a 50° ring. With pulsar-term phases free it never leaves the plateau.

## Where the prompt, the papers and the code disagree

- **Part B: "this probability is exact"** needs the distance grid to resolve the likelihood peaks; on the Job 53 grid it does not for few binaries at high share. Fixed by putting the true distance on the grid. The probability window and the "right" test must also be the same window. Details in Part B.
- **Tsai, Jow & Pen: "about 9 known distances".** The current version (v2) of the paper says about 10 pulsars and about 1 arcmin; "9" and "2 arcmin" are in the older abstract text still shown on the listing page.
- **Their Eq. 8 read literally gives 0.50 dex per known distance at signal-to-noise 10; the construction gives 0.73** (0.90 at 20, against 0.65). The heuristic drops a prefactor that depends on N; three independent evaluations agree.
- **Their full-sky maps at 2, 4 and 8 wavelengths cannot show the scaling** (whole range a factor 5 to 50; the map resolution limits the last case).
- **Their pulsar-term phase is printed with (1 + n·r); their Eq. 3 implies (1 − n·r)** for the source direction. The latter was used.
- **"About 10 pulsars" is matched only through a choice the paper does not specify** (how a flat-sky patch fraction is scaled to the whole sky).
- **Their signal-to-noise is a map contrast**, (1 − 1/SNR) of the peak, with one more division by SNR. It is not the timing-residual signal-to-noise of the array used in Change 2 and in Jobs 54–55.
- **Taylor: "ring of 10 pulsars at 1 kpc, 50° from the source" is not a case in the paper.** The 50° ring has 20 pulsars; the 10-pulsar ring is at 80°. Both were run, and the prompt's case too, labelled as not published.
- **Taylor's area is 2π√det C**, the scale of an exponential fall-off, not a 90% region; the 90% area is 2.3 times larger. His set-up is chirp mass 10^9.5 M☉, 100 observations over 10 years, 100 ns.
- **Taylor: the transition σ_L = λ/(1 − cos ξ) marks the end of the fall, not its start**, in the Fisher matrix; the fall starts where σ_L is about the distance itself and saturates at about a tenth of λ/(1 − cos ξ).
- **Not recoverable from the papers' text:** whether Taylor's signal-to-noise of 10 is Earth-term or total; the N_dist values Tsai et al. ran; any number read off a figure (figures were not viewed).

---

## Part B — Certification on the map

(The same text as `JOB58a_partB.md`.)

### Summary of Part B

1. **The certified region is smaller than the right region by a factor 1.5 to 4.7 in prior width**, growing with the share. For 12 binaries at a share of 0.3: 90% are right out to 0.60 pc, 90% are certified (p = 0.1) only to 0.19 pc: **3.2 times smaller**.
2. **For shares of 0.2 or less the certified region is the region where the prior alone already decides** (90% from the prior at 0.15 pc; certified to 0.11–0.14 pc for 4 to 30 binaries).
3. **The exact certification is honest:** among certified pulsars the fraction right equals the claimed probability to within sampling error in every panel (p = 0.1: 98.5–99.7% right; p = 0.01: 99.86–99.98%).
4. **The margin gate used on the skies certifies a set, not a pulsar**, and tracks "right", not "certified": its 90% contour lies on the 90%-right contour. It is the weaker statement.
5. **At p = 0.01 the certified region shrinks again** by a further factor 2 to 4 in prior width (12 binaries, share 0.5: 0.67 pc against 2.8 pc at p = 0.1 and 11.6 pc for "right").

### Where the prompt and the code disagree

- **"In this experiment … this probability is exact"** is true only if the distance grid resolves the likelihood peaks. On the Job 53 grid (step λ/6) it does not at high share and few binaries: peaks are narrower than the step, and the grid-sampled probability was over-confident (2 and 4 binaries: purity below the claim by up to 30 to 50 standard errors in some cells). Fixed by drawing the true distance on the grid itself, so the discrete posterior is exact. The grid step (≤ 0.05 pc) is far below the 0.25 pc tolerance, so nothing physical changes.
- **The window.** `job52_rest.py:25` and the Job 53 heatmap count grid points within ceil(0.25 pc / step) of the peak, which is ±0.27 pc at a typical step, while "right" is tested at ±0.25 pc. For the exact certification both must be the same event; here both use the grid points within floor(0.25 pc / step).
- **The gate "certified" fraction can exceed the fraction right.** With 85% right, the gate keeps the 94% of pulsars with the largest margins, which are 90% pure. That is what "90% purity" means for a set; it is not a statement about any one pulsar.

### Set-up

Source: `job58a_heatmap.py` (modes `grid`, `rows`), `job58a_post.py` → `job58a_logs/heat_grid.log`, `heat_rows.log`, `post.log`; data `job58a_data/heat_grid.npz`, `heat_rows.json`.

- **Data.** N binaries, each alone in its bin with share β: z_k = e^{iκ_k L}(1 + C_k), C_k complex Gaussian with power (1 − β)/β. No timing noise, no template error.
- **Binaries.** Frequency log-uniform in 2–30 nHz, drawn afresh for every binary and realisation (not from the old source lists). Angle to the pulsar: cos μ uniform in (−0.9, 0.9). Tooth constant κ = 2πf(1 − cos μ)/c, rounded to the FFT grid; data and fit use the same rounded value.
- **Fit.** S(L) = (2/P) Σ Re(z_k e^{−iκ_k L}) − L²/2σ_d², P = (1 − β)/β, on a grid of step min(0.05 pc, shortest tooth spacing ÷ 6) across ±3σ_d. This is the joint fit for one source per bin.
- **Grid.** σ_d: 20 log steps, 0.1 to 300 pc. β: 20 values from 0.02 to 0.98, equal steps in ln[β/(1 − β)]. N = 2, 4, 8, 12, 20, 30. **2,000 realisations per cell** (standard error at most 0.011).
- **Three fractions per cell.**
  1. **Right:** tallest peak within 0.25 pc of the truth.
  2. **Certified, exact:** posterior probability within 0.25 pc of the tallest peak (normalised e^S over the prior range) at least 1 − p, for p = 0.1 and 0.01.
  3. **Certified, by the gate:** margin between the tallest peak and the best value more than 0.25 pc away; threshold set on the first 1,000 realisations of the cell as the lowest margin whose set is still 90% pure; fraction passing measured on the other 1,000.

### Results

### The table asked for: prior width at which 90% are right, and at which 90% are certified

Dedicated rows: 40 log steps in σ_d, 2,000 realisations each. Widths in pc. The prior alone gives 90% right at 0.152 pc.

**N = 12**

| β | 90% right | 90% certified, p = 0.1 | right ÷ certified | 90% certified, p = 0.01 | 90% pass the gate |
|---|---|---|---|---|---|
| 0.1 | 0.17 | 0.11 | 1.5 | below 0.1 | 0.20 |
| 0.2 | 0.24 | 0.13 | 1.8 | below 0.1 | 0.35 |
| **0.3** | **0.60** | **0.19** | **3.2** | 0.11 | 0.83 |
| 0.5 | 11.6 | 2.8 | 4.2 | 0.67 | 23 |
| 0.8 | beyond 300 | beyond 300 | — | beyond 300 | beyond 300 |

**N = 4 and N = 30, for comparison**

| N | β | 90% right | 90% certified, p = 0.1 | right ÷ certified | p = 0.01 | gate |
|---|---|---|---|---|---|---|
| 4 | 0.1 | 0.16 | 0.12 | 1.3 | below 0.1 | 0.16 |
| 4 | 0.2 | 0.16 | 0.12 | 1.4 | below 0.1 | 0.18 |
| 4 | 0.3 | 0.19 | 0.12 | 1.5 | below 0.1 | 0.20 |
| 4 | 0.5 | 0.28 | 0.14 | 2.0 | below 0.1 | 0.42 |
| 4 | 0.8 | 2.4 | 0.74 | 3.2 | 0.30 | 3.4 |
| 30 | 0.1 | 0.28 | 0.14 | 2.0 | below 0.1 | 0.32 |
| 30 | 0.2 | 2.3 | 0.54 | 4.3 | 0.15 | 6.0 |
| 30 | 0.3 | 45 | 9.5 | 4.7 | 2.3 | 115 |
| 30 | 0.5, 0.8 | beyond 300 | beyond 300 | — | beyond 300 | beyond 300 |

**One sentence:** the certified region is 1.5 to 4.7 times narrower in prior width than the right region wherever the right region extends past what the prior alone decides (for 12 binaries: 3.2 times at a share of 0.3, 4.2 times at 0.5), and requiring p = 0.01 narrows it by another factor 2 to 4.

### How much of the map (cells of the 20 × 20 grid with at least 90%)

| N | Right | Certified, p = 0.1 | Certified, p = 0.01 | Pass the gate |
|---|---|---|---|---|
| 2 | 61 | 37 | 16 | 72 |
| 4 | 120 | 90 | 60 | 136 |
| 8 | 197 | 175 | 151 | 208 |
| 12 | 225 | 203 | 184 | 231 |
| 20 | 253 | 234 | 215 | 261 |
| 30 | 274 | 256 | 238 | 281 |

On the map the three contours run parallel: at a given prior width, certification at p = 0.1 needs a share about 0.05 to 0.1 higher than "right" does, and p = 0.01 about 0.1 to 0.15 higher.

### Checks

**Among certified pulsars, the fraction right must be at least 1 − p** (cells with at least 200 certified realisations):

| N | p | Cells | Cells below 1 − p | Lowest cell | Pooled fraction right | Mean claimed probability | Purity minus claim, in standard errors: mean, worst cell |
|---|---|---|---|---|---|---|---|
| 2 | 0.1 | 110 | 0 | 0.917 | 0.9845 | 0.9844 | +0.06, −2.3 |
| 2 | 0.01 | 81 | 1 | 0.989 | 0.9986 | 0.9987 | −0.09, −5.1 |
| 4 | 0.1 | 184 | 1 | 0.895 | 0.9897 | 0.9896 | +0.02, −3.4 |
| 4 | 0.01 | 148 | 0 | 0.992 | 0.9993 | 0.9992 | +0.21, −2.2 |
| 8 | 0.1 | 244 | 0 | 0.917 | 0.9941 | 0.9945 | −0.16, −3.8 |
| 8 | 0.01 | 215 | 0 | 0.990 | 0.9996 | 0.9996 | +0.01, −7.0 |
| 12 | 0.1 | 269 | 0 | 0.927 | 0.9954 | 0.9956 | −0.06, −2.9 |
| 12 | 0.01 | 242 | 3 | 0.985 | 0.9997 | 0.9997 | −0.02, −5.4 |
| 20 | 0.1 | 296 | 0 | 0.928 | 0.9967 | 0.9965 | +0.11, −2.1 |
| 20 | 0.01 | 272 | 1 | 0.990 | 0.9998 | 0.9998 | +0.03, −2.3 |
| 30 | 0.1 | 316 | 0 | 0.922 | 0.9971 | 0.9970 | +0.00, −3.6 |
| 30 | 0.01 | 295 | 0 | 0.991 | 0.9998 | 0.9998 | +0.01, −4.4 |

- **Passes.** The pooled fraction right equals the mean claimed probability to the fourth decimal in every panel, and the mean deviation is zero within a quarter of a standard error.
- 6 of 2,672 cells fall below 1 − p (by 0.005 at most for p = 0.1; by 0.001 to 0.005 for p = 0.01). That is the count expected from sampling. The "worst cell" entries of −5 to −7 standard errors are cells where the claim is 0.9997 or more and one or two wrong decodes among a thousand make a large ratio; the Gaussian error bar is not valid there.
- Tested with "right" defined on the same window as the probability. With the strict 0.25 pc test the pooled figures are lower by 0.0001 to 0.0025 (largest for N = 2).

**The gate.** Held-out purity in cells where the gate certifies more than 1% of pulsars: median 0.91 (N = 2), 0.94 (4), 1.00 (8 and above); 10th percentile 0.86 to 0.90. So the gate delivers its 90% on average and falls a few percent short in a tenth of the cells, as on the skies.

**The two discarded passes** (kept as `job58a_data/heat_grid_v1.npz`, `_v2.npz`):

| Pass | What was wrong | Symptom |
|---|---|---|
| 1 | probability summed over ±0.27 pc, "right" tested at ±0.25 pc | purity 0.85–0.89 in 3 to 7 cells per panel, at prior widths 0.15–0.35 pc |
| 2 | windows matched, truth still off the grid | exact for N ≥ 12; N = 2 and 4 over-confident at high share (purity below claim by up to 50 standard errors) |
| 3 (reported) | truth drawn on the grid | exact for every N |

The 90%-right widths changed by 7% or less between passes (N = 12, β = 0.3: 0.57, 0.57, 0.60 pc); the certified fractions for N = 2 and 4 at high share fell in pass 3 (N = 4, β = 0.8: 90% certified at 0.81, 0.75 and 0.74 pc in passes 1 to 3; N = 4, β = 0.935, σ_d = 197 pc in pass 3: 4% certified against 52% right).

### Files

| File | What |
|---|---|
| `PAPER_figures/job58a_cert_heatmap.png` | six panels (N = 2 to 30): colour = fraction certified (exact, p = 0.1); 90% contours of right (black), certified p = 0.1 (red), p = 0.01 (orange), gate (green dashed); dotted line where the prior alone reaches 90% |
| `PAPER_figures/job58a_cert_heatmap.csv` | every cell: N, prior width, β, the four fractions, purity among certified (p = 0.1, 0.01), gate held-out purity, numbers certified |
| `PAPER_figures/job58a_cert_contours.csv` | 0.5 and 0.9 contours of each fraction (from the 3 × 3 mean), every N |
| `PAPER_figures/job58a_cert_table.csv` | the table above (N = 4, 12, 30) |

### Verdict

| | Expectation | Result | Verdict |
|---|---|---|---|
| I3 | For N = 12 at β = 0.3 the 90% width falls by at least a factor 1.5 when "certified" replaces "right" | 0.60 pc → 0.19 pc: a factor 3.2 | **Holds** |

### Limits

- Equal shares, one binary per bin, no timing noise: the per-bin model. Job 57 Part 3 shows this model, fed the real shares, reproduces the sky result within 0.011.
- The exact certification assumes the unmodelled power is Gaussian with a known level. On real skies the level must be estimated and the power is a few phasors, not a Gaussian.
- Distances live on a grid of step ≤ 0.05 pc.

---

## Part D — Tsai, Jow & Pen

### Verdict on I5a

**"I5a: Tsai, Jow & Pen's scaling is recovered in step 1 and is lost at Change 1 or Change 2." — TRUE, and it is lost already at Change 1.**

Deciding numbers (300 pc pulsars at 10 nHz, i.e. nu = r/lambda ≈ 300; area in deg²):

| | N_dist for area ÷10 | N_dist for area ÷1000 | area at N_dist = 10 relative to N_dist = 0 | N_dist where the floor is reached |
|---|---|---|---|---|
| Step 1, as published (flat sky, scaled to 4π), SNR 10 | 2 | 5 | 1/1.3×10⁷ | 11 (theirs: ~10) |
| Step 1, SNR 20 | 2 | 4 | 1/7×10⁷ | 9 |
| Step 2, one map, 4800 pulsars, SNR 10 | not reached (N_dist ≤ 100) | not reached | 1/1.02 | not reached; area −23% at N_dist = 100 |
| Step 2, one map, 4800 pulsars, SNR 20 | not reached | not reached | 1/1.05 | not reached; −45% at N_dist = 100 |
| Step 2, one map, 100 pulsars, SNR 10 | 13 | 40 | 1/8.6 | ~50 (half the array) |
| Step 2, one map, 100 pulsars, SNR 20 | 7 | 25 | 1/43 | ~40–50 |
| Step 3, 90% credible area, 100 pulsars, timing SNR 10 | 34 | 38 | 1/1.6 | cliff at N_dist = 30–40 |
| Step 3, timing SNR 20 | 7 | 14 | 1/73 | ~16 |

In words:
- Step 1 gives their result. The area falls by a constant factor per added pulsar and stops at a diffraction floor after about 10 pulsars.
- Change 1 removes it. Once the known-distance pulsars carry only their true share of the map, 10 of them are 0.2% of a 4800-pulsar array and 10% of a 100-pulsar array. The area then falls slowly: 0.09 dex per pulsar (100 pulsars, SNR 10) against 0.73 dex per pulsar in step 1. With 4800 pulsars it does not fall at all.
- Change 2 replaces the slow fall by a threshold. The area stays wide and breaks into thousands of islands until the known-distance pulsars together reach a pulsar-term SNR² of about 13–15 (area ÷10) to 18–26 (area ÷1000). At total SNR 10 that takes 34–38 of the 100 pulsars. At SNR 20 it takes 7–14.

### What was run

| Step | Script | Function | Env | Wall time |
|---|---|---|---|---|
| 1 full sky, nu = 2, 4, 8, N_side 70 | `job58a_tjp_step1.py full` | `run_full` | default python, CPU | 5.5 min. Its N_side 280 repeat with island counting was stopped after 38 min (too slow on the loaded CPUs) and replaced by the checks script. |
| 1 flat sky, nu = 300 | `job58a_tjp_step1.py flat` | `run_flat`, `torus_fraction(_mc)` | default python, CPU | 13 min |
| 1 checks (N_side 280; (1 − P) variant) | `job58a_tjp_step1_checks.py` | `run` | default python, CPU | 21 min (18 of them the N_side 280 Earth-term map) |
| 2 one map | `job58a_tjp_step2.py CASE` | `run_map`, `run_case` | `sculpt`, GPU | 21 min |
| 3 likelihood | `job58a_tjp_like.py SNR SEEDS 1e7` | `run_pass` | `sculpt`, GPU | 8 + 22 min, + 7 min for the finer N_dist list |
| tables, figure, CSV | `job58a_tjp_summary.py` | `table`, `crossing` | default python | 10 s |

Part D total: about 65 min wall (17:18–18:23), overlapping Part E, most of it queueing on one shared GPU. GPU memory seen in `nvidia-smi`: at most 1.5 GB. One GPU process at a time.

### Step 1 — theirs, as published

Construction (`job58a_tjp_step1.py`):
- Response: their Eq. (3), `zeta_geom`. Left-circular = the `+i` sign. |zeta| = 1 + n·p.
- Incoherent map: `inc_map`. 4800 pulsars at N_side = 20 pixel centres, Earth terms only. Map on N_side = 70 (58 800 pixels).
- Coherent map: `coh_terms(mode="pterm")`. N_dist pulsars, isotropic random positions, all at distance nu·lambda, pulsar term only.
- Sum: each map divided by its maximum pixel, then added (`run_full`). For N_dist = 0 the map is the incoherent map alone.
- Area: `area_rule`. f_sky = fraction of pixels above (1 − 1/SNR)·p_max. Area = 4π f_sky / SNR.
- Placements: 24 random draws per nu, nested (the first N of 32 pulsars). Median and 16–84% are over placements.
- Islands: 8-neighbour connected pixels (`Islands.count`).

Full sky, median area in deg² (fraction of sky = area / 41 253). `run_full`, N_side 70:

| N_dist | nu=2, SNR 10 | nu=4, SNR 10 | nu=8, SNR 10 | islands (nu=8) | nu=2, SNR 20 | nu=4, SNR 20 | nu=8, SNR 20 |
|---|---|---|---|---|---|---|---|
| 0 | 38.0 | 38.0 | 38.0 | 1 | 7.58 | 7.58 | 7.58 |
| 1 | 18.1 | 18.2 | 15.7 | 6 | 3.49 | 3.19 | 2.53 |
| 2 | 12.1 | 9.30 | 7.58 | 5 | 2.67 | 1.72 | 1.30 |
| 4 | 8.56 | 3.30 | 2.49 | 3 | 2.02 | 0.772 | 0.386 |
| 8 | 7.09 | 2.63 | 0.737 | 1 | 1.70 | 0.649 | 0.175 |
| 16 | 6.98 | 2.28 | 0.667 | 1 | 1.68 | 0.561 | 0.140 |
| their floor (1/nu)²/SNR² | 8.21 | 2.05 | 0.513 | | 2.05 | 0.513 | 0.128 |
| N_dist for ÷10 | not reached | 4 | 3 | | not reached | 5 | 3 |
| N_dist for ÷1000 | not reached | not reached | not reached | | not reached | not reached | not reached |

- The floor matches their diffraction formula (lambda/r)²/SNR² to within 30% on N_side = 70, and to 2–4% once the pixels resolve it (next bullet but one). It is reached at N_dist ≈ 6–8.
- These maps cannot test the slope. The whole range from N_dist = 0 to the floor is only a factor 5–50. The first-three-pulsar slope is 0.20–0.34 dex per pulsar at SNR 10 (their Eq. 8: 0.50) and 0.17–0.39 at SNR 20 (0.65).
- At nu = 8 the N_side = 70 map is at its pixel limit: the floor is 10 pixels at SNR 10 and 4 pixels at SNR 20. On an N_side = 280 map (8 placements, `job58a_tjp_step1_checks.py`) the nu = 8 floor is 0.52 deg² at SNR 10 and 0.13 at SNR 20: their formula (0.513, 0.128) to 2–4%. It is reached at N_dist ≈ 7 (SNR 10) and 6 (SNR 20), and the first-three-pulsar slope is 0.39 dex per pulsar.

Flat sky, nu = 300 (`run_flat`): |f|², f = (1/N) Σ cos(k_i·x), by inverse 2D FFT, 4096² pixels, periodic patch 0.25 rad square, 20 placements.

| N_dist | fraction of patch above threshold, SNR 10 | N-ball formula | scaled to 4π: area [deg²] | SNR 20 fraction | formula | area [deg²] |
|---|---|---|---|---|---|---|
| 0 | 1 | 1 | 4125 | 1 | 1 | 2063 |
| 1 | 0.205 | 0.201 | 844 | 0.144 | 0.142 | 297 |
| 2 | 0.0331 | 0.0318 | 137 | 0.0162 | 0.0159 | 33.5 |
| 3 | 5.91e-3 | 5.55e-3 | 24.4 | 2.02e-3 | 1.96e-3 | 4.17 |
| 4 | 1.10e-3 | 1.01e-3 | 4.55 | 2.64e-4 | 2.53e-4 | 0.544 |
| 5 | 2.13e-4 | 1.90e-4 | 0.880 | 3.46e-5 | 3.36e-5 | 0.0713 |
| 6 | 4.38e-5 | 3.63e-5 | 0.181 | (patch floor) | 4.54e-6 | 9.4e-3 |
| 8 | (patch floor) | 1.37e-6 | 5.7e-3 | | 8.55e-8 | 2.0e-4 |
| 10 | | 5.32e-8 | 3.2e-4 | | 1.66e-9 | 2.8e-5 |
| 12 | | 2.11e-9 | 1.1e-4 | | 3.3e-11 | 2.5e-5 |
| 16 | | 3.4e-12 | 9.8e-5 | | 1.3e-14 | 2.5e-5 |

- "N-ball formula" (`torus_fraction`): the fraction of phase space where all N fringe phases agree to within the threshold, 2 V_N (N/SNR)^(N/2) / (2π)^N. A direct Monte Carlo over random phases (`torus_fraction_mc`, 2×10⁷ draws) gives 0.205, 0.0331, 5.89e-3, 1.10e-3, 2.14e-4, 4.15e-5 at SNR 10: the same as the FFT maps. The formula is 2–13% low for N ≤ 6.
- **The (1/SNR)^(N_dist/2) dependence on SNR is recovered.** Ratio of the SNR 20 to the SNR 10 fraction at N = 2, 4: 0.489, 0.240. Predicted 2^(−N/2): 0.500, 0.250.
- **The fall per pulsar is steeper than (1/SNR)^(1/2).** Measured 0.73 dex per pulsar at SNR 10 (their Eq. 8 read literally: 0.50) and 0.90 at SNR 20 (0.65). The extra factor is the N-dependent prefactor V_N N^(N/2)/(2π)^N, which their heuristic drops.
- **Saturation.** Central peak (Σ(k_i·x)² < N/SNR, `peak_area`): 3.0e-7 sr = 3.5 arcmin² at SNR 10. Area by their rule = peak/SNR = 9.8e-5 deg². Their formula (lambda/r)²/SNR² = 3.65e-4 deg²; same scaling, my coefficient is 0.27. Linear size about 1–2 arcmin, as they state.
- **N_dist at the diffraction limit: 11 at SNR 10, 9 at SNR 20** (the first N at which the spurious area over the whole sky is smaller than the central peak; `load_step1_flat` in `job58a_tjp_summary.py`). Theirs: "approximately 10" (v2), 9 (older abstract). Inside the 0.25 rad patch alone the floor is reached at N_dist = 8 (SNR 10), 7–8 (SNR 20), because a small patch holds fewer false peaks.
- Islands in the patch (SNR 10): 150, 4160, 1500, 447, 108, 28 for N_dist = 1…6, then one. (The code reports 4 at the floor because the peak sits on the corner of the periodic patch.)

Choices the paper leaves open, and what I took:
1. HEALPix ordering: irrelevant.
2. Earth-term pulsars: no distance needed (Earth term only). Their data vector for the incoherent map also has no pulsar term.
3. "Randomly placed": isotropic on the sphere, independent draws, seeds `58100 + nu`. Nested sets.
4. Coherent map: pulsar term only (A = zeta·P), as the text says. Variant with the full response (1 − P) (`job58a_tjp_step1_checks.py`): same shape, but the floor is about 1.9 times higher at SNR 10 (nu = 2: 13.6 against 7.1 deg²; nu = 4: 4.2 against 2.2; nu = 8: 1.3 against 0.70, all at N_dist = 24).
5. Sign of the pulsar-term phase: the paper prints (1 + n·r) but its Eq. (3) denominator implies n is the source direction, for which the delay is (1 − n·r). I used (1 − n·r). For random pulsars the two are mirror images.
6. p_max: the maximum pixel. The source (θ = π/2, φ = 0) lies on a pixel edge for N_side = 70. Using the value at the true direction changes nothing visible.
7. Source polarisation sign (L against R): no effect on areas.
8. Flat sky: the paper gives "random wavevectors with rms ~ nu". I used the physical gradient of the pulsar-term phase, |k| = 2π nu sin(mu) for isotropic pulsars (rms 2π nu √(2/3)). Read literally (rms = nu rad⁻¹) the false-peak fractions are identical and the central peak is 26 times larger in area; saturation then comes about 2 pulsars earlier.
9. Flat sky to area: the paper does not say how a patch fraction becomes 4π f_sky. I report the patch fraction, and separately scale the false-peak fraction to the whole sky and add the central peak. The flat model has no incoherent map.
10. N_dist values: 0–16 tabulated (run to 32 on the full sky).

### Step 2 — Change 1: one map, true weights

`job58a_tjp_step2.py`, `run_map`. One array. Every pulsar contributes its Earth term with equal weight. The first N_dist also use their full response (1 − P), matched against data that contain it. No separate normalisation. Same threshold rule.
- Grid: longitude/latitude about the source. Step 0.023° for nu = 309 (1.2×10⁸ cells, 8 cells per finest fringe) with a 32× finer window on the source; 0.1° for nu ≤ 8.
- N_psr = 100: isotropic random arrays, seeds 58000–58019, the same 20 arrays as step 3. The first N_dist are the known ones.
- N_psr = 4800: their N_side = 20 grid; the known ones are a random subset (6 placements at nu = 309, 10 at nu ≤ 8).
- Islands: base grid only, first 3 placements at nu = 309.
- Open choice: for pulsars without a known distance the pulsar term in the data has an unknown phase. I used the expected map, where it drops out (as in their incoherent map).
- Check: N_psr = 4800, N_dist = 0 gives 38.2 deg² (SNR 10) and 7.70 (SNR 20). Step 1's incoherent map on HEALPix gives 38.0 and 7.58. Two independent codes.

Median area [deg²] and islands, nu = 309 (300 pc at 10 nHz):

| N_dist | 4800 psr, SNR 10 | 4800 psr, SNR 20 | 100 psr, SNR 10 | 16–84% | islands | 100 psr, SNR 20 | 16–84% | islands |
|---|---|---|---|---|---|---|---|---|
| 0 | 38.2 | 7.70 | 44.7 | 29–56 | 1 | 9.70 | 4.9–13.8 | 1 |
| 1 | 38.2 | 7.68 | 36.6 | 24–55 | 5 | 8.16 | 4.2–12.9 | 2 |
| 2 | 38.0 | 7.60 | 30.8 | 20–41 | 114 | 4.38 | 3.2–8.4 | 114 |
| 4 | 37.7 | 7.48 | 24.8 | 14–31 | 1415 | 2.71 | 1.3–4.8 | 1530 |
| 8 | 37.5 | 7.41 | 9.66 | 5.7–22 | 3155 | 0.539 | 0.23–1.9 | 1786 |
| 12 | 37.3 | 7.35 | 4.96 | 2.0–8.9 | – | 0.184 | 0.033–0.39 | – |
| 16 | 36.8 | 7.16 | 1.83 | 0.56–5.7 | 2257 | 0.0406 | 0.007–0.15 | 232 |
| 30 | 35.3 | 6.62 | 0.0533 | 0.018–0.23 | 101 | 5.1e-4 | 2.4e-4–4.8e-3 | 5 |
| 50 | 33.7 | 5.99 | 7.3e-4 | 5.8e-4–2.4e-3 | 2 | 1.5e-4 | 1.3e-4–1.8e-4 | 1 |
| 100 | 29.5 | 4.26 | 3.9e-4 | 3.7e-4–4.2e-4 | 1 | 9.4e-5 | 9.0e-5–1.0e-4 | 1 |
| fraction of sky at N_dist = 10 | 9.0e-4 | 1.8e-4 | 1.3e-4 | | | 5.5e-6 | | |
| N_dist for ÷10 | not reached | not reached | 13 | | | 7 | | |
| N_dist for ÷1000 | not reached | not reached | 40 | | | 25 | | |

- With 4800 pulsars, 16 known distances change the area by 4% (SNR 10). The known pulsars are 0.3% of the map.
- With 100 pulsars the fall is 0.09 dex per pulsar at SNR 10 and 0.15 at SNR 20 over N_dist = 0–16. Step 1 gives 0.73 and 0.90.
- The floor (3.9e-4 deg² at SNR 10 with all 100 known) is reached near N_dist = 50, not 10.
- Low nu (2, 4, 8), 100 pulsars, SNR 10: area at N_dist = 16 is 20.8, 8.2, 4.0 deg² from 44.7 at N_dist = 0. Step 1 at N_dist = 16: 7.0, 2.3, 0.67 from 38. With 4800 pulsars: 37.4, 36.4, 36.5 from 38.2. Tables in `PARTD_TABLES.md`.
- Variant with the known pulsars adding only a pulsar-term product (no Earth–pulsar cross terms; 6 placements): ÷10 at N_dist = 10 and ÷1000 at 25 (SNR 10). Same conclusion.

### Step 3 — Change 2: noise, 90% credible area, islands

`job58a_tjp_like.py`, `run_pass`. This is "measure b" of `job54_loc_sky.py` with the array passed as an argument. It imports `job54_loc_core.parts_fn` unchanged.
- 100 pulsars, isotropic random, all at 300 pc. The first N_dist are phased (coherent). The rest have the pulsar-term phase marginalised (ln I0).
- f = 10 nHz, chirp mass 1 Msun (no evolution). Source at (π/2, 0), face-on (circular), psi = 0, phase 0. Other source parameters fixed at truth. Equal white noise, 15 yr weekly (only the SNR matters).
- Expected (noiseless-data) log-likelihood. Grid step 0.004–0.015°, 10⁷ cells in the 99.9% region of the N_dist = 0 map, 64× finer window on the source. Finest fringe (0.186°) spans ≥ 12.6 cells.
- 20 arrays (seeds 58000–58019) per SNR. The truth is inside the 90% set in every case.
- **SNR here is the timing-residual matched-filter SNR of the whole array, Earth plus pulsar terms: SNR² = Σ_a |r_a|²/σ².** Their SNR is a map contrast: it sets the threshold (1 − 1/SNR)·p_max and divides the area once more. It has no noise model behind it and no link to how the signal is shared among pulsars. In step 3 the known-distance pulsars only help once their own pulsar-term SNR is large enough to pick one fringe.

| N_dist | SNR 10: area [deg²] | 16–84% | fraction of sky | islands | SNR 20: area [deg²] | 16–84% | fraction of sky | islands |
|---|---|---|---|---|---|---|---|---|
| 0 | 360 | 265–517 | 8.7e-3 | 1 | 91.7 | 64–128 | 2.2e-3 | 1 |
| 1 | 358 | 261–485 | 8.7e-3 | 20 | 69.7 | 41–127 | 1.7e-3 | 26 |
| 2 | 357 | 244–474 | 8.7e-3 | 400 | 40.6 | 30–81 | 9.8e-4 | 362 |
| 4 | 310 | 210–426 | 7.5e-3 | 2027 | 23.9 | 13–37 | 5.8e-4 | 1390 |
| 8 | 268 | 185–341 | 6.5e-3 | 3470 | 5.02 | 1.7–11 | 1.2e-4 | 1111 |
| 10 | 230 | 148–299 | 5.6e-3 | 3880 | 1.25 | 0.30–7.9 | 3.0e-5 | 453 |
| 12 | 213 | 136–272 | 5.2e-3 | 4546 | 0.421 | 0.033–4.0 | 1.0e-5 | 202 |
| 14 | 204 | 115–268 | 4.9e-3 | 4910 | 0.0211 | 0.0019–3.1 | 5.1e-7 | 22 |
| 16 | 176 | 113–255 | 4.3e-3 | 4860 | 2.5e-3 | 1.3e-3–0.84 | 5.9e-8 | 1 |
| 20 | 137 | 77–203 | 3.3e-3 | 5404 | 1.3e-3 | 1.0e-3–1.7e-3 | 3.1e-8 | 1 |
| 30 | 60.2 | 0.27–92 | 1.5e-3 | 4120 | 8.3e-4 | 6.4e-4–1.0e-3 | 2.0e-8 | 1 |
| 40 | 3.1e-3 | 2.2e-3–5.4 | 7.4e-8 | 1 | 5.9e-4 | 4.9e-4–6.8e-4 | 1.4e-8 | 1 |
| 50 | 2.0e-3 | 1.7e-3–2.4e-3 | 4.8e-8 | 1 | 4.7e-4 | 4.1e-4–5.3e-4 | 1.1e-8 | 1 |
| 100 | 8.9e-4 | 8.6e-4–1.0e-3 | 2.2e-8 | 1 | 2.2e-4 | 2.1e-4–2.5e-4 | 5.3e-9 | 1 |
| N_dist for ÷10 | 34 | | | | 7 | | | |
| N_dist for ÷1000 | 38 | | | | 14 | | | |

- SNR 10: the area hardly moves (360 → 176 deg² by N_dist = 16) while the number of islands climbs to about 5000. Then it collapses by five orders of magnitude between N_dist = 30 and 40. A second pass with N_dist = 20, 22, …, 46 on the same arrays gives the median: 60 deg² at 30, 22.6 at 34, 6.0 at 36, 0.108 at 38, 0.003 at 40. So ÷10 at 34 and ÷1000 at 38.
- SNR 20: a steady fall from the start, ÷10 at 7 and ÷1000 at 14 pulsars, single island from 16.
- Per array, the summed pulsar-term SNR² of the known set at the crossing: ÷10 at 15.0 [14.4, 15.6] (SNR 10, finer list) and 13.4 [11.8, 14.8] (SNR 20); ÷1000 at 17.7 [17.1, 19.2] and 25.6 [23.3, 30.0] (median [16%, 84%] over the 20 arrays; from `rho2_p` saved by `run_pass`). The whole array has pulsar-term SNR² 48.5 (SNR 10) and 194 (SNR 20). So the rule is a pulsar-term SNR of about 4–5 in the known set, not a number of pulsars.
- Array-to-array scatter is large: the ÷10 crossing ranges over N_dist = 20–42 (SNR 10) and 4–14 (SNR 20), because a pulsar's weight depends on where it sits relative to the source.

### Figure

`/home/mattm/projects/HSYMT/PAPER_figures/job58a_tjp_area_vs_ndist.png` (+ `.pdf`), data `job58a_tjp_area_vs_ndist.csv` (same folder; one row per plotted point: series, SNR, N_dist, median, 16%, 84%, fraction of sky).
Made by `job58a_tjp_summary.py`. Curves: step 1 full sky nu = 8; step 1 flat sky nu = 300 scaled to 4π; step 2 with 4800 and with 100 pulsars at nu = 309; step 3; and the slope (1/SNR)^(N_dist/2).

### Verified / not verified (Part D)

Verified:
- Two independent codes agree on the Earth-term-only map area (38.0 against 38.2 deg²).
- FFT maps, Monte Carlo over phases, and the closed form agree on the false-peak fraction.
- Step 2 at N_dist = 100, nu = 2 (8.5 deg²) is close to step 1's floor with the (1 − P) variant (13.6) and pulsar-term variant (7.1): same physics, different weights.
- Step 3 truth-in-set 100%; fringes resolved (≥ 12.6 cells).

Not verified:
- Any number against the paper's figures (not seen). The N_dist values they used are not known.
- How they turn the flat-sky fraction into an area. Their "≈ 10 pulsars" is matched by my full-sky scaling (11), which is my choice.
- Step 2 at nu = 309 with 4800 pulsars uses a 0.25° interpolated Earth-term sum for the 4700 pulsars not in the candidate set; the areas (hundreds of deg² above threshold) are far larger than that step.
- Step 2 island counts come from 3 placements and the base grid only.
- Step 3 is the expected likelihood with the other source parameters fixed at truth. No noise realisations, no marginalisation over frequency, amplitude, inclination, polarisation.

---

## Part E — Taylor: the ring anchor case

### What was run

`job58a_taylor_fisher.py` (env `sculpt`, CPU, 17 s). Figure: `job58a_taylor_fig.py` (2 s). Part E took about 15 min of the session.
- Model: `res_parts` = the evolving residual of `job54_loc_core.py` plus an optional free phase on each pulsar term. Earth term at 10 nHz, not evolving over the baseline. Pulsar term at the fully evolved retarded frequency.
- Set-up as in the paper: f_GW = 10 nHz, chirp mass 10^9.5 Msun, face-on, psi = 0, Phi0 = 0, source at (cos θ = 0, φ = 0), pulsars at 1 kpc, 100 observations over 10 yr, 100 ns white noise, no timing-model fit.
- Rings: `ring(n, xi)`, evenly spaced in azimuth about the source. Checked with random azimuths (seed 58).
- Parameters: θ, φ, ln f, ln h, Phi0, cos ι, psi, ln Mc, plus one distance per pulsar with a Gaussian prior σ_L. "Phase-decoupled" adds one free phase per pulsar.
- Marginalisation (their Eq. 26) by least-squares projection, not matrix inversion (`sky_fisher`, `_project`). Priors enter as extra rows. Face-on makes psi and Phi0 exactly degenerate; the projection handles that.
- Area (their Eq. 27): `area_sr` = 2π / sqrt(det F̃_sky).
- λ_GW = c/f_GW = 0.9716 pc. L = 1 kpc = 1029 λ.
- SNR = 10 is taken as the total (Earth + pulsar terms) by default. The Earth-term-only reading was also run (`snr_kind="earth"`); the paper does not say which.

### Results (total SNR 10, even ring)

`taylor_summary.csv` in `job58a_data/`; all areas are Taylor's definition, in deg².

| | 20 psr, 50° | 20 psr, 10° | 10 psr, 50° | 10 psr, 80° |
|---|---|---|---|---|
| Earth-term SNR / pulsar-term SNR | 6.18 / 6.31 | 5.37 / 5.37 | 6.18 / 6.31 | 5.57 / 5.82 |
| Plateau, no distance information, phase-linked | 362 | 24.0 | 362 | 619 |
| Plateau, phase-decoupled | 388 | 24.1 | 388 | 648 |
| Phase-linked at σ_L = 10³ λ | 195 | 9.20 | 254 | 505 |
| Phase-linked at σ_L = 10² λ | 4.19 | 0.149 | 8.28 | 26.3 |
| (4π/N)(σ_L/L)² tan²(ξ/2) at 10² λ | 4.23 | 0.149 | 8.46 | 27.4 |
| Floor, phase-linked, σ_L = 10⁻³ λ | 4.78e-5 | 1.14e-3 | 4.78e-5 | 3.90e-5 |
| Floor, distances exactly known | 4.78e-5 | 1.14e-3 | 4.78e-5 | 3.90e-5 |
| Eq. 64 as printed | 5.01e-5 | 1.08e-3 | 5.01e-5 | 4.00e-5 |
| Eq. 64 with pulsar-term SNR and retarded frequency (`floor_pterm`) | 4.78e-5 | 1.14e-3 | 4.78e-5 | 3.90e-5 |
| Phase-decoupled at σ_L = 10⁻³ λ | 312 | 24.0 | 312 | 442 |
| Eq. 53 with Earth-term SNR | 356 | 11.1 | 356 | 1605 |
| Eq. 53 with total SNR | 136 | 3.21 | 136 | 498 |
| Earth terms alone, other parameters known (`earth_only_area`) | 355.9 | 11.12 | 355.9 | 1605 |
| σ_L where the fall starts (area = half the plateau) | 930 λ | 1270 λ | 656 λ | 477 λ |
| σ_L where it saturates (area = twice the floor) | 0.334 λ | 8.68 λ | 0.236 λ | 0.119 λ |
| λ/(1 − cos ξ) | 2.80 λ | 65.8 λ | 2.80 λ | 1.21 λ |
| saturation σ_L × (1 − cos ξ)/λ | 0.119 | 0.132 | 0.084 | 0.098 |
| 1/(2π × pulsar-term SNR per pulsar) | 0.113 | 0.132 | 0.080 | 0.086 |
| log-log slope in between | 2.00 | 1.97 | 2.00 | 2.00 |

The curve (20 pulsars, 50°, phase-linked), σ_L/λ → area [deg²]: 10⁴ → 359; 10³ → 195; 316 → 37.9; 100 → 4.19; 10 → 0.0424; 1 → 4.71e-4; 0.316 → 9.0e-5; 0.1 → 5.2e-5; 0.01 → 4.78e-5; 0.001 → 4.78e-5. Conditional (other source parameters known) and marginal areas agree to four digits on the even ring.

What this shows:
- **Slope.** Area ∝ σ_L² over about three decades. In that range the area is (4π/N)(σ_L/L)² tan²(ξ/2) to 1–4%. It does not depend on SNR there. This is the abstract's ΔΩ ∝ (σ_L/L)².
- **Floor.** 4.8e-5 deg² for both 50° rings, 3.9e-5 for the 80° ring, 1.1e-3 for the 10° ring. Their conclusion "about 1e-5 deg² at SNR 10" is the right order. If SNR = 10 means the Earth term alone the floor is 1.8e-5 deg² (50°) and 1.2e-5 (80°).
- **Eq. 64** is reproduced to 0.05% when the source does not evolve (chirp mass → 1 Msun: 5.009e-5 against 5.010e-5 at 50°; five rings checked). With the paper's 10^9.5 Msun the pulsar term is at 0.94 f (50°) and Eq. 64 as printed is 5% high at 50°, 5% low at 10°, 3% high at 80°. Those three are lucky radii. Over ring radii 5–175° (69 values) Eq. 64 as printed is within 10% of the evolving form at only 13; the ratio runs from 5×10⁻⁵ to 10, because sin²[ωL(1 − cos ξ)] has zeros that evolution removes. Written with the pulsar-term SNR and the retarded frequency (`floor_pterm`) it matches the Fisher floor to 0.1% at the four rings run. Eq. 64 is stated for a non-evolving source; using it on the evolving set-up is my test, not the paper's claim.
- **Eq. 53** is exact for the Earth terms alone (355.9 against 355.9 deg²) when SNR_a is the Earth-term SNR. With the total SNR it is a loose bound: 136 against my 362–388 at 50°. If the paper's SNR = 10 is Earth-term only, my plateau is 138–148 deg² against Eq. 53 = 136.
- **Where the fall starts.** In the Fisher matrix it starts at σ_L ≈ 500–1300 λ, i.e. σ_L ≈ 0.5–1.3 L, where (4π/N)(σ_L/L)² tan²(ξ/2) meets the plateau. It does not start at λ/(1 − cos ξ).
- **Where it saturates.** At σ_L ≈ λ / [2π × (pulsar-term SNR per pulsar) × (1 − cos ξ)], which is 0.08–0.13 of λ/(1 − cos ξ) here. So the paper's "σ_L ≤ λ/(1 − cos ξ)" has the right dependence on ξ. It marks the end of the fall to within a factor ~10, not its start.
- **Phase-decoupled** stays on the plateau at every σ_L (388 → 312 deg² at 50°): without the phase link, distances do not help.
- **10 against 20 pulsars at fixed total SNR:** same plateau and same floor; the 10-pulsar ring is 2× worse on the σ_L² slope (N in the formula).
- **Area definition.** Taylor's ΔΩ = 2π sqrt(det C). The 90% area is ln(10) = 2.303 times larger: floor 1.10e-4 deg², plateau 833 deg² (20 pulsars, 50°). The CSVs carry both.
- Random azimuths instead of even spacing: plateau +10% (20 psr) to +25% (10 psr), floor +10% to +26%, start of the fall within 15%, saturation within 1%.
- Ring-radius sweep (their Fig. 5 set-up, 20 pulsars, σ_L/λ = 10³…0.1): `job58a_data/taylor_area_vs_radius.csv`. Not plotted.

### Figure

`/home/mattm/projects/HSYMT/PAPER_figures/job58a_taylor_anchor.png` (+ `.pdf`), data `job58a_taylor_anchor.csv` (exactly the plotted points; both area definitions). Area against σ_L/λ for the three rings, phase-linked and phase-decoupled, with Eq. 53, Eq. 64 and λ/(1 − cos ξ) marked. The two phase-decoupled 50° curves lie on top of each other.

### Where the prompt had it wrong, and what could not be recovered

- "Ring of 10 pulsars at 1 kpc, 50° from the source" is not a case in the paper as read. The paper has 10 pulsars at 80° (Fig. 4) and 20 pulsars at 10° and 50° (Fig. 7). The published anchor here is the 20-pulsar 50° ring. The 10-pulsar 50° ring was run as well and labelled as not the paper's.
- "The transition at σ_L ≤ λ/(1 − cos ξ)": see above. In the Fisher matrix this is where the fall ends (within a factor ~10), not where it begins.
- Eq. 64 as printed (non-evolving) does not describe the paper's own evolving set-up away from a few ring radii. It is exact without evolution.
- Not recovered: whether SNR = 10 is Earth-only or total; which SNR_a enters Eq. 53; any value from the figures (not seen); the "about 1e-5 deg²" in the conclusions is matched in order of magnitude only (4.8e-5 total-SNR reading, 1.8e-5 Earth-SNR reading).
- Not done: the distance sweep 0.25–4 kpc (Fig. 9).

### Caveat that links the two parts

Between the start and the end of the fall the Fisher area is a linearised number. A Gaussian prior on L wider than λ/[2π(1 − cos ξ)] cannot represent phase wrapping, so the true posterior there is a set of fringes inside the Fisher ellipse. Part D step 3 shows this directly: thousands of islands until the phased set is strong enough. The Fisher floor and the plateau are safe; the σ_L² slope is an envelope, not a 90% area.

---

---

## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| I3 | Certified region smaller than the right region: for N = 12 at β = 0.3 the 90% width falls by at least 1.5 | 0.60 pc → 0.19 pc, a factor 3.2 | **Holds** |
| I5a | Tsai, Jow & Pen's scaling is recovered in step 1 and is lost at Change 1 or Change 2 | recovered (0.73 dex per known distance, floor at 11); lost at Change 1 already (0.09 dex per known distance with 100 pulsars) | **Holds** |

## Kept for Job 58b

All array-dependent functions take the array as arguments: `run_map(p_all, cand_idx, nu_cand)` (matched-filter maps), `run_pass(arr, s, snr, sig, order)` (likelihood area and islands), `setup(p_hats, L_pc, sigma)` (Fisher). The 135-pulsar array of `PAPER_figures/ipta_array.csv` can be passed in directly.

## Files

Scripts (work dir): `job58a_tjp_step1.py`, `job58a_tjp_step1_checks.py`, `job58a_tjp_step2.py`, `job58a_tjp_like.py`, `job58a_tjp_summary.py`, `job58a_taylor_fisher.py`, `job58a_taylor_fig.py`.
Data (`job58a_data/`): `tjp_step1_full_ns70_pterm.npz`, `tjp_step1_flat_physical.npz`, `tjp_step1_check_*.npz`, `tjp_step2_*.npz`, `tjp_step3_*.npz`, `tjp_earth4800_nside20.npy`, `taylor_summary.csv`, `taylor_area_vs_sigmaL.csv`, `taylor_area_vs_radius.csv`, `PARTD_TABLES.md`.
Logs: `job58a_logs/tjp_*.log`, `taylor_fisher.log`.
Figures and CSVs: `/home/mattm/projects/HSYMT/PAPER_figures/job58a_tjp_area_vs_ndist.{png,pdf,csv}`, `job58a_taylor_anchor.{png,pdf,csv}`.
All array-dependent functions take the array as arguments (`run_map(p_all, cand_idx, nu_cand)`, `run_pass(arr, s, snr, sig, order)`, `setup(p_hats, L_pc, sigma)`), so a real 135-pulsar array with its own distances and noise can be passed in.
Nothing was committed or added to git. No existing file was edited.
