# Job 59 — common-count detectable set, one definition of "certified", antenna patterns

Written 2026-11-26. Repository `HSYMT`, branch `MM_playground`, HEAD `31d823b`; all files staged, nothing committed. Real array of 135 pulsars, **100 ns per 14 days for every pulsar**, real positions and real σ_d. Holodeck skies 100–299 (Part 3: 100–199). Machine as Job 58b left it. "Right" = recovered distance within 0.25 pc of the truth.

## Five lines

1. **Detectable set, counted with the background common to all pulsars, 45 yr:** median 5 binaries per sky (10th–90th percentile 2–7; mean 4.7; old count: median 11). With that set known, **5.1% of pulsars are right [4.6%, 5.6%]** — 6.8 of 135. Twelve known gave 13.2%.
2. **Shorter spans:** 20 yr: median 1 detectable, 1.7% right. 15 yr: median 1, 1.4% right (prior alone: 1.2%). **At 15 years 71% of skies have at least one detectable binary** at threshold 3; 11% at threshold 5.
3. **Certified by the posterior-probability test, twelve known, 45 yr:** 2.5 pulsars per sky at p = 0.1 (the gate: 3.7), 1.3 at p = 0.01. 84% of them (p = 0.1) are the five pulsars with σ_d below 6 pc. With the common-count detectable set known: 1.25 per sky, of which 0.94 is J0437−4715.
4. **The test is honest on the skies:** among certified pulsars the fraction right is 0.97–0.99 at p = 0.1 and 0.98–1.00 at p = 0.01 in all twelve rows, and matches the mean claimed probability within sampling error.
5. **Antenna patterns do not move the headline:** twelve known, 45 yr: 0.134 → 0.132; 15 yr: 0.038 → 0.044. The spread of shares widens (10th percentile 0.058 → 0.002, 90th 0.42 → 0.50).

## Where the prompt and the code disagree

- **"10 detectable per sky becomes about 3.6."** That was Part C: 40 skies, array resampled with replacement to 120. On the real 135 pulsars and 200 skies the old count is 10.8 per sky (median 11) and the common count is 4.7 (median 5): a factor 2.3, not 3.
- **J0437−4715 is certified by its prior alone at p = 0.1.** With no data the probability of being more than 0.25 pc from the prior centre is 0.020 (σ_d = 0.11 pc). So "none certified at 15 and 20 years" cannot hold at p = 0.1 for any known set. At p = 0.01 the prior alone is not enough.
- **The posterior probability needed the Job 58a fix on the skies too.** The true distance is moved to the nearest point of the fit grid (shift at most 0.025 pc), and "right" and the probability use the same window. So every fit was rerun; Job 58b's stored fits kept only the margin. The new fits differ from Job 58b's in 1–4 pulsars of 135 per sky (sky 100); twelve known, 45 yr, skies 100–199: 0.134 here, 0.133 in Job 58b.
- **`detect` in `job58b_partC.py` has no inclination**: both polarisations enter at equal strength, polarisation angle random. Used as written for the count (`job59_common.py:39-50`, same seeds). Part 3 draws an inclination.
- **The common-count set is not the top of the Job 58b ranking.** That ranking is by the independent-background signal-to-noise ratio. For Part 1 the candidates are ranked by the common-count ratio and those at 3 or above are known (`job59_run.py:28-35`).
- **Part 3, what "scale by the response" touches.** The machine already draws a random phase for every term in every pulsar, so only amplitudes change. Timing noise is unchanged. The twelve known binaries are the same twelve as without patterns (array-level ranking, no patterns in it).
- **The gate numbers in Part 2 are recomputed on the new fits** (3.7 per sky for twelve known at 45 yr; Job 58b had 3.6).
- **Own-noise rows:** dropped here. `JOB58b.md` and `JOB58b_partA.md` still contain them; not edited.

## The two flagged-par items

Script `job59_flag.py`, log `job59_logs/flag.log`. Copy of the table before the change: `job59_data/ipta_array.before59.csv`.

- **New columns in `PAPER_figures/ipta_array.csv`:** `par_chi2r` (reduced χ² written in the par file; 88 files have one) and `par_chi2r_gt2` (1 for the 16 MeerKAT refits above 2). No distance or σ_d changed.
- **The 16:** J0437−4715 (145), J1909−3744 (32), J1804−2858 (7.9), J1125−6014 (5.6), J1125−5825 (4.8), J1017−7156 (4.7), J1431−5740 (4.0), J1802−2124 (3.5), J1600−3053 (2.8), J1045−4509 (2.6), J1643−1224 (2.5), J2145−0750 (2.3), J1022+1001 (2.3), J1744−1134 (2.3), J1843−1113 (2.2), J1652−4838 (2.0).
- **Eight of them are among the 30 tightest priors** (30th: 68.8 pc). Only two take their prior from the flagged par file. CSV: `PAPER_figures/job59_flagged_pars.csv`.

| Pulsar | Rank by σ_d | Rule | Reduced χ² | σ_d used [pc] | Par-file σ_d with parallax error × √χ² [pc] | σ_d if inflated [pc] | Rank if inflated | Why |
|---|---|---|---|---|---|---|---|---|
| J0437−4715 | 1 | 1 | 145.4 | 0.11 | 33.3 | 0.11 | 1 | prior from the checked table |
| J1909−3744 | 3 | 1 | 32.3 | 3.00 | 108.3 | 3.00 | 3 | prior from the checked table |
| **J1744−1134** | 4 | 2 | 2.3 | **3.68** | 5.53 | **4.51** | 4 | inflated par error is wider than the table's 4.51 pc, so rule 2 falls back to the table |
| J2145−0750 | 7 | 1 | 2.3 | 13.56 | 30.8 | 13.56 | 7 | prior from the checked table |
| J1022+1001 | 9 | 1 | 2.3 | 17.78 | 60.7 | 17.78 | 9 | prior from the checked table |
| J1600−3053 | 17 | 1 | 2.8 | 38.61 | 300.6 | 38.61 | 17 | prior from the checked table |
| **J1652−4838** | 27 | 2 | 2.0 | **64.58** | 93.29 | **93.29** | 33 | prior from the par file |
| J1045−4509 | 29 | 4 | 2.6 | 67.74 | — | 67.74 | 29 | prior from the dispersion measure |

Inflating would change two priors: J1744−1134 3.68 → 4.51 pc, J1652−4838 64.6 → 93.3 pc.

## Part 1 — the detectable set, background common to all pulsars

**Definition** (`job59_common.py:39-50`, = `detect` of `job58b_partC.py`, common treatment): signal-to-noise ratio² = Σ over the two polarisations of sᵀC⁻¹s, with C = (timing noise + other pulsar terms) on the diagonal + (other Earth terms) × Hellings–Downs correlation between pulsars; real antenna patterns scaled so the sky mean equals the machine's 0.2. Known set = candidates at 3 or above, per sky and per span. Runs: `job59_run.py`, parts `job59_data/parts_std_{45,20,15}/`. 200 skies, 27,000 pulsars per row. CSV: `PAPER_figures/job59_P1_detectable.csv`.

| Span | Timing | Detectable per sky, median | 10th–90th pct | mean | Skies with none | At threshold 5: median (mean) | Skies with none at 5 | Old count (independent), median | Fraction right [95%] | of 135 |
|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | ×1 | 5 | 2–7 | 4.66 | 0.00 | 1 (1.32) | 0.23 | 11 | 0.051 [0.046, 0.056] | 6.8 |
| 45 yr | ×10 | 5 | 2–7 | 4.66 | 0.00 | 1 (1.32) | 0.23 | 11 | 0.068 [0.061, 0.075] | 9.2 |
| 20 yr | ×1 | 1 | 0–3 | 1.66 | 0.15 | 0 (0.31) | 0.72 | 4 | 0.017 [0.016, 0.018] | 2.3 |
| 15 yr | ×1 | 1 | 0–2 | 1.09 | 0.29 | 0 (0.12) | 0.89 | 3 | 0.014 [0.013, 0.016] | 2.0 |

- "Old count" = Job 51 definition (background independent in every pulsar), same skies.
- Prior alone: 0.012 [0.012, 0.013].
- Twelve known for comparison (same fits, Part 2 runs): 45 yr 0.132, 20 yr 0.048, 15 yr 0.036 (Job 58b values).

**By number detectable in the sky (45 yr, timing ×1):**

| Detectable binaries in the sky | Skies | Fraction right [95%] |
|---|---|---|
| 1–2 | 27 | 0.019 [0.015, 0.023] |
| 3–4 | 69 | 0.028 [0.024, 0.032] |
| 5–7 | 92 | 0.066 [0.061, 0.072] |
| 8 or more | 12 | 0.131 [0.108, 0.153] |

**Check against reality.** At 15 years 71% of skies have at least one binary at signal-to-noise ratio 3 or above (20 years: 85%). At 5 or above: 11% (20 years: 28%). The real 15-year array is noisier than 100 ns, so these are upper bounds.

**Running tally out of 135, detectable set (common count) known.** CSV: `PAPER_figures/job59_P1_running_tally.csv`.

| Step | What is added | Right, of 135 | Fraction [95%] |
|---|---|---|---|
| 1 | Known binaries and timing noise only | 66.3 | 0.491 [0.444, 0.541] |
| 2 | Add the faint background | 36.0 | 0.266 [0.233, 0.299] |
| 3 | Add every other binary | 9.7 | 0.072 [0.062, 0.081] |
| 4 | Add the pulsar term's time delay (the reference) | 6.8 | 0.051 [0.046, 0.056] |
| 5 | Timing ×10 | 9.2 | 0.068 [0.061, 0.075] |
| 6 | Perfect timing | 9.3 | 0.069 [0.062, 0.076] |
| 7 | 20-year span (timing ×1) | 2.3 | 0.017 [0.016, 0.018] |
| 7 | 15-year span (timing ×1) | 2.0 | 0.014 [0.013, 0.016] |
| 2–3 swapped | Binaries first, then the faint background | 66.34 → 10.00 → 9.70 |  |

- Step 1 is only 66 of 135 because five known binaries leave many pulsars without a fine enough tooth; twelve known gave 133.
- As before, the other binaries do the damage (66 → 10), not the faint background.

## Part 2 — one definition of "certified" on the skies

**The test** (`job59_common.py:63-64` and `:95`; quoted: `cp.where(dist > self.nwf, e, 0.0).sum()/e.sum()` and `out["w|"+name] = bool(abs(i0-it) > grp.nwf)`, with `nwf = int(np.floor(H.TW/self.dL+1e-9))`): from the joint fit's S(L), probability outside = Σ e^S over grid points more than floor(0.25 pc ÷ step) from the tallest peak ÷ Σ e^S over the prior range (±3σ_d). Certified if that is at most p. "Right" = peak within the same number of grid points of the truth. Empty known set: the prior's own probability (`job59_run.py:40-43`: `po = 1.0-erf(0.25/(np.sqrt(2)*s))/erf(3/np.sqrt(2))`).

**Numerical test, one sky (sky 100, `job59_logs/test_std45.log`):** against Job 58b's fit the "right" flags differ for 2 of 135 (twelve known), 1 (every candidate); margins correlate at 0.975; largest shift of the truth 0.0249 pc.

"Gate" = the Job 52/57/58b margin gate (threshold for 90% purity on even skies, applied to odd skies), on the same fits. 200 skies. CSV: `PAPER_figures/job59_P2_certified.csv`.

| Span | Timing | Known | Gate: certified per sky | p = 0.1: certified per sky | right among them [95%] | mean claimed | p = 0.01: certified per sky | right among them [95%] | mean claimed |
|---|---|---|---|---|---|---|---|---|---|
| 45 yr | ×1 | 12 binaries | 3.7 (purity 0.92) | 2.50 | 0.990 [0.980, 0.998] | 0.978 | 1.33 | 0.996 [0.988, 1.000] | 0.999 |
| 45 yr | ×10 | 12 binaries | 5.5 (purity 0.93) | 4.63 | 0.974 [0.963, 0.984] | 0.973 | 2.15 | 1.000 [1.000, 1.000] | 0.998 |
| 45 yr | ×1 | detectable set (common count) | none reaches 90% | 1.25 | 0.988 [0.973, 1.000] | 0.985 | 0.87 | 1.000 [1.000, 1.000] | 0.999 |
| 45 yr | ×10 | detectable set (common count) | 1.9 (purity 0.96) | 1.74 | 0.986 [0.969, 0.997] | 0.982 | 1.11 | 0.995 [0.985, 1.000] | 0.999 |
| 45 yr | ×1 | every candidate | 106.1 (purity 0.89) | 77.25 | 0.986 [0.984, 0.988] | 0.986 | 53.53 | 0.998 [0.997, 0.999] | 0.998 |
| 45 yr | ×10 | every candidate | 122.7 (purity 0.89) | 93.44 | 0.990 [0.989, 0.992] | 0.990 | 73.06 | 0.999 [0.998, 0.999] | 0.999 |
| 20 yr | ×1 | 12 binaries | none reaches 90% | 1.06 | 0.986 [0.968, 1.000] | 0.987 | 0.78 | 1.000 [1.000, 1.000] | 0.998 |
| 20 yr | ×1 | detectable set (common count) | none reaches 90% | 0.93 | 0.984 [0.962, 1.000] | 0.983 | 0.44 | 0.989 [0.963, 1.000] | 0.997 |
| 20 yr | ×1 | every candidate | 8.4 (purity 0.91) | 5.92 | 0.973 [0.964, 0.982] | 0.968 | 2.27 | 1.000 [1.000, 1.000] | 0.998 |
| 15 yr | ×1 | 12 binaries | none reaches 90% | 1.03 | 0.981 [0.961, 0.995] | 0.984 | 0.65 | 1.000 [1.000, 1.000] | 0.998 |
| 15 yr | ×1 | detectable set (common count) | none reaches 90% | 0.90 | 0.966 [0.938, 0.989] | 0.981 | 0.31 | 0.984 [0.945, 1.000] | 0.997 |
| 15 yr | ×1 | every candidate | 2.7 (purity 0.92) | 2.01 | 0.985 [0.972, 0.995] | 0.978 | 1.14 | 0.991 [0.978, 1.000] | 0.999 |

**The check.** Fraction right among certified is at least 0.9 in every row at p = 0.1 (lowest 0.966) and matches the mean claimed probability: difference between −1.4 and +1.9 standard errors. At p = 0.01 two rows sit just under 0.99: detectable set at 20 yr (0.989, 1 wrong of 88) and at 15 yr (0.984, 1 wrong of 62). Largest shortfall: every candidate known, 15 yr, p = 0.01: 0.991 against 0.999 claimed (2 wrong of 228; −2.9 standard errors). So: no measurable over-confidence at p = 0.1; at p = 0.01 at most about 1 wrong per 100 where 1 per 1,000 is claimed, seen only at short spans with few cases. The unmodelled power being a few binaries rather than Gaussian does not break the test at this sample size.

**Which pulsars, fraction of the 200 skies** (gate columns: fraction of the 100 held-out skies; blank = gate does not reach 90%). Fourteen tightest priors; all 135 in `PAPER_figures/job59_P2_who.csv`.

| Pulsar | σ_d [pc] | 12 known: p = 0.1 | p = 0.01 | gate | Detectable set: p = 0.1 | p = 0.01 | gate | 12 known, timing ×10: p = 0.1 | p = 0.01 | gate | 12 known, 20 yr: p = 0.1 | 12 known, 15 yr: p = 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| J0437−4715 | 0.11 | 0.975 | 0.910 | 0.960 | 0.940 | 0.775 |  | 0.990 | 0.940 | 0.990 | 0.940 | 0.955 |
| J2222−0137 | 0.97 | 0.575 | 0.255 | 0.550 | 0.195 | 0.075 |  | 0.760 | 0.435 | 0.750 | 0.115 | 0.075 |
| J1909−3744 | 3.00 | 0.140 | 0.025 | 0.200 | 0.015 | 0.000 |  | 0.260 | 0.090 | 0.280 | 0.000 | 0.000 |
| J1744−1134 | 3.68 | 0.275 | 0.055 | 0.350 | 0.045 | 0.015 |  | 0.410 | 0.170 | 0.420 | 0.005 | 0.000 |
| J0030+0451 | 5.41 | 0.125 | 0.030 | 0.220 | 0.030 | 0.005 |  | 0.305 | 0.140 | 0.350 | 0.005 | 0.000 |
| J1713+0747 | 12.91 | 0.020 | 0.005 | 0.030 | 0.000 | 0.000 |  | 0.055 | 0.005 | 0.040 | 0.000 | 0.000 |
| J2145−0750 | 13.56 | 0.035 | 0.010 | 0.090 | 0.000 | 0.000 |  | 0.100 | 0.025 | 0.140 | 0.000 | 0.000 |
| J1730−2304 | 13.88 | 0.025 | 0.005 | 0.080 | 0.005 | 0.000 |  | 0.150 | 0.015 | 0.190 | 0.000 | 0.000 |
| J1022+1001 | 17.78 | 0.010 | 0.005 | 0.070 | 0.000 | 0.000 |  | 0.080 | 0.005 | 0.100 | 0.000 | 0.000 |
| J0636−3044 | 19.40 | 0.050 | 0.010 | 0.130 | 0.005 | 0.000 |  | 0.155 | 0.040 | 0.190 | 0.000 | 0.000 |
| J2124−3358 | 19.74 | 0.020 | 0.000 | 0.050 | 0.005 | 0.000 |  | 0.085 | 0.010 | 0.130 | 0.000 | 0.000 |
| J0711−6830 | 21.24 | 0.045 | 0.010 | 0.090 | 0.000 | 0.000 |  | 0.190 | 0.065 | 0.210 | 0.000 | 0.000 |
| J1518+4904 | 21.51 | 0.015 | 0.000 | 0.020 | 0.000 | 0.000 |  | 0.040 | 0.010 | 0.060 | 0.000 | 0.000 |
| J1630+3734 | 25.88 | 0.060 | 0.005 | 0.100 | 0.000 | 0.000 |  | 0.225 | 0.060 | 0.230 | 0.000 | 0.000 |

- Twelve known, 45 yr, p = 0.1: 2.50 per sky, of which the five pulsars with σ_d below 6 pc hold 2.09 (84%). At p = 0.01: 1.33, of which 1.27 (96%).
- Timing ×10: 4.63 per sky at p = 0.1, the five hold 2.72 (59%).
- Detectable set (common count), 45 yr: 1.25 per sky at p = 0.1; J0437−4715 0.94, J2222−0137 0.20, all others together 0.11.
- 20 and 15 yr, twelve known: 1.06 and 1.03 per sky at p = 0.1, which is J0437−4715 (0.94, 0.955; its prior alone certifies it) plus J2222−0137 (0.115, 0.075). At p = 0.01: J0437−4715 alone, in 78% and 65% of skies; here the data do the work, the prior alone gives probability 0.980.
- Every candidate known, 45 yr: 77 per sky at p = 0.1 (gate 106), 54 at p = 0.01.
- The gate and the test pick nearly the same pulsars; the test is stricter by a factor 0.7 (twelve known) and gives a number per pulsar.

## Part 3 — antenna patterns in the distance fit

Done; 15 minutes of code, no change to the collector (`job59_common.py`, class `Pat`, lines 128-144; quoted: `l2["P0"] = loc["P0"]*g; l2["Pc"] = loc["Pc"]*g[cand]; l2["rho_off"] = loc["rho_off"]*np.sqrt(g[cand])`).

- **What changes:** in pulsar i, the power of binary k (Earth term and pulsar term, known or not) is multiplied by g = [(F₊(1+cos²ι)/2)² + (F×cos ι)²] ÷ (2/15). cos ι uniform in (−1, 1), polarisation angle uniform in (0, π), one draw per binary per sky, seed `[59, 3, 8000, sky]`. Positions as Job 58b (seed `[58, 1, 8000, sky]`).
- **Normalisation test:** mean of g over 400,000 random directions, inclinations and angles: 0.998. Over the twelve known binaries × 135 pulsars × 100 skies: mean 0.995; 10th / median / 90th percentile 0.016 / 0.51 / 2.75.
- Timing noise unchanged (`rho_off` rescaled with the power so `job54_common.build`'s noise level stays put).
- 100 skies (100–199), twelve known, timing ×1. "As Job 58b" = the Part 2 fits on the same skies. CSV: `PAPER_figures/job59_P3_patterns.csv`, `job59_P3_ten_tightest.csv`.

| Span | Fit | Fraction right [95%] | of 135 | Certified per sky, p = 0.1 | right among them | Certified per sky, p = 0.01 | right among them | Share of its bins held by a known pulsar term: 10th / median / 90th pct |
|---|---|---|---|---|---|---|---|---|
| 45 yr | as Job 58b (same amplitude in every pulsar) | 0.134 [0.124, 0.145] | 18.0 | 2.53 | 0.988 | 1.36 | 1.000 | 0.058 / 0.171 / 0.421 |
| 45 yr | with antenna patterns | 0.132 [0.122, 0.143] | 17.9 | 2.66 | 0.977 | 1.35 | 0.993 | 0.002 / 0.092 / 0.503 |
| 15 yr | as Job 58b (same amplitude in every pulsar) | 0.038 [0.035, 0.040] | 5.1 | 1.02 | 1.000 | 0.66 | 1.000 | 0.018 / 0.055 / 0.177 |
| 15 yr | with antenna patterns | 0.044 [0.040, 0.048] | 5.9 | 1.02 | 1.000 | 0.64 | 1.000 | 0.001 / 0.028 / 0.225 |

**Ten tightest priors: fraction of skies right, and certified at p = 0.1**

| Pulsar | σ_d [pc] | 45 yr right, as 58b | certified | right, patterns | certified | 15 yr right, as 58b | certified | right, patterns | certified |
|---|---|---|---|---|---|---|---|---|---|
| J0437−4715 | 0.11 | 1.00 | 0.98 | 0.99 | 0.98 | 0.99 | 0.95 | 1.00 | 0.93 |
| J2222−0137 | 0.97 | 0.81 | 0.57 | 0.78 | 0.51 | 0.50 | 0.07 | 0.50 | 0.08 |
| J1909−3744 | 3.00 | 0.59 | 0.15 | 0.57 | 0.19 | 0.21 | 0.00 | 0.26 | 0.01 |
| J1744−1134 | 3.68 | 0.72 | 0.28 | 0.66 | 0.22 | 0.23 | 0.00 | 0.21 | 0.00 |
| J0030+0451 | 5.41 | 0.66 | 0.12 | 0.48 | 0.13 | 0.24 | 0.00 | 0.21 | 0.00 |
| J1713+0747 | 12.91 | 0.38 | 0.02 | 0.36 | 0.05 | 0.12 | 0.00 | 0.11 | 0.00 |
| J2145−0750 | 13.56 | 0.45 | 0.06 | 0.39 | 0.09 | 0.12 | 0.00 | 0.11 | 0.00 |
| J1730−2304 | 13.88 | 0.40 | 0.04 | 0.36 | 0.08 | 0.13 | 0.00 | 0.12 | 0.00 |
| J1022+1001 | 17.78 | 0.45 | 0.00 | 0.34 | 0.01 | 0.14 | 0.00 | 0.10 | 0.00 |
| J0636−3044 | 19.40 | 0.45 | 0.06 | 0.35 | 0.06 | 0.11 | 0.00 | 0.13 | 0.00 |

**One sentence:** no — the headline moves by 0.001 at 45 years (0.134 → 0.132) and by 0.007 at 15 years (0.038 → 0.044), both under 0.02; patterns widen the spread of shares, and individual pulsars move by up to 0.18 (J0030+0451: 0.66 → 0.48) with losses and gains cancelling over the array.

## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| J1 | Common count at 45 yr: median 3–4. Fraction right 0.03–0.05 | Median 5 (mean 4.7). 0.051 [0.046, 0.056] | **Count wrong (one higher). Fraction at the top edge: holds within its interval** |
| J2 | At 15 yr fewer than half of skies have a detectable binary | 71% have at least one (11% at threshold 5) | **Wrong** at threshold 3; holds at 5 |
| J3 | Posterior test, twelve known, 45 yr: about half the gate's count, nearly all from the five pulsars with σ_d below 6 pc. At 20 and 15 yr: none | 2.5 against 3.7 (0.68 of the gate); 84% from the five. 20 and 15 yr: 1.06 and 1.03 per sky, J0437−4715 almost alone | **First part: fewer, but two-thirds not half; make-up holds. Second part wrong as written**: J0437−4715 is certified (by its prior at p = 0.1; by the data at p = 0.01 in 65–78% of skies). Excluding it: 0.12 and 0.075 per sky |
| J4 | Patterns change the fraction right by less than 0.02 at twelve known, and widen the spread of shares | −0.001 (45 yr), +0.007 (15 yr); 10th–90th percentile of share 0.058–0.42 → 0.002–0.50 | **Holds** |

## Time

Total 36 minutes (14:48–15:24). Flagged-par items 5 min. Code and one-sky tests 8 min. Runs 29 min wall on the GPU, three workers: 45 yr 8 min, 15 yr 5 min, 20 yr 5 min (200 skies each), Part 3 3–4 min each (100 skies), plus 53 s loading per run. Tables 1 min.

## Limits

- 100 ns white noise for all, no red noise: the best case, as asked.
- The count's `detect` uses equal polarisations and one polarisation-angle draw per sky; Part 3's draws are separate.
- In Part 3 the choice of the twelve known binaries does not use the patterns.
- The posterior probability assumes the unmodelled power per bin is Gaussian with the true level; the level is known to the fit, not estimated.
- Part 3: 100 skies; a 0.02 shift would be 2 intervals wide, so the "no" is firm, the +0.007 at 15 yr is not significant by much (intervals 0.035–0.040 against 0.040–0.048).

## Files

Code: `job59_common.py` (fit with posterior probability, common count, pattern wrapper), `job59_run.py`, `job59_analysis.py`, `job59_flag.py`. Logs: `job59_logs/`. Data: `job59_data/parts_{std,pat}_*/`, `job59_data/job59.json`. CSVs in `PAPER_figures/`: `ipta_array.csv` (two new columns), `job59_flagged_pars.csv`, `job59_P1_detectable.csv`, `job59_P1_running_tally.csv`, `job59_P2_certified.csv`, `job59_P2_who.csv`, `job59_P3_patterns.csv`, `job59_P3_ten_tightest.csv`. No file of Jobs 43–58 was changed except `ipta_array.csv`.
