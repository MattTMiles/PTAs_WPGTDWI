# Job 61 — the paper run: every sky-based number from one configuration, and the Fisher curve across array sizes

Written 2026-11-26. Repository `HSYMT`, branch `MM_playground`, HEAD `31d823b`; all files staged, nothing committed. Everything for the paper is in `PAPER_figures/paper/` (list: `PAPER_figures/paper/README.md`). Every CSV carries HEAD in its first line.

**Configuration (sky parts):** standard holodeck skies (Job 57), upper-limit cut applied, faint background fixed; skies 100–299. The 135 pulsars of `ipta_array.csv`: real positions, published σ_d, true distance drawn from the prior. 100 ns per 14 days, white, for every pulsar. Antenna patterns on, one inclination and polarisation draw per binary per sky, used by the fit, the choice of known binaries and the detectable count. Known sets ranked by the array signal-to-noise ratio with the background common to all pulsars. "Right" = tallest posterior peak within 0.25 pc of the truth. "Certified at p" = posterior probability within 0.25 pc of the tallest peak at least 1 − p. Reference: 45 years, timing ×1, time delay on. Intervals are 95%, from resampling skies.

## Five lines

1. **Headline, 45 years.** Detectable set known (median 5 binaries per sky, 10th–90th percentile 2–7): **6.4% of pulsars right [5.7%, 7.1%]**, 8.6 of 135. Twelve loudest known: **16.0% [15.1%, 16.8%]**, 21.5 of 135. Every candidate known: 82.3%. Prior alone: 1.2%.
2. **Certified.** Detectable set: 1.72 pulsars per sky at p = 0.1 (0.98 at p = 0.01); J0437−4715 is 0.95 of the 1.72. Twelve known: 3.45 per sky (1.69 at p = 0.01).
3. **Shorter spans, detectable set:** 30 yr 3.2% right, 20 yr 2.0%, 15 yr 1.7%. Twelve known: 10.2%, 6.7%, 4.9%.
4. **The mechanism holds in this configuration.** Median share of its bins held by a known pulsar term: 0.23 (detectable set), 0.14 (twelve). Phase error follows the exact relation (largest deviation 0.009). The per-bin model reproduces the sky result within 0.013 for "right" and 0.022 for "certified".
5. **Fisher, array size.** The knee is proportional to the number of pulsars: 109, 211, 429, 867, 1,733 binaries at 30, 58, 116, 232, 464 pulsars; knee = 3.46 · N_psr^1.013. The paper's own array at 45 years: knee 1,850 binaries.

## What the code cannot do exactly as the configuration says

- **Antenna patterns in the detectable count and the choice of known binaries.** The candidate's own signal carries the patterns and the inclination, from the same draw as the fit (`job61_common.py:26-35`). The noise it is compared with (other binaries' Earth terms and pulsar terms) is the array-mean level from the machine's smooth fields, which have no patterns, with the Hellings–Downs correlation between pulsars — as Job 59 Part 1.
- **The pool of candidates is chosen by the machine before patterns** (about 730 per sky at 45 yr, 390 at 15 yr). "Every candidate" means that pool.
- **True distance:** drawn from the prior clipped at ±2.9σ_d; the fit's prior range is ±3σ_d; the truth is moved to the nearest point of the fit grid (at most 0.025 pc), as Jobs 58a and 59.
- **Ranking inputs for 45, 20 and 15 years are Job 58b's files** (same skies, same array, same noise; they hold no patterns). 30 years and all robustness runs were computed here by the same hook.
- **Empty known set** (no binary at 3 or above on that sky): the prior decides; "right" and the probability are computed from the prior.
- **Part 8:** the 116-pulsar arm gives a knee of 428.8, not 416. See Part 8.

## Where the prompt and the code disagree

- **L1, L2 were written for the Job 59 ranking.** Ranking the binaries with the patterns and inclination in (the configuration asked for here) picks binaries that are loud in this array. On average 8.2 of the twelve are the same as before. The chosen ones hold more of their bins (median share 0.14, not 0.09), and twelve known gives 0.160, not 0.132.
- **The certification test is slightly over-confident when one or two binaries are known.** At 15 years, one binary known: 194 certified at p = 0.1, 11 wrong (5.7%), claimed 1.8%. All are J0437−4715 with the truth about 2σ_d from the centre and the peak moved one or two grid steps the other way. With twelve or more known the fraction right matches the claim. Fraction right among certified is still at least 0.94 in every row (Part 1). Likely cause: a bin dominated by one unknown binary is not Gaussian noise; not proven here.
- **"Fraction of information surviving at the knee"** is 0.5 by the Job 48 definition of the knee. Given instead: the surviving fraction at the peak of the curve (Part 8).
- **Part 8 check values 416 and 393** are Job 48's, from 20 skies. Job 48b's 200-sky value is 428.8; this code reproduces that to four figures with the same draws.
- **Part 8 right panel:** information against binaries per pulsar does not collapse (information at a given number per pulsar grows with the array). The collapse is in the surviving fraction; a second figure shows it.
- **Part 5 "the heavy-binary case" and the population variants exist only for 40 skies** (Job 57 realisations), as asked.

## Part 1 — headline table

`job61_run.py`, `job61_analysis.py` (Part 1). 200 skies, 27,000 pulsars per row. CSV: `paper/table1_headline.csv`.

| Span | Timing | Known | Known per sky, median (10th–90th) | Fraction right [95%] | of 135 | Certified per sky, p = 0.1 | right among them | Certified per sky, p = 0.01 | right among them |
|---|---|---|---|---|---|---|---|---|---|
| 45 yr | ×1 | detectable set (SNR ≥ 3) | 5 (2–7) | 0.064 [0.057, 0.071] | 8.6 | 1.72 | 0.965 | 0.98 | 0.995 |
| 45 yr | ×1 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.024 [0.022, 0.027] | 3.3 | 1.03 | 0.976 | 0.54 | 0.991 |
| 45 yr | ×1 | 1 loudest | 1 (1–1) | 0.017 [0.016, 0.018] | 2.2 | 0.94 | 0.974 | 0.49 | 0.990 |
| 45 yr | ×1 | 3 loudest | 3 (3–3) | 0.035 [0.033, 0.037] | 4.7 | 1.17 | 0.991 | 0.75 | 1.000 |
| 45 yr | ×1 | 7 loudest | 7 (7–7) | 0.087 [0.081, 0.093] | 11.7 | 1.91 | 0.976 | 1.12 | 1.000 |
| 45 yr | ×1 | 12 loudest | 12 (12–12) | 0.160 [0.151, 0.168] | 21.5 | 3.45 | 0.974 | 1.69 | 1.000 |
| 45 yr | ×1 | 30 loudest | 30 (30–30) | 0.349 [0.336, 0.362] | 47.1 | 13.63 | 0.975 | 5.62 | 1.000 |
| 45 yr | ×1 | 100 loudest | 100 (100–100) | 0.631 [0.617, 0.646] | 85.2 | 46.91 | 0.980 | 25.41 | 0.997 |
| 45 yr | ×1 | every candidate | 730 (698–759) | 0.823 [0.813, 0.833] | 111.1 | 84.60 | 0.987 | 60.02 | 0.999 |
| 45 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 45 yr | ×10 | detectable set (SNR ≥ 3) | 5 (2–7) | 0.085 [0.076, 0.095] | 11.5 | 2.42 | 0.975 | 1.50 | 0.997 |
| 45 yr | ×10 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.027 [0.024, 0.031] | 3.7 | 1.15 | 0.969 | 0.58 | 0.991 |
| 45 yr | ×10 | 1 loudest | 1 (1–1) | 0.016 [0.015, 0.017] | 2.2 | 0.95 | 0.968 | 0.53 | 0.991 |
| 45 yr | ×10 | 3 loudest | 3 (3–3) | 0.041 [0.039, 0.044] | 5.6 | 1.33 | 0.985 | 0.93 | 1.000 |
| 45 yr | ×10 | 7 loudest | 7 (7–7) | 0.121 [0.114, 0.128] | 16.3 | 2.98 | 0.978 | 1.74 | 0.994 |
| 45 yr | ×10 | 12 loudest | 12 (12–12) | 0.221 [0.209, 0.233] | 29.8 | 7.03 | 0.967 | 3.45 | 0.997 |
| 45 yr | ×10 | 30 loudest | 30 (30–30) | 0.454 [0.437, 0.471] | 61.3 | 25.79 | 0.972 | 13.03 | 0.998 |
| 45 yr | ×10 | 100 loudest | 100 (100–100) | 0.722 [0.708, 0.736] | 97.4 | 66.11 | 0.983 | 43.06 | 0.999 |
| 45 yr | ×10 | every candidate | 730 (698–759) | 0.876 [0.867, 0.884] | 118.2 | 99.36 | 0.991 | 78.56 | 0.999 |
| 45 yr | perfect | detectable set (SNR ≥ 3) | 5 (2–7) | 0.086 [0.077, 0.095] | 11.6 | 2.48 | 0.966 | 1.53 | 0.997 |
| 45 yr | perfect | detectable set at SNR ≥ 5 | 1 (0–3) | 0.027 [0.024, 0.030] | 3.7 | 1.16 | 0.970 | 0.58 | 0.991 |
| 45 yr | perfect | 1 loudest | 1 (1–1) | 0.017 [0.016, 0.018] | 2.3 | 0.95 | 0.968 | 0.53 | 0.991 |
| 45 yr | perfect | 3 loudest | 3 (3–3) | 0.042 [0.039, 0.044] | 5.6 | 1.33 | 0.985 | 0.92 | 1.000 |
| 45 yr | perfect | 7 loudest | 7 (7–7) | 0.123 [0.115, 0.130] | 16.6 | 2.97 | 0.978 | 1.77 | 0.994 |
| 45 yr | perfect | 12 loudest | 12 (12–12) | 0.223 [0.211, 0.235] | 30.1 | 7.19 | 0.967 | 3.56 | 0.999 |
| 45 yr | perfect | 30 loudest | 30 (30–30) | 0.457 [0.440, 0.473] | 61.6 | 26.11 | 0.973 | 13.31 | 0.998 |
| 45 yr | perfect | 100 loudest | 100 (100–100) | 0.724 [0.710, 0.739] | 97.8 | 66.45 | 0.983 | 43.31 | 0.999 |
| 45 yr | perfect | every candidate | 730 (698–759) | 0.876 [0.867, 0.885] | 118.3 | 99.55 | 0.991 | 78.81 | 0.999 |
| 30 yr | ×1 | detectable set (SNR ≥ 3) | 3 (1–5) | 0.032 [0.029, 0.035] | 4.3 | 1.09 | 0.972 | 0.65 | 0.992 |
| 30 yr | ×1 | detectable set at SNR ≥ 5 | 1 (0–2) | 0.018 [0.016, 0.020] | 2.4 | 0.96 | 0.990 | 0.31 | 1.000 |
| 30 yr | ×1 | 1 loudest | 1 (1–1) | 0.017 [0.015, 0.018] | 2.2 | 0.92 | 0.978 | 0.47 | 1.000 |
| 30 yr | ×1 | 3 loudest | 3 (3–3) | 0.028 [0.026, 0.030] | 3.8 | 1.03 | 0.976 | 0.69 | 0.993 |
| 30 yr | ×1 | 7 loudest | 7 (7–7) | 0.063 [0.059, 0.066] | 8.4 | 1.35 | 0.985 | 0.86 | 0.994 |
| 30 yr | ×1 | 12 loudest | 12 (12–12) | 0.102 [0.096, 0.108] | 13.7 | 1.89 | 0.981 | 1.06 | 0.991 |
| 30 yr | ×1 | 30 loudest | 30 (30–30) | 0.208 [0.198, 0.218] | 28.0 | 4.54 | 0.967 | 1.93 | 0.995 |
| 30 yr | ×1 | 100 loudest | 100 (100–100) | 0.378 [0.365, 0.391] | 51.0 | 14.35 | 0.972 | 5.52 | 0.999 |
| 30 yr | ×1 | every candidate | 559 (532–582) | 0.521 [0.507, 0.535] | 70.3 | 29.45 | 0.977 | 13.16 | 0.998 |
| 30 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 20 yr | ×1 | detectable set (SNR ≥ 3) | 2 (0–3) | 0.020 [0.019, 0.022] | 2.7 | 0.97 | 0.985 | 0.46 | 0.989 |
| 20 yr | ×1 | detectable set at SNR ≥ 5 | 0 (0–1) | 0.015 [0.014, 0.016] | 2.0 | 0.99 | 0.975 | 0.20 | 0.974 |
| 20 yr | ×1 | 1 loudest | 1 (1–1) | 0.016 [0.015, 0.017] | 2.1 | 0.96 | 0.974 | 0.45 | 0.989 |
| 20 yr | ×1 | 3 loudest | 3 (3–3) | 0.024 [0.022, 0.026] | 3.2 | 0.95 | 0.989 | 0.59 | 1.000 |
| 20 yr | ×1 | 7 loudest | 7 (7–7) | 0.043 [0.040, 0.046] | 5.8 | 1.12 | 0.991 | 0.69 | 1.000 |
| 20 yr | ×1 | 12 loudest | 12 (12–12) | 0.067 [0.063, 0.071] | 9.0 | 1.29 | 0.992 | 0.81 | 1.000 |
| 20 yr | ×1 | 30 loudest | 30 (30–30) | 0.119 [0.113, 0.125] | 16.0 | 1.97 | 0.980 | 1.01 | 1.000 |
| 20 yr | ×1 | 100 loudest | 100 (100–100) | 0.207 [0.198, 0.216] | 28.0 | 4.16 | 0.966 | 1.64 | 1.000 |
| 20 yr | ×1 | every candidate | 442 (425–462) | 0.287 [0.277, 0.297] | 38.7 | 7.74 | 0.967 | 2.71 | 0.998 |
| 20 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 15 yr | ×1 | detectable set (SNR ≥ 3) | 1 (0–2) | 0.017 [0.015, 0.018] | 2.2 | 0.98 | 0.954 | 0.34 | 0.985 |
| 15 yr | ×1 | detectable set at SNR ≥ 5 | 0 (0–1) | 0.014 [0.013, 0.015] | 1.8 | 0.99 | 0.965 | 0.10 | 1.000 |
| 15 yr | ×1 | 1 loudest | 1 (1–1) | 0.014 [0.013, 0.015] | 1.9 | 0.97 | 0.943 | 0.41 | 0.988 |
| 15 yr | ×1 | 3 loudest | 3 (3–3) | 0.022 [0.020, 0.024] | 2.9 | 0.96 | 0.964 | 0.47 | 0.989 |
| 15 yr | ×1 | 7 loudest | 7 (7–7) | 0.036 [0.034, 0.039] | 4.9 | 1.04 | 0.986 | 0.56 | 0.991 |
| 15 yr | ×1 | 12 loudest | 12 (12–12) | 0.049 [0.046, 0.052] | 6.6 | 1.15 | 0.983 | 0.68 | 0.993 |
| 15 yr | ×1 | 30 loudest | 30 (30–30) | 0.077 [0.073, 0.082] | 10.4 | 1.31 | 0.985 | 0.81 | 1.000 |
| 15 yr | ×1 | 100 loudest | 100 (100–100) | 0.124 [0.118, 0.130] | 16.7 | 1.96 | 0.964 | 0.97 | 0.995 |
| 15 yr | ×1 | every candidate | 388 (374–402) | 0.159 [0.152, 0.167] | 21.5 | 2.69 | 0.965 | 1.18 | 1.000 |
| 15 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 45 yr | ×1 | detectable set (SNR ≥ 3), unknown Earth terms removed | 5 (2–7) | 0.094 [0.084, 0.106] | 12.7 | 2.67 | 0.978 | 1.45 | 0.993 |
| 45 yr | ×1 | 12 loudest, unknown Earth terms removed | 12 (12–12) | 0.275 [0.262, 0.289] | 37.2 | 8.80 | 0.970 | 4.01 | 0.996 |

- Detectable per sky, median (10th–90th pct; mean; fraction of skies with none): 45 yr 5 (2–7; 4.59; 0.005). 30 yr 3 (1–5; 2.71; 0.075). 20 yr 2 (0–3; 1.62; 0.175). 15 yr 1 (0–2; 1.14; 0.285).
- At threshold 5: 45 yr median 1 (mean 1.38; none in 0.235 of skies). 30 yr 1 (0.79; 0.43). 20 yr 0 (0.42; 0.645). 15 yr 0 (0.23; 0.795).
- "Prior alone" certifies one pulsar per sky at p = 0.1: J0437−4715 (probability outside ±0.25 pc: 0.020).
- Right among certified: lowest value at p = 0.1 is 0.943 (15 yr, one binary known); at p = 0.01 it is 0.974 (20 yr, threshold-5 set, 39 cases).
- Removing unknown Earth terms perfectly: detectable set 0.064 → 0.094; twelve known 0.160 → 0.275.

## Part 2 — by pulsar

All 135 in `paper/table2_by_pulsar.csv` (also p = 0.01 at 15 yr). Twenty tightest priors below. K = 6σ_d ÷ (tooth spacing of a 10 nHz binary at 90°, 0.97 pc). Fractions are over the 200 skies.

| Pulsar | σ_d [pc] | K at 10 nHz, 90° | Prior alone: right | 45 yr detectable: right | cert. p = 0.1 | p = 0.01 | 45 yr N = 12: right | cert. p = 0.1 | p = 0.01 | 15 yr detectable: right | cert. p = 0.1 | 15 yr N = 12: right | cert. p = 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| J0437-4715 | 0.11 | 0.7 | 0.9806 | 0.990 | 0.955 | 0.770 | 0.995 | 0.965 | 0.905 | 0.955 | 0.975 | 0.980 | 0.955 |
| J2222-0137 | 0.97 | 6.0 | 0.2041 | 0.665 | 0.320 | 0.130 | 0.825 | 0.525 | 0.330 | 0.350 | 0.010 | 0.585 | 0.130 |
| J1909-3744 | 3.00 | 18.5 | 0.0667 | 0.445 | 0.115 | 0.015 | 0.705 | 0.320 | 0.080 | 0.140 | 0.000 | 0.355 | 0.030 |
| J1744-1134 | 3.68 | 22.7 | 0.0544 | 0.390 | 0.075 | 0.015 | 0.645 | 0.290 | 0.085 | 0.140 | 0.000 | 0.270 | 0.010 |
| J0030+0451 | 5.41 | 33.4 | 0.0370 | 0.340 | 0.065 | 0.025 | 0.585 | 0.200 | 0.090 | 0.085 | 0.000 | 0.235 | 0.010 |
| J1713+0747 | 12.91 | 79.7 | 0.0155 | 0.210 | 0.025 | 0.000 | 0.450 | 0.075 | 0.020 | 0.045 | 0.000 | 0.180 | 0.000 |
| J2145-0750 | 13.56 | 83.7 | 0.0148 | 0.225 | 0.025 | 0.010 | 0.480 | 0.100 | 0.025 | 0.030 | 0.000 | 0.145 | 0.005 |
| J1730-2304 | 13.88 | 85.7 | 0.0144 | 0.245 | 0.025 | 0.000 | 0.490 | 0.090 | 0.020 | 0.015 | 0.000 | 0.155 | 0.000 |
| J1022+1001 | 17.78 | 109.8 | 0.0113 | 0.090 | 0.005 | 0.000 | 0.315 | 0.030 | 0.005 | 0.015 | 0.000 | 0.115 | 0.000 |
| J0636-3044 | 19.40 | 119.8 | 0.0103 | 0.120 | 0.005 | 0.000 | 0.350 | 0.055 | 0.010 | 0.010 | 0.000 | 0.130 | 0.000 |
| J2124-3358 | 19.74 | 121.9 | 0.0101 | 0.175 | 0.030 | 0.005 | 0.400 | 0.090 | 0.010 | 0.020 | 0.000 | 0.135 | 0.000 |
| J0711-6830 | 21.24 | 131.2 | 0.0094 | 0.215 | 0.010 | 0.000 | 0.420 | 0.095 | 0.030 | 0.010 | 0.000 | 0.100 | 0.005 |
| J1518+4904 | 21.51 | 132.8 | 0.0093 | 0.120 | 0.000 | 0.000 | 0.320 | 0.035 | 0.005 | 0.015 | 0.000 | 0.110 | 0.000 |
| J1630+3734 | 25.88 | 159.8 | 0.0077 | 0.190 | 0.000 | 0.000 | 0.405 | 0.050 | 0.005 | 0.005 | 0.000 | 0.140 | 0.000 |
| J1012+5307 | 30.82 | 190.3 | 0.0065 | 0.065 | 0.000 | 0.000 | 0.240 | 0.015 | 0.000 | 0.005 | 0.000 | 0.075 | 0.000 |
| J1231-1411 | 38.19 | 235.8 | 0.0052 | 0.085 | 0.000 | 0.000 | 0.280 | 0.010 | 0.000 | 0.005 | 0.000 | 0.105 | 0.000 |
| J1600-3053 | 38.61 | 238.4 | 0.0052 | 0.095 | 0.010 | 0.005 | 0.295 | 0.025 | 0.015 | 0.025 | 0.000 | 0.110 | 0.000 |
| J1024-0719 | 39.27 | 242.5 | 0.0051 | 0.060 | 0.005 | 0.000 | 0.240 | 0.010 | 0.000 | 0.005 | 0.000 | 0.065 | 0.000 |
| J1737-0811 | 41.10 | 253.8 | 0.0049 | 0.150 | 0.020 | 0.005 | 0.330 | 0.065 | 0.010 | 0.025 | 0.000 | 0.055 | 0.000 |
| J0605+3757 | 42.96 | 265.3 | 0.0047 | 0.065 | 0.000 | 0.000 | 0.230 | 0.015 | 0.000 | 0.010 | 0.000 | 0.080 | 0.000 |

- Detectable set, 45 yr, p = 0.1: 1.71 certified per sky; the five pulsars with σ_d below 6 pc hold 1.53 (89%); J0437−4715 holds 0.95 (56%). At p = 0.01: 0.98 per sky, J0437−4715 0.77 (79%).
- Twelve known, 45 yr, p = 0.1: 3.45 per sky; the five hold 2.30 (67%); J0437−4715 0.96 (28%). At p = 0.01: 1.68; the five hold 1.49 (88%).

## Part 3 — running tally of 135

CSV: `paper/table3_running_tally.csv`.

| Known | Step | What is added | Right, of 135 | Fraction [95%] |
|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 1 | known binaries and timing noise only | 56.5 | 0.418 [0.374, 0.462] |
| detectable set (SNR ≥ 3) | 2 | add the faint background | 32.4 | 0.240 [0.211, 0.271] |
| detectable set (SNR ≥ 3) | 3 | add every other binary | 10.7 | 0.079 [0.069, 0.089] |
| detectable set (SNR ≥ 3) | 4 | add the pulsar term's time delay (the reference) | 8.6 | 0.064 [0.057, 0.071] |
| detectable set (SNR ≥ 3) | 5 | timing ×10 | 11.5 | 0.085 [0.076, 0.095] |
| detectable set (SNR ≥ 3) | 6 | perfect timing | 11.6 | 0.086 [0.077, 0.095] |
| detectable set (SNR ≥ 3) | 7 | 30-year span (timing ×1) | 4.3 | 0.032 [0.029, 0.035] |
| detectable set (SNR ≥ 3) | 7 | 20-year span (timing ×1) | 2.7 | 0.020 [0.019, 0.022] |
| detectable set (SNR ≥ 3) | 7 | 15-year span (timing ×1) | 2.2 | 0.017 [0.015, 0.018] |
| detectable set (SNR ≥ 3) | 2 swapped | binaries first: add every other binary (no faint background) | 11.2 | 0.083 [0.073, 0.093] |
| 12 loudest | 1 | known binaries and timing noise only | 131.2 | 0.972 [0.964, 0.979] |
| 12 loudest | 2 | add the faint background | 99.6 | 0.737 [0.718, 0.757] |
| 12 loudest | 3 | add every other binary | 28.5 | 0.211 [0.198, 0.224] |
| 12 loudest | 4 | add the pulsar term's time delay (the reference) | 21.5 | 0.160 [0.151, 0.168] |
| 12 loudest | 5 | timing ×10 | 29.8 | 0.221 [0.209, 0.233] |
| 12 loudest | 6 | perfect timing | 30.1 | 0.223 [0.211, 0.235] |
| 12 loudest | 7 | 30-year span (timing ×1) | 13.7 | 0.102 [0.096, 0.108] |
| 12 loudest | 7 | 20-year span (timing ×1) | 9.0 | 0.067 [0.063, 0.071] |
| 12 loudest | 7 | 15-year span (timing ×1) | 6.6 | 0.049 [0.046, 0.052] |
| 12 loudest | 2 swapped | binaries first: add every other binary (no faint background) | 29.9 | 0.221 [0.208, 0.235] |

- As before, the other binaries do the damage, not the faint background: detectable set 56.5 → 11.2 with the binaries first, then 10.7 with the background added; twelve known 131.2 → 29.9 → 28.5.
- Step 1 for the detectable set is 56.5, not 135: five known binaries leave many pulsars without a fine enough tooth.

## Part 4 — the mechanism, in this configuration

### 4.1 Share of its bins held by a known binary

Share = its own power in its bins ÷ (its own power + the unmodelled power of the reference fit in the same bins), weighted by its leakage profile (`job61_common.py`, `Joint61.psr`, diagnostics block). "As an Earth term": the same ratio for its Earth term. CSV: `paper/table4_shares.csv`.

| Span | Known | As | Share 10th / median / 90th pct | Fraction above 0.1 | above 0.5 |
|---|---|---|---|---|---|
| 15 yr | detectable set (SNR ≥ 3) | pulsar term | 0.003 / 0.166 / 0.569 | 0.59 | 0.15 |
| 15 yr | detectable set (SNR ≥ 3) | Earth term | 0.020 / 0.336 / 0.648 | 0.78 | 0.27 |
| 15 yr | 12 loudest | pulsar term | 0.001 / 0.041 / 0.239 | 0.28 | 0.02 |
| 15 yr | 12 loudest | Earth term | 0.003 / 0.067 / 0.308 | 0.38 | 0.04 |
| 20 yr | detectable set (SNR ≥ 3) | pulsar term | 0.003 / 0.182 / 0.604 | 0.60 | 0.18 |
| 20 yr | detectable set (SNR ≥ 3) | Earth term | 0.022 / 0.352 / 0.681 | 0.78 | 0.30 |
| 20 yr | 12 loudest | pulsar term | 0.001 / 0.060 / 0.311 | 0.37 | 0.04 |
| 20 yr | 12 loudest | Earth term | 0.004 / 0.096 / 0.387 | 0.49 | 0.06 |
| 30 yr | detectable set (SNR ≥ 3) | pulsar term | 0.005 / 0.209 / 0.644 | 0.63 | 0.22 |
| 30 yr | detectable set (SNR ≥ 3) | Earth term | 0.026 / 0.371 / 0.720 | 0.80 | 0.33 |
| 30 yr | 12 loudest | pulsar term | 0.002 / 0.092 / 0.413 | 0.48 | 0.06 |
| 30 yr | 12 loudest | Earth term | 0.007 / 0.146 / 0.496 | 0.60 | 0.10 |
| 45 yr | detectable set (SNR ≥ 3) | pulsar term | 0.006 / 0.232 / 0.675 | 0.66 | 0.23 |
| 45 yr | detectable set (SNR ≥ 3) | Earth term | 0.026 / 0.378 / 0.747 | 0.80 | 0.35 |
| 45 yr | 12 loudest | pulsar term | 0.003 / 0.138 / 0.521 | 0.57 | 0.11 |
| 45 yr | 12 loudest | Earth term | 0.011 / 0.213 / 0.603 | 0.69 | 0.16 |

### 4.2 Phase error against share

45 yr, eight equal-count bins. Exact relation: ⟨cos δφ⟩ = (√(πk)/2) e^(−k/2) [I₀(k/2) + I₁(k/2)], k = share ÷ (1 − share). CSV: `paper/fig1_phase_error_vs_share.csv`.

| Known | Share bin | Pairs | Measured ⟨cos δφ⟩ ± s.e. | Exact | Deviation [s.e.] |
|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 0.0000–0.0094 | 15492 | 0.041 ± 0.006 | 0.041 | +0.1 |
| detectable set (SNR ≥ 3) | 0.0094–0.0473 | 15491 | 0.148 ± 0.006 | 0.139 | +1.6 |
| detectable set (SNR ≥ 3) | 0.0473–0.1231 | 15491 | 0.261 ± 0.005 | 0.257 | +0.7 |
| detectable set (SNR ≥ 3) | 0.1231–0.2319 | 15491 | 0.392 ± 0.005 | 0.386 | +1.0 |
| detectable set (SNR ≥ 3) | 0.2319–0.3555 | 15491 | 0.520 ± 0.005 | 0.516 | +0.8 |
| detectable set (SNR ≥ 3) | 0.3555–0.4804 | 15491 | 0.636 ± 0.004 | 0.636 | -0.0 |
| detectable set (SNR ≥ 3) | 0.4804–0.6379 | 15491 | 0.762 ± 0.003 | 0.757 | +1.9 |
| detectable set (SNR ≥ 3) | 0.6379–0.9682 | 15492 | 0.897 ± 0.002 | 0.898 | -0.4 |
| 12 loudest | 0.0000–0.0058 | 40500 | 0.029 ± 0.004 | 0.032 | -0.7 |
| 12 loudest | 0.0058–0.0286 | 40500 | 0.111 ± 0.003 | 0.108 | +0.8 |
| 12 loudest | 0.0286–0.0736 | 40500 | 0.200 ± 0.003 | 0.197 | +0.8 |
| 12 loudest | 0.0736–0.1383 | 40500 | 0.286 ± 0.003 | 0.293 | -2.1 |
| 12 loudest | 0.1383–0.2192 | 40500 | 0.390 ± 0.003 | 0.390 | +0.2 |
| 12 loudest | 0.2192–0.3215 | 40500 | 0.494 ± 0.003 | 0.491 | +1.2 |
| 12 loudest | 0.3215–0.4753 | 40500 | 0.613 ± 0.003 | 0.612 | +0.8 |
| 12 loudest | 0.4753–0.9695 | 40500 | 0.818 ± 0.002 | 0.815 | +2.2 |

- Detectable set: within 2 standard errors in 8 of 8 bins. Twelve known: 6 of 8; the two misses are 0.007 and 0.004 in ⟨cos δφ⟩, visible only because each bin holds 40,500 pairs.

### 4.3 Per-bin model fed these shares

Model: each known pulsar term is a unit phasor plus complex Gaussian noise of variance (1 − share) ÷ share; the fit's grid, prior and both tests. 4,000 pulsar cases per known set, the same pulsars in both columns. CSV: `paper/table4_per_bin_model.csv`.

| Known | Prior width | Right: sky | model | difference | Certified p = 0.1: sky | model | difference |
|---|---|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | real priors | 0.069 | 0.069 | -0.000 | 0.016 | 0.015 | -0.002 |
| detectable set (SNR ≥ 3) | 0.1 pc | 0.992 | 0.993 | +0.001 | 0.985 | 0.987 | +0.002 |
| detectable set (SNR ≥ 3) | 0.3 pc | 0.841 | 0.840 | -0.000 | 0.493 | 0.494 | +0.001 |
| detectable set (SNR ≥ 3) | 1 pc | 0.603 | 0.594 | -0.009 | 0.189 | 0.182 | -0.007 |
| detectable set (SNR ≥ 3) | 3 pc | 0.392 | 0.386 | -0.006 | 0.072 | 0.069 | -0.003 |
| detectable set (SNR ≥ 3) | 10 pc | 0.212 | 0.213 | +0.002 | 0.016 | 0.018 | +0.002 |
| detectable set (SNR ≥ 3) | 30 pc | 0.118 | 0.118 | +0.001 | 0.004 | 0.004 | +0.000 |
| detectable set (SNR ≥ 3) | 100 pc | 0.055 | 0.056 | +0.001 | 0.001 | 0.000 | -0.000 |
| detectable set (SNR ≥ 3) | 300 pc | 0.028 | 0.024 | -0.003 | 0.000 | 0.000 | +0.000 |
| 12 loudest | real priors | 0.159 | 0.163 | +0.004 | 0.027 | 0.030 | +0.004 |
| 12 loudest | 0.1 pc | 0.996 | 0.995 | -0.001 | 0.992 | 0.993 | +0.001 |
| 12 loudest | 0.3 pc | 0.917 | 0.911 | -0.006 | 0.726 | 0.716 | -0.010 |
| 12 loudest | 1 pc | 0.772 | 0.764 | -0.008 | 0.431 | 0.410 | -0.022 |
| 12 loudest | 3 pc | 0.611 | 0.612 | +0.001 | 0.215 | 0.213 | -0.002 |
| 12 loudest | 10 pc | 0.435 | 0.439 | +0.004 | 0.083 | 0.086 | +0.003 |
| 12 loudest | 30 pc | 0.280 | 0.293 | +0.013 | 0.030 | 0.031 | +0.001 |
| 12 loudest | 100 pc | 0.175 | 0.177 | +0.002 | 0.007 | 0.009 | +0.002 |
| 12 loudest | 300 pc | 0.103 | 0.099 | -0.005 | 0.002 | 0.003 | +0.001 |

- Largest difference: 0.013 (right), 0.022 (certified), both twelve known.

**Every pulsar given the same prior width** (200 skies; data for figure 5: `paper/fig5_vs_prior_width.csv`):

| Known | Prior width [pc] | Fraction right [95%] | Fraction certified, p = 0.1 [95%] | p = 0.01 [95%] | Prior alone: right |
|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 0.1 | 0.992 [0.991, 0.994] | 0.987 [0.985, 0.989] | 0.892 [0.881, 0.902] | 0.991 |
| detectable set (SNR ≥ 3) | 0.3 | 0.838 [0.827, 0.849] | 0.494 [0.463, 0.524] | 0.236 [0.209, 0.263] | 0.598 |
| detectable set (SNR ≥ 3) | 1 | 0.593 [0.572, 0.614] | 0.187 [0.164, 0.210] | 0.068 [0.055, 0.082] | 0.198 |
| detectable set (SNR ≥ 3) | 3 | 0.385 [0.363, 0.406] | 0.070 [0.056, 0.084] | 0.021 [0.015, 0.027] | 0.067 |
| detectable set (SNR ≥ 3) | 10 | 0.219 [0.202, 0.237] | 0.018 [0.013, 0.024] | 0.003 [0.002, 0.005] | 0.020 |
| detectable set (SNR ≥ 3) | 30 | 0.118 [0.105, 0.132] | 0.004 [0.002, 0.006] | 0.001 [0.000, 0.001] | 0.007 |
| detectable set (SNR ≥ 3) | 100 | 0.055 [0.047, 0.063] | 0.000 [0.000, 0.001] | 0.000 [0.000, 0.000] | 0.002 |
| detectable set (SNR ≥ 3) | 300 | 0.026 [0.022, 0.031] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.001 |
| 12 loudest | 0.1 | 0.996 [0.995, 0.997] | 0.990 [0.989, 0.992] | 0.929 [0.923, 0.935] | 0.991 |
| 12 loudest | 0.3 | 0.918 [0.912, 0.923] | 0.729 [0.711, 0.746] | 0.422 [0.396, 0.448] | 0.598 |
| 12 loudest | 1 | 0.781 [0.769, 0.792] | 0.428 [0.405, 0.450] | 0.185 [0.168, 0.204] | 0.198 |
| 12 loudest | 3 | 0.619 [0.604, 0.634] | 0.223 [0.204, 0.242] | 0.073 [0.063, 0.085] | 0.067 |
| 12 loudest | 10 | 0.437 [0.421, 0.453] | 0.086 [0.075, 0.097] | 0.021 [0.016, 0.026] | 0.020 |
| 12 loudest | 30 | 0.288 [0.275, 0.302] | 0.030 [0.024, 0.036] | 0.005 [0.003, 0.008] | 0.007 |
| 12 loudest | 100 | 0.173 [0.162, 0.184] | 0.007 [0.005, 0.009] | 0.001 [0.000, 0.001] | 0.002 |
| 12 loudest | 300 | 0.099 [0.091, 0.107] | 0.002 [0.001, 0.003] | 0.000 [0.000, 0.000] | 0.001 |

### 4.4 The time delay

CSV: `paper/table4_time_delay.csv`. Diagnostics at 45 yr; 10th / median / 90th percentile over (pulsar, known binary) pairs.

| Known | 45 yr right, delay off | delay on | 15 yr right, delay off | delay on | Power kept (10/50/90 pct) | Bins moved (10/50/90) | moved > 1 bin | Competes with: other pulsar terms | Earth terms | timing noise | faint background (in the two above) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 0.079 [0.069, 0.089] | 0.064 [0.057, 0.071] | 0.017 [0.016, 0.019] | 0.017 [0.015, 0.018] | 0.21 / 0.67 / 0.96 | 0.3 / 3.5 / 14.3 | 0.76 | 0.20 / 0.43 / 0.51 | 0.22 / 0.47 / 0.54 | 0.004 / 0.083 / 0.540 | 0.009 / 0.039 / 0.108 |
| 12 loudest | 0.211 [0.198, 0.224] | 0.160 [0.151, 0.168] | 0.053 [0.050, 0.057] | 0.049 [0.046, 0.052] | 0.29 / 0.77 / 0.98 | 0.1 / 2.0 / 11.0 | 0.64 | 0.24 / 0.45 / 0.50 | 0.25 / 0.47 / 0.52 | 0.002 / 0.071 / 0.491 | 0.013 / 0.049 / 0.138 |

- With the delay off the fraction right is higher: 0.079 against 0.064 (detectable set), 0.211 against 0.160 (twelve known). At 15 yr the difference is within the intervals.
- A known pulsar term keeps a median 0.67–0.77 of its power and moves a median 2–3.5 bins; 64–76% move more than one bin.
- It competes about equally with other binaries' pulsar terms (0.43–0.45) and Earth terms (0.47); timing noise is a median 0.07–0.08 of the unmodelled power, the faint background 0.04–0.05.

## Part 5 — robustness

Skies 100–139 unless the "Skies" column says otherwise. CSV: `paper/table5_robustness.csv`.

| Case | Span | Skies | Detectable per sky, median (mean) | Detectable set: fraction right [95%] | N = 12: fraction right [95%] | Certified per sky p = 0.1, detectable | N = 12 | Median share, N = 12 |
|---|---|---|---|---|---|---|---|---|
| this configuration (same 40 skies) | 45 yr | 40 | 5 (4.6) | 0.066 [0.052, 0.083] | 0.157 [0.138, 0.176] | 1.88 | 3.73 | 0.147 |
| this configuration (same 40 skies) | 15 yr | 40 | 1 (1.1) | 0.016 [0.014, 0.019] | 0.053 [0.046, 0.060] | 0.97 | 1.15 | 0.044 |
| strain × 0.7 | 45 yr | 40 | 3 (3.6) | 0.048 [0.039, 0.059] | 0.157 [0.140, 0.174] | 1.35 | 3.00 | 0.137 |
| strain × 0.7 | 15 yr | 40 | 1 (0.9) | 0.015 [0.013, 0.018] | 0.047 [0.040, 0.054] | 1.02 | 1.12 | 0.040 |
| strain × 1.4 | 45 yr | 40 | 5 (4.6) | 0.055 [0.045, 0.067] | 0.132 [0.117, 0.147] | 1.50 | 2.95 | 0.114 |
| strain × 1.4 | 15 yr | 40 | 1 (0.8) | 0.013 [0.011, 0.015] | 0.046 [0.041, 0.052] | 0.95 | 0.97 | 0.035 |
| no upper-limit cut | 45 yr | 40 | 4 (4.5) | 0.071 [0.056, 0.089] | 0.172 [0.153, 0.194] | 1.98 | 4.35 | 0.146 |
| no upper-limit cut | 15 yr | 40 | 1 (1.3) | 0.021 [0.017, 0.024] | 0.055 [0.048, 0.062] | 1.00 | 1.23 | 0.045 |
| heavy-binary case (Job 57) | 45 yr | 40 | 6 (5.8) | 0.131 [0.105, 0.161] | 0.259 [0.229, 0.291] | 3.88 | 9.75 | 0.174 |
| heavy-binary case (Job 57) | 15 yr | 40 | 2 (1.9) | 0.026 [0.020, 0.032] | 0.073 [0.061, 0.087] | 1.10 | 1.55 | 0.044 |
| array resampled to 60 pulsars | 45 yr | 40 | 2 (2.3) | 0.035 [0.025, 0.048] | 0.169 [0.145, 0.195] | 0.45 | 1.48 | 0.144 |
| array resampled to 60 pulsars | 15 yr | 40 | 0 (0.5) | 0.011 [0.007, 0.016] | 0.046 [0.036, 0.057] | 0.42 | 0.42 | 0.037 |
| array resampled to 240 pulsars | 45 yr | 40 | 5 (5.3) | 0.074 [0.059, 0.090] | 0.166 [0.148, 0.185] | 3.45 | 6.65 | 0.146 |
| array resampled to 240 pulsars | 15 yr | 40 | 1 (1.3) | 0.017 [0.014, 0.020] | 0.055 [0.048, 0.061] | 1.73 | 1.93 | 0.047 |
| array resampled to 480 pulsars | 45 yr | 40 | 7 (7.5) | 0.105 [0.087, 0.124] | 0.159 [0.142, 0.175] | 8.85 | 12.82 | 0.139 |
| array resampled to 480 pulsars | 15 yr | 40 | 2 (1.9) | 0.021 [0.018, 0.025] | 0.052 [0.047, 0.057] | 3.67 | 4.00 | 0.048 |
| antenna patterns off | 45 yr | 40 | 5 (4.8) | 0.053 [0.043, 0.064] | 0.130 [0.114, 0.146] | 1.12 | 2.50 | 0.168 |
| antenna patterns off | 15 yr | 40 | 1 (1.1) | 0.014 [0.012, 0.017] | 0.037 [0.033, 0.042] | 0.82 | 0.95 | 0.055 |
| 100-year span | 100 yr | 20 | 12 (11.7) | 0.392 [0.343, 0.443] | 0.413 [0.381, 0.446] | 20.55 | 19.35 | 0.310 |
| 200-year span | 200 yr | 10 | 22 (22.9) | 0.918 [0.870, 0.952] | 0.675 [0.628, 0.717] | 110.90 | 60.20 | 0.470 |

- **How far the two headline numbers move (45 yr).** Detectable set (0.066 on these 40 skies): 0.048–0.071 across strain × 0.7, × 1.4 and no upper-limit cut; 0.131 in the heavy-binary case; 0.035 / 0.074 / 0.105 for 60 / 240 / 480 pulsars, because the number detectable changes (median 2 / 5 / 7). Twelve known (0.157): 0.132–0.172 across the three population changes; 0.259 heavy; 0.159–0.169 across array sizes.
- **Antenna patterns off** (in the fit, the ranking and the count): detectable set 0.053, twelve known 0.130 — Job 59's numbers. Patterns on adds 0.013 and 0.027.
- **Array size does not change the fraction for a fixed twelve** (largest move 0.012) but certified pulsars per sky scale with the array: 1.5 / 3.7 / 6.7 / 12.8 at 60 / 135 / 240 / 480.
- **Long spans:** 100 years: detectable median 12, 0.39 right; 200 years: median 22, 0.92 right with the detectable set known.

## Part 6 — figure data

| Figure | Files in `PAPER_figures/paper/` | Content |
|---|---|---|
| 1. Phase error against share | `fig1_phase_error_vs_share.csv`, `fig1_exact_curve.csv`, `fig1_share_histogram.csv`, `.png` | Part 4.2 points, the exact curve, histogram of shares of known pulsar terms (detectable set and twelve) |
| 2. Earth term against pulsar term | `fig2_dotplot.json`, `.png` | Format of `dotplot_standard.json`; bins and sources to 100 nHz. Rule (fixed before looking): sky 100, the pulsar whose median share of a known pulsar term (twelve known) is closest to the array's median (0.136) → **J1603-7202** (0.136; σ_d 500 pc). The 6 detectable binaries and the other 6 of the twelve are flagged separately (`marked_as`). Nearest-bin shares of the twelve in this pulsar: Earth term median 0.30, pulsar term 0.13 |
| 3. The map | `fig3_map_overlay.json` | Nothing rerun. Shares of known pulsar terms (10th / median / 90th pct) per span and known set, and the 135 σ_d values |
| 4. Against number known | `fig4_vs_number_known.csv`, `.png` | Fraction right and certified per sky against number of binaries known, four spans, detectable range marked |
| 5. Against prior width | `fig5_vs_prior_width.csv`, `.png` | Fraction right and certified against the width given to every pulsar, with the prior-alone curve |

## Part 7 — what this supersedes

CSV: `paper/table7_supersedes.csv`. "Earlier value" as printed in the earlier report.

| Quantity | Earlier report | Earlier value | Job 61 | Note |
|---|---|---|---|---|
| Fraction right, twelve known, 45 yr | JOB57 (79 synthetic pulsars) | 0.120 | 0.160 | twelve now ranked by common-background SNR with patterns |
| same | JOB58b (real array, 100 ns, no patterns) | 0.132 | 0.160 |  |
| same, with antenna patterns in the fit only | JOB59 Part 3 (100 skies) | 0.132 | 0.160 |  |
| Fraction right, twelve known, 15 yr | JOB57 | 0.034 | 0.049 |  |
| same | JOB58b | 0.036 | 0.049 |  |
| Fraction right, twelve known, 20 yr | JOB58b | 0.048 | 0.067 |  |
| Fraction right, twelve known, 45 yr, timing ×10 | JOB57 | 0.151 | 0.221 |  |
| same | JOB58b | 0.176 | 0.221 |  |
| Fraction right, twelve known, Earth terms removed, 45 yr | JOB58b | 0.251 | 0.275 |  |
| Fraction right, twelve known, time delay off, 45 yr | JOB58b | 0.213 | 0.211 |  |
| Detectable binaries per sky, 45 yr (median) | JOB57 (independent background) | 10 | 5 | common background, patterns and inclination in the signal |
| same | JOB58b (independent background) | 11 | 5 |  |
| same | JOB59 Part 1 (common background, no inclination) | 5 (mean 4.66) | 5 (mean 4.59) |  |
| Detectable per sky, 20 yr / 15 yr (median) | JOB59 Part 1 | 1 / 1 | 2 / 1 |  |
| Skies with at least one detectable binary, 15 yr | JOB59 Part 1 | 0.71 | 0.72 |  |
| Fraction right, detectable set, 45 yr | JOB57 (strict set, median 10) | 0.100 | 0.064 |  |
| same | JOB58b (strict set) | 0.126 | 0.064 |  |
| same | JOB59 Part 1 (common count) | 0.051 | 0.064 |  |
| Fraction right, detectable set, 45 yr, timing ×10 | JOB59 Part 1 | 0.068 | 0.085 |  |
| Fraction right, detectable set, 20 yr / 15 yr | JOB59 Part 1 | 0.017 / 0.014 | 0.020 / 0.017 |  |
| Fraction right, every candidate known, 45 yr | JOB57 | 0.730 | 0.823 |  |
| same | JOB58b | 0.780 | 0.823 |  |
| Prior alone, fraction right | JOB59 | 0.012 | 0.012 |  |
| Certified per sky, twelve known, 45 yr | JOB57 (margin gate, 90% purity) | 1.5 | 3.45 (p = 0.1) | the margin gate is retired |
| same | JOB58b Part A (margin gate) | 3.6 | 3.45 (p = 0.1) |  |
| same, posterior test p = 0.1 / 0.01 | JOB59 Part 2 | 2.50 / 1.33 | 3.45 / 1.69 |  |
| Certified per sky, twelve known, timing ×10, p = 0.1 / 0.01 | JOB59 Part 2 | 4.63 / 2.15 | 7.03 / 3.45 |  |
| Certified per sky, detectable set, 45 yr, p = 0.1 / 0.01 | JOB59 Part 2 | 1.25 / 0.87 | 1.72 / 0.98 |  |
| Certified per sky, every candidate, 45 yr, p = 0.1 / 0.01 | JOB59 Part 2 | 77.3 / 53.5 | 84.6 / 60.0 |  |
| Certified per sky, twelve known, 20 yr / 15 yr, p = 0.1 | JOB59 Part 2 | 1.06 / 1.03 | 1.29 / 1.15 |  |
| Median share of its bins held by a known pulsar term, twelve known, 45 yr | JOB57 | 0.165 | 0.138 |  |
| same | JOB59 Part 3 (no patterns / patterns in the fit only) | 0.171 / 0.092 | 0.138 | known set now chosen with the patterns |
| Phase error follows the exact relation (bins of 8) | JOB57 | 8 of 8 | 6 of 8 (twelve known); 8 of 8 (detectable set) |  |
| Per-bin model against sky result, largest difference (right) | JOB57 | 0.011 | 0.013 (twelve known); 0.009 (detectable set) |  |
| Tally, twelve known: quiet → + background → + binaries → + delay → ×10 → 30 → 20 → 15 yr | JOB57 (of 80) | 78 → 68 → 16 → 10 → 12 → 5.5 → 3.4 → 2.7 | 131.2 → 99.6 → 28.5 → 21.5 → 29.8 → 13.7 → 9.0 → 6.6 (of 135) |  |
| Tally, detectable set: quiet → + background → + binaries → + delay → ×10 → perfect | JOB59 Part 1 (of 135) | 66.3 → 36.0 → 9.7 → 6.8 → 9.2 → 9.3 | 56.5 → 32.4 → 10.7 → 8.6 → 11.5 → 11.6 |  |
| Fraction right, twelve known, 45 yr, strain × 0.7 (40 skies) | JOB57 Part 5 / addendum | 0.121 | 0.157 |  |
| Fraction right, twelve known, 45 yr, strain × 1.4 (40 skies) | JOB57 Part 5 / addendum | 0.077 | 0.132 |  |
| Fraction right, twelve known, 45 yr, no upper-limit cut (40 skies) | JOB57 Part 5 / addendum | 0.130 | 0.172 |  |
| Fraction right, twelve known, 45 yr, heavy-binary case (40 skies) | JOB57 Part 5 / addendum | 0.216 | 0.259 |  |
| Fraction right, twelve known, 45 yr, array resampled to 60 | JOB58b Part C (100 ns) | 0.132 | 0.169 |  |
| Fraction right, twelve known, 45 yr, array resampled to 240 | JOB58b Part C (100 ns) | 0.130 | 0.166 |  |
| Fraction right, twelve known, 45 yr, array resampled to 480 | JOB58b Part C (100 ns) | 0.135 | 0.159 |  |
| Fraction right, twelve known, 100 yr | JOB57 Part 5 (79 synthetic pulsars) | 0.364 | 0.413 |  |
| Fraction right, twelve known, 200 yr | JOB57 Part 5 (79 synthetic pulsars) | 0.742 | 0.675 |  |

## Part 8 — the Fisher curve across array sizes

Code: `job61_fisher.py` (the method of `CW_transition/fisher_nested_fast.py`, rewritten for the CPU), `job61_fisher_fig.py`. Log: `job61_logs/fisher_fig.log`.

- **Set-up:** as the existing Fisher figures. Isotropic synthetic pulsars at 1 kpc (`build_array`, seed 777), 15 years weekly, 100 ns; binaries log-uniform in 3–20 nHz, equal strain; 200 skies per array size. Number of binaries up to 8.6 per pulsar.
- **Two estimators.** "Distances fixed": each binary's phase and log-amplitude unknown, other pulsars' distances held fixed (the existing figures). "Full": other pulsars' distances unknown too.
- **Numerical test** (`job61_fisher.py check`, 116 pulsars, sky 0): information with binaries at truth agrees with `fisher_nested_fast.py` to 4 × 10⁻¹⁵; with others unknown to 8 × 10⁻¹³; full ≤ fixed at every point.
- **Knee** (Job 48 definition): the number of binaries at which [median over skies of the per-sky median information with others unknown] ÷ [the same with others at truth] falls through 0.5, interpolated in log N. Intervals: 16–84% from resampling skies.
- **Check first:** 116 pulsars: 428.8 (distances fixed), 405.1 (full). Job 48b's 200-sky value, same draws: 428.8. Job 48's 20-sky values were 415.7 and 392.8; its 16–84% sky interval for the first was 399–442.

| Pulsars | Knee, distances fixed [16–84%] | ÷ pulsars | Knee, full [16–84%] | ÷ pulsars | Peak of the curve at N = | Surviving fraction at the peak | Earlier law 0.410 · N_psr^1.017 × 8.05 bins |
|---|---|---|---|---|---|---|---|
| 30 | 108.6 [107.4, 110.0] | 3.62 | 99.8 [98.9, 100.7] | 3.33 | 111 | 0.49 | 105 |
| 58 | 210.8 [210.0, 212.3] | 3.64 | 197.3 [196.2, 199.1] | 3.40 | 222 | 0.48 | 205 |
| 116 | 428.8 [427.2, 430.6] | 3.70 | 405.1 [402.6, 406.8] | 3.49 | 445 | 0.48 | 415 |
| 232 | 866.8 [863.3, 868.8] | 3.74 | 817.4 [814.8, 819.8] | 3.52 | 926 | 0.47 | 840 |
| 464 | 1,732.8 [1,726.7, 1,736.7] | 3.73 | 1,627.7 [1,623.5, 1,630.7] | 3.51 | 1,712 | 0.51 | 1,699 |
| Paper's array (135), 45 yr | 1,852 [1,841, 1,860] | 13.7 | 1,825 [1,815, 1,833] | 13.5 | 2,746 | 0.35 | — |

- **Fit:** knee = 3.46 [3.41, 3.54] · N_psr^1.013 [1.009, 1.016] (distances fixed); 3.13 · N_psr^1.020 [1.017, 1.023] (full). Earlier law: 0.410 · N_psr^1.017 per bin = 3.30 · N_psr^1.017. Same exponent; this amplitude is 3–4% higher.
- **Surviving fraction at the knee** is 0.5 by definition. The curve peaks at 1.00–1.07 times the knee, where 0.47–0.51 survives.
- **464 against 116:** knee ratio ÷ 4 = 1.010 (distances fixed), 1.004 (full).
- **Collapse on binaries per pulsar** (surviving fraction): largest difference from the 464-pulsar curve 0.034 (30 pulsars), 0.018 (58), 0.012 (116), 0.005 (232). Each median lies inside the other's 16–84% sky band over 90–98% of the axis for 58 pulsars and up, 65% for 30.
- **The paper's own array** (step 1 took 24 minutes, so it was run): 135 real positions and distances, 45 years, 100 ns per 14 days, binaries log-uniform in 2–33 nHz (44 bins), 100 skies, up to 6,000 binaries. **Knee 1,852 binaries** (full: 1,825). The curve peaks at 2,746 binaries with 0.35 surviving. The factorisation of the source block fails numerically near 3,900–4,000 binaries on every sky (surviving fraction about 0.2 there); information beyond is set to zero, as in Job 48b. The knee is well below that point. Per pulsar per bin the knee is 0.31, against 0.46 for the 15-year set-up: with log-uniform frequencies over 2–33 nHz more of the binaries share the lowest bins.
- **Figure:** `paper/fisher_array_size.png` and `.csv` (left: information against number of binaries, one curve per array size, with the "others held at truth" line; right: the same against binaries per pulsar). `paper/fisher_array_size_fraction.png`: surviving fraction against binaries per pulsar, where the curves fall on one another. Knees: `paper/fisher_array_size_knees.csv`. The three existing Fisher figures and CSVs are copied in as `fisher_fixed_per_source_strain`, `fisher_fixed_total_power`, `fisher_surviving_fraction`.

## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| L1 | Detectable set, 45 yr: 0.04–0.06 right; about 1.2 certified per sky at p = 0.1, at least three quarters J0437−4715. Twelve known: 0.12–0.14 | 0.064 [0.057, 0.071]; 1.72 per sky, J0437−4715 56%; twelve known 0.160 [0.151, 0.168] | **Wrong on all three, all in the favourable direction** (interval of the first overlaps the range) |
| L2 | Median share of a known pulsar term with patterns on: 0.07–0.11 | 0.138 (twelve), 0.232 (detectable set) | **Wrong** — the known binaries are now chosen with the patterns |
| L3 | Exact relation in at least 7 of 8 bins; per-bin model within 0.02 | 8 of 8 (detectable set), 6 of 8 (twelve; misses of 0.007); model within 0.013 for right, 0.022 for certified | **Holds for the detectable set and for the model on "right"; fails by count for twelve known, by 0.007** |
| L4 | No robustness row moves twelve-known, 45 yr outside 0.07–0.25; array size moves it by less than 0.02 | 0.130 (patterns off) to 0.172 (no upper-limit cut); heavy-binary case 0.259 [0.229, 0.291]. Array size: 0.169, 0.166, 0.159 against 0.157 (largest move 0.012) | **First part fails narrowly** (heavy case 0.259, limit 0.25, inside its interval). **Second part holds** |
| L5 | Knee exponent 0.95–1.05; curves agree within bands against binaries per pulsar; 464 knee within 10% of 4 × 116 knee | Exponent 1.013 [1.009, 1.016]; within bands for 58 pulsars and up, 30 pulsars lower by up to 0.034; ratio 1.010 | **Holds**, with the 30-pulsar curve slightly low |
| L6 | Paper's array, 45 yr: knee 1,500–4,000 (about 2,700) | 1,852 | **Holds**, a third below the scaled law |

## Time

Started 20:05, report written 21:48.

| Part | Wall time |
|---|---|
| Part 8, code and one-sky check | 4 min |
| Part 8 step 1, five array sizes (CPU, 5 processes × 3 threads; ran beside the sky runs) | 24 min (464 pulsars: 21 min) |
| Part 8 step 2, the paper's array, 100 skies | 15 min |
| Part 8 figure and tables | 1 min |
| Sky code and one-sky test | 6 min |
| Parts 1–4 runs (GPU, 3 workers): 45 yr 13 min, 15 yr 8 min, 20 yr 8 min, 30 yr 11 min | 41 min |
| Part 5 runs: patterns off, 60 / 240 / 480 pulsars, 100 and 200 yr (26 min); four population variants (25 min) | 51 min |
| Analysis (Parts 1–7, per-bin model), figure 2 run | 6 min |

Checks: sky 100 at 45 yr, one worker against the three-worker run: 0 of 9,720 flags differ. Several configurations in one process against one alone (15 yr, sky 100): 0 of 1620 flags differ, largest probability difference 7.8e-16.

## Limits

- 100 ns white noise for all, no red noise: the best case.
- The detectable count's noise level has no patterns (see the top).
- Certification is slightly over-confident for one or two known binaries (see the top); the level of unmodelled power is known to the fit, not estimated.
- Robustness rows are 40 skies (10–20 for the long spans): intervals are 2–3 times wider than the headline's.
- Resampled arrays draw rows with replacement, so a pulsar can appear more than once.
- Fisher: equal-strain binaries, no frequency evolution, uniform sampling, as the existing figures.

## Files

Code (all in `wheel_hasasia_examples/`): `job61_common.py`, `job61_run.py`, `job61_analysis.py`, `job61_dot.py`, `job61_supersede.py`, `job61_readme.py`, `job61_fisher.py`, `job61_fisher_fig.py`. Logs: `job61_logs/`. Per-sky results: `job61_data/parts_*/` (not staged: large; regenerated by `job61_logs/sky_chain.sh`). Summaries: `job61_data/job61.json`, `job61_data/fisher.json`, `job61_data/fisher/*.npz`. Deliverables: `PAPER_figures/paper/` with `README.md`. No file of Jobs 43–59 was changed.
