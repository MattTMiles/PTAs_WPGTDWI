# Job 58b, Part A — the real array of 135 pulsars in the machine

Written 2026-11-25. Repository `HSYMT`, branch `MM_playground`, HEAD `31d823b`; everything below is staged, nothing committed. Holodeck skies 100–199 (standard set, upper-limit cut), corrected machine, faint background fixed, exactly as Job 57 left them.

## Five lines

1. **Twelve binaries known, 45 years, real array:** 7.3% of pulsars come out right with each pulsar's own noise (9.9 of 135), 13.3% if every pulsar is timed to 100 ns (18.0 of 135). Job 57's synthetic array gave 12.0%.
2. **Detectable set known:** 4.0% (own noise; median 5 binaries detectable) and 12.2% (100 ns; median 10). Every candidate known: 45% and 78%.
3. **15 years:** 2.9% (own noise) and 3.7% (100 ns) with twelve known; nothing can be certified.
4. **Certified at 45 years, twelve known:** 1.8 pulsars per sky (own noise), 3.2 (100 ns). With own noise, 82 of the 90 certified cases are four pulsars: J0437−4715, J2222−0137, J1744−1134, J1909−3744.
5. **J0437−4715 is right in every sky, but its prior already does that:** σ_d = 0.11 pc puts 98% of the prior inside ±0.25 pc. Beyond the four pulsars with σ_d below 4 pc, no pulsar is certified in more than 4% of skies with its own noise.

## Where the prompt and the code disagree

- **"Keep all pulsars, with their noise."** The machine had one timing-noise level for every pulsar (100 ns every 14 days) and dropped the third of pulsars drawn with red noise. It had no per-pulsar noise. I added one number per pulsar (below) and ran everything twice: with each pulsar's own noise, and with 100 ns for all. The second isolates what the real positions and distances change relative to Job 57.
- **The table's `white_rms_us` is not a white-noise level per observation.** It is TRES, the post-fit rms of the sub-banded arrival times (several thousand per pulsar). I averaged it down to one value per 14 days. It is missing for 47 pulsars (the NANOGrav 15-year, ATNF and MDC1 rows), which get the median of the other 88.
- **No red noise is given to any pulsar.** Only 12 par files carry red-noise parameters. The gravitational-wave background itself is in the data for every pulsar.
- **The machine has no antenna pattern.** Every pulsar sees every binary's pulsar term at the same amplitude; sky position enters only through the angle between pulsar and binary (tooth spacing and time delay). Real positions therefore change the angles, not the amplitudes. The array signal-to-noise ratio keeps the machine's mean response factor 0.2 per pulsar.
- **Angles near 0° and 180° are now allowed.** The synthetic machine drew cos μ between −0.9 and 0.9. With real positions and random binary positions it runs from −1 to 1.
- **"Make-up by K"** depends on which K. Job 57 used the K of the known set's coarsest tooth for that pulsar. A4 asks for K of a 10 nHz binary at 90°. Both are given.
- **From A1 (already reported):** no `*_tdb.par` directory covers the 135; 83 are MeerKAT 6-year refits without noise models (16 have reduced χ² above 2, so their parallax errors are probably too small), 52 come from other sources and 9 have no par file. I followed the rules as written and did not inflate any parallax error; say if you want that.

## A1 — the table (summary; detail in `job58b_data/A1_DRAFT.md`)

`PAPER_figures/ipta_array.csv`, 135 rows, built by `job58b_array.py`.

| Set | σ_d min [pc] | 10th pct [pc] | median [pc] | ≤ 0.3 pc | ≤ 1 | ≤ 3 | ≤ 10 | ≤ 30 |
|---|---|---|---|---|---|---|---|---|
| Real array (135) | 0.11 | 27.9 | 231.9 | 1 | 2 | 3 | 5 | 14 |
| Checked table alone (57) | 0.11 | 13.3 | 164.8 | 1 | 2 | 3 | 5 | 11 |
| Census the machine used before (86) | 1.0 | 30.6 | 242.4 | 0 | 1 | 2 | 3 | 8 |

Pulsars by rule: checked table 40, par file beats table 17, par-file parallax 24, dispersion measure 54. Tensions (table kept): J1455−3330, J1603−7202, J1614−2230, J2241−5236. J1811−2405 moved from 1,389 ± 302 to 2,479 ± 260 pc under `MPTA-par-supersedes`.

## A2 — the array in the machine

New argument `array=` of `job50_common.collect50` (default off; `job54_test.py` still passes with flags identical to Job 53 for 79/79 pulsars). Loader and ranking hook in `job58b_common.py`.

| What | How | Where |
|---|---|---|
| One pulsar per row, none dropped | `r = None; rncl = np.ones(Np, bool)` | `job50_common.py:213` |
| Prior and distance from the table | `Dk = np.asarray(array["dist_pc"], float)/1e3; pri = np.maximum(np.asarray(array["sig_pc"], float), 0.05)` | `job50_common.py:227` |
| One random sky position per binary per sky | `shat = np.stack([...])` from `rng([58, 1, seed0, sky])` | `job50_common.py:215-216` |
| Consistent angles | `mu_all = np.arccos(np.clip(shat @ phat[i], -1.0, 1.0))` | `job50_common.py:292` |
| Own timing noise | `rho_off = rho_ref*nfac[i]` (noise power ÷ nfac²) | `job50_common.py:263` |
| Array signal-to-noise ratio | `arr_all = rp_all*np.sqrt(0.2*NEFF)`, NEFF = Σ nfac² | `job50_common.py` (was `0.2*120`) |
| True distance | drawn from the prior, clipped at 2.9 σ, as before | unchanged |

**Test** (`job58b_test.py`, sky 100, log `job58b_logs/test_A2.log`):

| Check | Real array | Synthetic (Job 57) |
|---|---|---|
| Pulsars kept | 135 | 79 of 120 |
| Rank of the cos μ matrix (pulsars × 400 binaries) | 3 (one position per binary) | 79 (every angle independent) |
| Largest \|cos μ\| | 1.000 | 0.900 |
| Timing-noise power × nfac², max ÷ min over pulsars | 1.000000000000 | 1.000000000000 |
| Prior widths equal the table | yes | — |

**Noise each pulsar gets** (column `noise_ns_per_14d_own` of `job58b_A4_by_pulsar.csv`):

- *Own noise:* σ = TRES ÷ √(N_TOA × 14 d ÷ span), white, one value per 14 days. 88 pulsars from their own par file: 23 ns (J2241−5236) to 3,524 ns; 10th percentile 194, median 387, 90th percentile 871 ns. The other 47 get 387 ns. The array is worth 46 pulsars timed to 100 ns.
- *100 ns for all:* the set-up of Jobs 43–57; worth 135 such pulsars.
- "Timing ×10" divides every pulsar's noise by 10.

## A3 — the headline on 100 holodeck skies

Fraction of pulsars with the recovered distance within 0.25 pc of the truth, [95% interval over skies]. 135 pulsars per sky, 13,500 per row. Made by `job58b_partA.py` from `job58b_data/run_joint_{own,flat}_B{45,15}.pkl`. CSV: `PAPER_figures/job58b_A3_headline.csv`.

| Span | Timing | Known | Own noise | of 135 | 100 ns for all | of 135 |
|---|---|---|---|---|---|---|
| 45 yr | ×1 | 12 binaries | 0.073 [0.067, 0.080] | 9.9 | 0.133 [0.123, 0.144] | 18.0 |
| 45 yr | ×1 | detectable set (strict) | 0.040 [0.034, 0.046] | 5.4 | 0.122 [0.110, 0.135] | 16.5 |
| 45 yr | ×1 | detectable set (optimal) | 0.059 [0.052, 0.067] | 7.9 | 0.209 [0.192, 0.227] | 28.2 |
| 45 yr | ×1 | every candidate | 0.446 [0.430, 0.462] | 60.2 | 0.780 [0.766, 0.794] | 105.3 |
| 45 yr | ×10 | 12 binaries | 0.133 [0.121, 0.145] | 18.0 | 0.179 [0.165, 0.193] | 24.2 |
| 45 yr | ×10 | detectable set (strict) | 0.057 [0.049, 0.065] | 7.6 | 0.164 [0.147, 0.182] | 22.1 |
| 45 yr | ×10 | detectable set (optimal) | 0.098 [0.085, 0.111] | 13.2 | 0.294 [0.271, 0.319] | 39.7 |
| 45 yr | ×10 | every candidate | 0.681 [0.662, 0.700] | 91.9 | 0.845 [0.832, 0.858] | 114.0 |
| 15 yr | ×1 | 12 binaries | 0.029 [0.026, 0.031] | 3.9 | 0.037 [0.034, 0.039] | 4.9 |
| 15 yr | ×1 | detectable set (strict) | 0.015 [0.014, 0.017] | 2.1 | 0.019 [0.017, 0.022] | 2.6 |
| 15 yr | ×1 | detectable set (optimal) | 0.017 [0.015, 0.019] | 2.3 | 0.027 [0.025, 0.030] | 3.7 |
| 15 yr | ×1 | every candidate | 0.062 [0.058, 0.066] | 8.3 | 0.121 [0.113, 0.129] | 16.3 |

| | Own noise, 45 yr | 100 ns, 45 yr | Own noise, 15 yr | 100 ns, 15 yr |
|---|---|---|---|---|
| Prior alone | 0.012 [0.011, 0.014] | 0.012 [0.011, 0.014] | 0.012 [0.011, 0.014] | 0.012 [0.011, 0.014] |
| Detectable binaries per sky, strict / optimal (median) | 5 / 8 | 10 / 20 | 1 / 2 | 3 / 6 |
| Candidates per sky (median) | 694 | 728 | 361 | 388 |
| 12 known, Earth terms removed | 0.129 [0.119, 0.140] | 0.248 [0.229, 0.268] | 0.039 [0.036, 0.043] | 0.061 [0.056, 0.066] |
| 12 known, retardation off | 0.092 [0.085, 0.101] | 0.210 [0.191, 0.230] | 0.030 [0.028, 0.033] | 0.047 [0.042, 0.051] |

Curve by number known, 45 yr, timing ×1 (own noise / 100 ns): N = 1: 0.016 / 0.015; N = 3: 0.026 / 0.031; N = 7: 0.050 / 0.075; N = 12: 0.073 / 0.133; N = 30: 0.140 / 0.286; N = 100: 0.268 / 0.546.

- With 100 ns for all, the real array (0.133) sits close to Job 57's synthetic array (0.120): real positions and real σ_d do not change the headline much.
- Each pulsar's own noise costs about half (0.073): the median pulsar is four times noisier than 100 ns.
- Timing ×10 helps more here than in Job 57 (0.073 → 0.133 with own noise), because timing noise now matters for most pulsars.
- With own noise retardation costs little (off 0.092, on 0.073); with 100 ns it costs a factor 1.6, as in Job 57.

### The 90%-pure catalogue

Gate on the margin between the tallest peak and the best value more than 0.25 pc away; threshold set for 90% purity on the 50 even skies, tested on the 50 odd skies (the Job 52/57 gate, unchanged). CSV: `PAPER_figures/job58b_A3_certification.csv`.

Make-up columns are fractions of the catalogue with K < 3 / 3–10 / 10–60 / > 60. "K, known set" is the Job 57 definition (6 σ_d over the coarsest tooth among the known binaries for that pulsar). "K, 10 nHz" is the pulsar's own (6 σ_d over 0.97 pc).

| Noise | Span | Timing | Known | Certified per sky (of 135) | Purity on held-out skies | Make-up by K, known set | Make-up by K, 10 nHz |
|---|---|---|---|---|---|---|---|
| own | 45 yr | ×1 | 12 binaries | 1.8 | 0.97 [0.93, 1.00] | 0.88 / 0.08 / 0.04 / 0.00 | 0.51 / 0.19 / 0.23 / 0.07 |
| own | 45 yr | ×1 | detectable (strict) | none reaches 90% | — | — | — |
| own | 45 yr | ×1 | detectable (optimal) | 1.3 | 0.98 [0.95, 1.00] | 0.88 / 0.09 / 0.03 / 0.00 | 0.65 / 0.15 / 0.14 / 0.06 |
| own | 45 yr | ×1 | every candidate | 34.7 | 0.90 [0.88, 0.91] | 0.95 / 0.05 / 0.01 / 0.00 | 0.03 / 0.03 / 0.07 / 0.88 |
| own | 45 yr | ×10 | 12 binaries | 3.7 | 0.89 [0.84, 0.93] | 0.57 / 0.17 / 0.20 / 0.06 | 0.26 / 0.15 / 0.20 / 0.39 |
| own | 45 yr | ×10 | detectable (strict) | 1.3 | 0.97 [0.93, 1.00] | 0.86 / 0.09 / 0.03 / 0.02 | 0.69 / 0.14 / 0.11 / 0.06 |
| own | 45 yr | ×10 | detectable (optimal) | 2.3 | 0.93 [0.89, 0.97] | 0.73 / 0.13 / 0.10 / 0.04 | 0.42 / 0.18 / 0.18 / 0.22 |
| own | 45 yr | ×10 | every candidate | 79.9 | 0.91 [0.89, 0.92] | 0.90 / 0.10 / 0.01 / 0.00 | 0.01 / 0.01 / 0.04 / 0.94 |
| own | 15 yr | ×1 | 12 binaries | none reaches 90% | — | — | — |
| own | 15 yr | ×1 | detectable (strict) | none reaches 90% | — | — | — |
| own | 15 yr | ×1 | detectable (optimal) | none reaches 90% | — | — | — |
| own | 15 yr | ×1 | every candidate | none reaches 90% | — | — | — |
| 100 ns | 45 yr | ×1 | 12 binaries | 3.2 | 0.92 [0.87, 0.96] | 0.55 / 0.18 / 0.22 / 0.05 | 0.30 / 0.16 / 0.19 / 0.35 |
| 100 ns | 45 yr | ×1 | detectable (strict) | 3.7 | 0.91 [0.86, 0.95] | 0.54 / 0.16 / 0.24 / 0.06 | 0.26 / 0.15 / 0.20 / 0.40 |
| 100 ns | 45 yr | ×1 | detectable (optimal) | 7.9 | 0.89 [0.86, 0.92] | 0.39 / 0.16 / 0.31 / 0.13 | 0.13 / 0.08 / 0.15 / 0.64 |
| 100 ns | 45 yr | ×1 | every candidate | 105.6 | 0.90 [0.88, 0.91] | 0.87 / 0.11 / 0.01 / 0.00 | 0.01 / 0.01 / 0.03 / 0.95 |
| 100 ns | 45 yr | ×10 | 12 binaries | 5.0 | 0.93 [0.90, 0.96] | 0.43 / 0.16 / 0.30 / 0.10 | 0.20 / 0.15 / 0.19 / 0.47 |
| 100 ns | 45 yr | ×10 | detectable (strict) | 5.3 | 0.93 [0.91, 0.96] | 0.42 / 0.16 / 0.28 / 0.14 | 0.18 / 0.12 / 0.16 / 0.54 |
| 100 ns | 45 yr | ×10 | detectable (optimal) | 16.6 | 0.90 [0.87, 0.92] | 0.27 / 0.16 / 0.38 / 0.19 | 0.06 / 0.05 / 0.11 / 0.77 |
| 100 ns | 45 yr | ×10 | every candidate | 123.4 | 0.88 [0.87, 0.90] | 0.86 / 0.12 / 0.02 / 0.00 | 0.01 / 0.01 / 0.02 / 0.96 |
| 100 ns | 15 yr | ×1 | 12 binaries | none reaches 90% | — | — | — |
| 100 ns | 15 yr | ×1 | detectable (strict) | none reaches 90% | — | — | — |
| 100 ns | 15 yr | ×1 | detectable (optimal) | none reaches 90% | — | — | — |
| 100 ns | 15 yr | ×1 | every candidate | 2.2 | 0.96 [0.92, 0.99] | 0.98 / 0.02 / 0.00 / 0.00 | 0.43 / 0.16 / 0.09 / 0.32 |

- Own noise, twelve known, 45 yr: 1.8 per sky. Who: J0437−4715 in 46 of 50 held-out skies, J2222−0137 in 17, J1744−1134 in 11, J1909−3744 in 8; seven others once or twice.
- 100 ns, twelve known: 3.2 per sky. J0437−4715 47 of 50, J2222−0137 26, J1744−1134 14, J1909−3744 10, then J0636−3044 and J0030+0451 7 each.
- With every candidate known the catalogue is large (35 and 106 per sky) and is made of ordinary pulsars (88–95% have K above 60 at 10 nHz). Its "K, known set" is small only because 700 known binaries always include one nearly aligned with the pulsar.
- At 15 years nothing reaches 90% purity except with every candidate known and 100 ns (2.2 per sky).

### The running tally out of 135 (twelve binaries known)

CSV: `PAPER_figures/job58b_A3_running_tally.csv`.

| Step | Own noise | 100 ns for all |
|---|---|---|
| 1. Known binaries and timing noise only | 105.2 | 133.0 |
| 2. Add the faint background | 47.2 | 117.0 |
| 3. Add every other binary | 12.5 | 28.3 |
| 4. Add the pulsar term's time delay (the reference) | 9.9 | 18.0 |
| 5. Timing ×10 | 18.0 | 24.2 |
| 6. Perfect timing | 18.7 | 24.4 |
| 7. 15-year span (timing ×1) | 3.9 | 4.9 |

Other order of steps 2 and 3 (binaries first): own noise 105.2 → 13.4 → 12.5; 100 ns 133.0 → 30.1 → 28.3. The other binaries do the damage, not the faint background, as in Job 57.

## A4 — by pulsar

Twelve binaries known, 45 years, timing ×1. K = 6 σ_d ÷ 0.97 pc (a 10 nHz binary at 90°). "Right" = fraction of the 100 skies; "certified" = fraction of the 50 held-out skies passing the gate. Sorted by σ_d. CSV: `PAPER_figures/job58b_A4_by_pulsar.csv`.

| K range | Pulsars | Right, own noise | Certified, own noise | Right, 100 ns | Certified, 100 ns |
|---|---|---|---|---|---|
| K < 3 | 1 | 1.000 | 0.920 | 1.000 | 0.940 |
| 3–10 | 1 | 0.690 | 0.340 | 0.820 | 0.520 |
| 10–60 | 3 | 0.483 | 0.140 | 0.657 | 0.207 |
| 60–600 | 28 | 0.140 | 0.004 | 0.272 | 0.037 |
| ≥ 600 | 102 | 0.028 | 0.000 | 0.065 | 0.001 |

| Pulsar | Distance [pc] | σ_d [pc] | Rule | K | Noise per 14 d [ns] | Right, own noise | Certified, own noise | Right, 100 ns | Certified, 100 ns |
|---|---|---|---|---|---|---|---|---|---|
| J0437−4715 | 157 | 0.11 | 1 | 0.7 | 88 | 1.00 | 0.92 | 1.00 | 0.94 |
| J2222−0137 | 269 | 0.97 | 1 | 6.0 | 299 | 0.69 | 0.34 | 0.82 | 0.52 |
| J1909−3744 | 1,154 | 3.00 | 1 | 18.5 | 51 | 0.55 | 0.16 | 0.59 | 0.20 |
| J1744−1134 | 390 | 3.68 | 2 | 22.7 | 85 | 0.61 | 0.22 | 0.73 | 0.28 |
| J0030+0451 | 329 | 5.41 | 1 | 33.4 | 549 | 0.29 | 0.04 | 0.65 | 0.14 |
| J1713+0747 | 1,136 | 12.91 | 1 | 79.7 | 33 | 0.35 | 0.00 | 0.34 | 0.04 |
| J2145−0750 | 624 | 13.56 | 1 | 83.7 | 196 | 0.29 | 0.02 | 0.45 | 0.10 |
| J1730−2304 | 481 | 13.88 | 1 | 85.7 | 281 | 0.30 | 0.02 | 0.40 | 0.08 |
| J1022+1001 | 721 | 17.78 | 1 | 109.8 | 236 | 0.27 | 0.00 | 0.42 | 0.04 |
| J0636−3044 | 237 | 19.40 | 2 | 119.8 | 516 | 0.14 | 0.00 | 0.45 | 0.14 |
| J2124−3358 | 463 | 19.74 | 2 | 121.9 | 323 | 0.19 | 0.00 | 0.36 | 0.02 |
| J0711−6830 | 106 | 21.24 | 4 | 131.2 | 262 | 0.26 | 0.02 | 0.31 | 0.04 |
| J1518+4904 | 808 | 21.51 | 1 | 132.8 | 387 (median) | 0.18 | 0.00 | 0.34 | 0.02 |
| J1630+3734 | 88 | 25.88 | 3 | 159.8 | 387 (median) | 0.19 | 0.00 | 0.38 | 0.06 |
| J1012+5307 | 877 | 30.82 | 1 | 190.3 | 387 (median) | 0.07 | 0.00 | 0.31 | 0.02 |
| J1231−1411 | 500 | 38.19 | 3 | 235.8 | 459 | 0.11 | 0.00 | 0.21 | 0.00 |
| J1600−3053 | 1,389 | 38.61 | 1 | 238.4 | 183 | 0.18 | 0.00 | 0.19 | 0.02 |
| J1024−0719 | 990 | 39.27 | 1 | 242.5 | 268 | 0.13 | 0.02 | 0.22 | 0.04 |
| J1737−0811 | 206 | 41.10 | 4 | 253.8 | 1019 | 0.03 | 0.00 | 0.29 | 0.06 |
| J0605+3757 | 215 | 42.96 | 4 | 265.3 | 387 (median) | 0.18 | 0.00 | 0.32 | 0.08 |
| J2241−5236 | 1,042 | 43.48 | 1 | 268.5 | 23 | 0.10 | 0.00 | 0.16 | 0.00 |
| J1745−0952 | 226 | 45.20 | 4 | 279.1 | 387 (median) | 0.10 | 0.02 | 0.28 | 0.04 |
| J0613−0200 | 1,000 | 50.13 | 1 | 309.6 | 181 | 0.12 | 0.02 | 0.13 | 0.02 |
| J1614−2230 | 769 | 53.51 | 1 | 330.5 | 193 | 0.20 | 0.00 | 0.21 | 0.02 |
| J0751+1807 | 1,176 | 55.49 | 1 | 342.7 | 767 | 0.06 | 0.00 | 0.16 | 0.00 |
| J1455−3330 | 769 | 59.52 | 1 | 367.6 | 327 | 0.05 | 0.00 | 0.24 | 0.02 |
| J1652−4838 | 578 | 64.58 | 2 | 398.8 | 779 | 0.06 | 0.00 | 0.21 | 0.04 |
| J1719−1438 | 336 | 67.11 | 4 | 414.4 | 693 | 0.05 | 0.00 | 0.22 | 0.06 |
| J1045−4509 | 339 | 67.74 | 4 | 418.3 | 992 | 0.02 | 0.00 | 0.25 | 0.04 |
| J1327+3423 | 344 | 68.85 | 4 | 425.2 | 387 (median) | 0.13 | 0.00 | 0.20 | 0.00 |
| J1857+0943 | 1,124 | 76.09 | 1 | 469.9 | 387 (median) | 0.04 | 0.00 | 0.15 | 0.00 |
| J1643−1224 | 909 | 83.33 | 1 | 514.6 | 414 | 0.05 | 0.00 | 0.21 | 0.02 |
| J0614−3329 | 570 | 87.39 | 2 | 539.7 | 295 | 0.08 | 0.00 | 0.20 | 0.02 |
| J1710+4923 | 506 | 101.24 | 4 | 625.2 | 387 (median) | 0.01 | 0.00 | 0.17 | 0.00 |
| J2043+1711 | 1,555 | 104.69 | 3 | 646.5 | 387 (median) | 0.04 | 0.00 | 0.14 | 0.00 |
| J1738+0333 | 1,471 | 108.72 | 1 | 671.4 | 387 (median) | 0.06 | 0.00 | 0.13 | 0.02 |
| J0023+0923 | 1,028 | 111.04 | 3 | 685.7 | 387 (median) | 0.05 | 0.00 | 0.14 | 0.00 |
| J1640+2224 | 1,370 | 113.36 | 1 | 700.1 | 387 (median) | 0.04 | 0.00 | 0.11 | 0.00 |
| J0125−2327 | 1,510 | 113.88 | 2 | 703.3 | 124 | 0.07 | 0.00 | 0.12 | 0.00 |
| J2322−2650 | 727 | 117.57 | 2 | 726.1 | 551 | 0.04 | 0.00 | 0.12 | 0.00 |
| J1012−4235 | 539 | 122.29 | 3 | 755.2 | 611 | 0.05 | 0.00 | 0.13 | 0.02 |
| J1832−0836 | 1,108 | 123.01 | 2 | 759.7 | 363 | 0.04 | 0.00 | 0.10 | 0.00 |
| J1918−0642 | 1,245 | 124.55 | 2 | 769.2 | 278 | 0.08 | 0.00 | 0.15 | 0.00 |
| J1732−5049 | 872 | 135.16 | 3 | 834.7 | 270 | 0.10 | 0.00 | 0.08 | 0.00 |
| J1946−5403 | 1,429 | 149.49 | 2 | 923.2 | 148 | 0.09 | 0.00 | 0.11 | 0.00 |
| J2234+0611 | 1,212 | 153.55 | 3 | 948.3 | 387 (median) | 0.07 | 0.00 | 0.10 | 0.00 |
| J0509+0856 | 817 | 163.47 | 4 | 1,009.5 | 387 (median) | 0.04 | 0.00 | 0.14 | 0.00 |
| J1125−6014 | 833 | 166.67 | 1 | 1,029.3 | 175 | 0.02 | 0.00 | 0.15 | 0.00 |
| J1125+7819 | 834 | 166.74 | 4 | 1,029.7 | 387 (median) | 0.04 | 0.00 | 0.08 | 0.00 |
| J1543−5149 | 813 | 168.60 | 3 | 1,041.2 | 872 | 0.01 | 0.00 | 0.07 | 0.00 |
| J2302+4442 | 861 | 172.26 | 4 | 1,063.8 | 387 (median) | 0.04 | 0.00 | 0.10 | 0.00 |
| J0900−3144 | 794 | 175.86 | 3 | 1,086.0 | 656 | 0.03 | 0.00 | 0.08 | 0.00 |
| J0740+6620 | 894 | 178.95 | 3 | 1,105.1 | 387 (median) | 0.07 | 0.00 | 0.11 | 0.00 |
| J1903−7051 | 930 | 185.98 | 4 | 1,148.5 | 220 | 0.06 | 0.00 | 0.08 | 0.00 |
| J1036−8317 | 934 | 186.88 | 4 | 1,154.1 | 358 | 0.04 | 0.00 | 0.09 | 0.00 |
| J1658−5324 | 769 | 187.50 | 1 | 1,157.9 | 601 | 0.05 | 0.00 | 0.11 | 0.02 |
| J2317+1439 | 1,195 | 189.49 | 3 | 1,170.2 | 308 | 0.04 | 0.00 | 0.12 | 0.00 |
| J0101−6422 | 1,001 | 200.13 | 4 | 1,235.9 | 456 | 0.04 | 0.00 | 0.07 | 0.00 |
| J1757−5322 | 1,153 | 212.34 | 2 | 1,311.3 | 391 | 0.04 | 0.00 | 0.06 | 0.00 |
| J1327−0755 | 1,330 | 216.31 | 2 | 1,335.9 | 393 | 0.05 | 0.00 | 0.10 | 0.00 |
| J0610−2100 | 1,389 | 217.26 | 1 | 1,341.7 | 569 | 0.05 | 0.00 | 0.10 | 0.00 |
| J2322+2057 | 833 | 222.22 | 1 | 1,372.3 | 424 | 0.06 | 0.00 | 0.07 | 0.00 |
| J1801−1417 | 1,013 | 222.26 | 2 | 1,372.6 | 787 | 0.01 | 0.00 | 0.12 | 0.00 |
| J1216−6410 | 1,011 | 224.48 | 2 | 1,386.3 | 362 | 0.00 | 0.00 | 0.06 | 0.00 |
| J1629−6902 | 1,326 | 225.94 | 2 | 1,395.3 | 310 | 0.02 | 0.00 | 0.04 | 0.00 |
| J0732+2314 | 1,151 | 230.23 | 4 | 1,421.8 | 896 | 0.02 | 0.00 | 0.07 | 0.00 |
| J1923+2515 | 960 | 231.32 | 3 | 1,428.5 | 387 (median) | 0.05 | 0.00 | 0.07 | 0.00 |
| J0645+5158 | 1,473 | 231.92 | 3 | 1,432.3 | 387 (median) | 0.08 | 0.00 | 0.08 | 0.00 |
| J2019+2425 | 1,163 | 232.55 | 4 | 1,436.1 | 387 (median) | 0.05 | 0.00 | 0.09 | 0.00 |
| J0709+0458 | 1,203 | 240.56 | 4 | 1,485.6 | 387 (median) | 0.03 | 0.00 | 0.10 | 0.00 |
| J1745+1017 | 1,214 | 242.84 | 4 | 1,499.7 | 387 (median) | 0.01 | 0.00 | 0.05 | 0.00 |
| J1939+2134 | 2,857 | 246.71 | 1 | 1,523.6 | 387 (median) | 0.03 | 0.00 | 0.06 | 0.00 |
| J1804−2717 | 800 | 250.00 | 1 | 1,543.9 | 603 | 0.03 | 0.00 | 0.11 | 0.00 |
| J1853+1303 | 1,887 | 253.62 | 1 | 1,566.3 | 387 (median) | 0.03 | 0.00 | 0.08 | 0.00 |
| J1453+1902 | 1,269 | 253.81 | 4 | 1,567.4 | 387 (median) | 0.05 | 0.00 | 0.08 | 0.00 |
| J1811−2405 | 2,479 | 260.30 | 2 | 1,607.5 | 159 | 0.06 | 0.00 | 0.05 | 0.00 |
| J0621+1002 | 1,351 | 265.15 | 1 | 1,637.5 | 387 (median) | 0.02 | 0.00 | 0.04 | 0.00 |
| J0034−0534 | 1,348 | 269.53 | 4 | 1,664.5 | 387 (median) | 0.03 | 0.00 | 0.09 | 0.00 |
| J1708−3506 | 1,076 | 278.09 | 3 | 1,717.4 | 952 | 0.00 | 0.00 | 0.05 | 0.00 |
| J1721−2457 | 1,393 | 278.52 | 4 | 1,720.0 | 1013 | 0.01 | 0.00 | 0.03 | 0.00 |
| J2017+0603 | 1,398 | 279.71 | 4 | 1,727.4 | 387 (median) | 0.01 | 0.00 | 0.08 | 0.00 |
| J1312+0051 | 1,471 | 294.16 | 4 | 1,816.6 | 387 (median) | 0.04 | 0.00 | 0.03 | 0.00 |
| J0636+5128 | 1,256 | 295.45 | 3 | 1,824.6 | 387 (median) | 0.02 | 0.00 | 0.10 | 0.00 |
| J1421−4409 | 833 | 312.50 | 1 | 1,929.9 | 836 | 0.01 | 0.00 | 0.06 | 0.00 |
| J1843−1113 | 1,788 | 314.89 | 3 | 1,944.6 | 382 | 0.04 | 0.00 | 0.10 | 0.00 |
| J2234+0944 | 1,922 | 317.38 | 3 | 1,960.0 | 276 | 0.06 | 0.00 | 0.05 | 0.00 |
| J1751−2857 | 790 | 320.00 | 1 | 1,976.2 | 869 | 0.00 | 0.00 | 0.11 | 0.00 |
| J0340+4130 | 1,603 | 320.53 | 4 | 1,979.5 | 387 (median) | 0.04 | 0.00 | 0.08 | 0.00 |
| J0154+1833 | 1,623 | 324.53 | 4 | 2,004.2 | 477 | 0.02 | 0.00 | 0.06 | 0.00 |
| J0406+3039 | 1,624 | 324.85 | 4 | 2,006.2 | 387 (median) | 0.05 | 0.00 | 0.04 | 0.00 |
| J2214+3000 | 1,673 | 334.55 | 4 | 2,066.1 | 387 (median) | 0.00 | 0.00 | 0.10 | 0.00 |
| J0824+0028 | 1,688 | 337.68 | 4 | 2,085.4 | 387 (median) | 0.01 | 0.00 | 0.05 | 0.00 |
| J2033+1734 | 1,740 | 347.91 | 4 | 2,148.6 | 387 (median) | 0.06 | 0.00 | 0.08 | 0.00 |
| J1125−5825 | 1,744 | 348.86 | 4 | 2,154.4 | 932 | 0.01 | 0.00 | 0.05 | 0.00 |
| J1547−5709 | 1,014 | 355.95 | 3 | 2,198.2 | 972 | 0.00 | 0.00 | 0.02 | 0.00 |
| J2229+2643 | 1,801 | 360.18 | 4 | 2,224.3 | 368 | 0.03 | 0.00 | 0.04 | 0.00 |
| J1944+0907 | 1,338 | 360.92 | 3 | 2,228.9 | 387 (median) | 0.02 | 0.00 | 0.03 | 0.00 |
| J0557+1551 | 1,834 | 366.77 | 4 | 2,265.0 | 387 (median) | 0.00 | 0.00 | 0.08 | 0.00 |
| J2150−0326 | 1,968 | 393.52 | 4 | 2,430.2 | 350 | 0.04 | 0.00 | 0.03 | 0.00 |
| J2129−5721 | 7,000 | 400.00 | 1 | 2,470.3 | 191 | 0.00 | 0.00 | 0.01 | 0.00 |
| J2236−5527 | 2,070 | 414.10 | 4 | 2,557.3 | 371 | 0.02 | 0.00 | 0.05 | 0.00 |
| J0955−6150 | 2,173 | 434.57 | 4 | 2,683.7 | 620 | 0.00 | 0.00 | 0.05 | 0.00 |
| J1101−6424 | 2,175 | 435.04 | 4 | 2,686.6 | 912 | 0.00 | 0.00 | 0.04 | 0.00 |
| J1446−4701 | 1,429 | 444.44 | 1 | 2,744.7 | 315 | 0.02 | 0.00 | 0.03 | 0.00 |
| J1933−6211 | 1,429 | 444.44 | 1 | 2,744.7 | 257 | 0.02 | 0.00 | 0.05 | 0.00 |
| J1545−4550 | 2,239 | 448.67 | 2 | 2,770.8 | 204 | 0.04 | 0.00 | 0.01 | 0.00 |
| J1705−1903 | 2,344 | 468.69 | 4 | 2,894.5 | 387 (median) | 0.02 | 0.00 | 0.06 | 0.00 |
| J1910+1256 | 2,778 | 476.19 | 1 | 2,940.8 | 387 (median) | 0.02 | 0.00 | 0.08 | 0.00 |
| J1603−7202 | 3,400 | 500.00 | 1 | 3,087.8 | 295 | 0.02 | 0.00 | 0.05 | 0.00 |
| J0931−1902 | 1,446 | 518.14 | 3 | 3,199.8 | 555 | 0.00 | 0.00 | 0.03 | 0.00 |
| J1653−2054 | 2,632 | 526.35 | 4 | 3,250.5 | 917 | 0.00 | 0.00 | 0.02 | 0.00 |
| J1514−4946 | 1,654 | 536.49 | 3 | 3,313.2 | 549 | 0.02 | 0.00 | 0.06 | 0.00 |
| J1435−6100 | 2,816 | 563.27 | 4 | 3,478.5 | 531 | 0.00 | 0.00 | 0.05 | 0.00 |
| J0218+4232 | 2,926 | 585.12 | 4 | 3,613.5 | 468 | 0.02 | 0.00 | 0.02 | 0.00 |
| J1911+1347 | 2,500 | 592.50 | 1 | 3,659.1 | 387 (median) | 0.02 | 0.00 | 0.03 | 0.00 |
| J1802−2124 | 3,026 | 605.22 | 4 | 3,737.6 | 754 | 0.02 | 0.00 | 0.03 | 0.00 |
| J2010−1323 | 2,083 | 619.66 | 1 | 3,826.8 | 336 | 0.02 | 0.00 | 0.05 | 0.00 |
| J1525−5545 | 3,140 | 627.97 | 4 | 3,878.1 | 755 | 0.01 | 0.00 | 0.02 | 0.00 |
| J1741+1351 | 2,459 | 653.71 | 3 | 4,037.1 | 387 (median) | 0.00 | 0.00 | 0.01 | 0.00 |
| J1902−5105 | 2,438 | 666.21 | 3 | 4,114.3 | 259 | 0.02 | 0.00 | 0.04 | 0.00 |
| J2039−3616 | 2,304 | 685.42 | 3 | 4,232.9 | 322 | 0.03 | 0.00 | 0.04 | 0.00 |
| J1843−1448 | 3,473 | 694.67 | 4 | 4,290.0 | 3524 | 0.01 | 0.00 | 0.02 | 0.00 |
| J2205+6012 | 3,535 | 707.01 | 4 | 4,366.2 | 387 (median) | 0.03 | 0.00 | 0.04 | 0.00 |
| J1431−5740 | 3,553 | 710.54 | 4 | 4,388.0 | 1607 | 0.00 | 0.00 | 0.03 | 0.00 |
| J1825−0319 | 3,862 | 772.41 | 4 | 4,770.1 | 904 | 0.00 | 0.00 | 0.03 | 0.00 |
| J1513−2550 | 3,960 | 792.06 | 4 | 4,891.5 | 387 (median) | 0.02 | 0.00 | 0.03 | 0.00 |
| J2022+2534 | 4,014 | 802.80 | 4 | 4,957.8 | 376 | 0.00 | 0.00 | 0.01 | 0.00 |
| J2055+3829 | 4,588 | 917.52 | 4 | 5,666.3 | 387 (median) | 0.00 | 0.00 | 0.00 | 0.00 |
| J1911−1114 | 2,703 | 1173.91 | 1 | 7,249.6 | 497 | 0.01 | 0.00 | 0.00 | 0.00 |
| J1017−7156 | 3,500 | 1200.00 | 1 | 7,410.8 | 95 | 0.00 | 0.00 | 0.00 | 0.00 |
| J1903+0327 | 6,121 | 1224.27 | 4 | 7,560.6 | 387 (median) | 0.01 | 0.00 | 0.02 | 0.00 |
| J1955+2908 | 6,305 | 1260.92 | 4 | 7,787.0 | 387 (median) | 0.00 | 0.00 | 0.00 | 0.00 |
| J1946+3417 | 6,941 | 1388.17 | 4 | 8,572.8 | 387 (median) | 0.00 | 0.00 | 0.01 | 0.00 |
| J1747−4036 | 7,149 | 1429.74 | 4 | 8,829.6 | 657 | 0.00 | 0.00 | 0.00 | 0.00 |
| J1804−2858 | 8,182 | 1636.32 | 4 | 10,105.3 | 2914 | 0.00 | 0.00 | 0.00 | 0.00 |

- J0437−4715 (K = 0.7): right in 100% of skies, certified in 92%. Its prior alone gives 98%.
- J2222−0137 (σ_d 0.97 pc, K = 6): right 69%, certified 34% with its own noise (299 ns); 82% and 52% at 100 ns.
- J1909−3744 and J1744−1134 (σ_d 3.0 and 3.7 pc): right 55–61%, certified 16–22%.
- From J0030+0451 down (σ_d ≥ 5 pc) certification is at most 4% with own noise.
- Good timing does not replace a tight prior: J1713+0747 (33 ns, σ_d 12.9 pc) is right 35% and never certified; J2241−5236 (23 ns, σ_d 43 pc) is right 10%.

## Verdicts so far

| | Expectation | Result | Verdict |
|---|---|---|---|
| I1 | Three pulsars at or below 3 pc unless a par file adds one; median above 100 pc | Three (J0437−4715, J2222−0137, J1909−3744); none added (J1744−1134 becomes 3.68 pc); median 232 pc | **Holds** |
| I2 | Twelve known, 45 yr: 5–20% right; certified set almost entirely K < 3 | 7.3% (own noise), 13.3% (100 ns). Certified with K < 3 by the known-set definition: 88% (own), 55% (100 ns); by the pulsar's own K at 10 nHz: 51% and 30% | **First half holds. Second half holds with own noise by the Job 57 definition, not with 100 ns.** Plainer statement: 91% (own) and 61% (100 ns) of the catalogue is the four pulsars with σ_d below 4 pc |

## Time

A1: about 1 h (agent, earlier today). A2: 25 min (code, regression, test). A3 runs: 29 min wall for 400 sky-runs on the GPU, two workers (about 4 s per sky; ranking and joint fit both on the GPU). A3/A4 tables: 1 min.

## Limits

- White noise only, averaged from TRES; 47 pulsars carry the median. A noise model per pulsar would change the own-noise column, not the 100 ns column.
- No antenna pattern in the machine (see above), so a pulsar badly placed for a given binary is not penalised in amplitude.
- Binary sky positions are random and uniform; holodeck gives none.
- Ranking used the GPU collector (float32 field sums); Job 57 found this agrees with the CPU to 3 × 10⁻⁶, enough to swap near-tied ranks only.
- 100 skies; the second pass (200 skies, 20-year span) comes after Parts C–E, as the brief says.

## Files

`job50_common.py` (new `array=` option), `job58b_common.py`, `job58b_run.py`, `job58b_test.py`, `job58b_partA.py`, `job58b_array.py`; logs `job58b_logs/`; data `job58b_data/run_{stat,joint}_{own,flat}_B{45,15}.pkl`, `job58b_data/partA.json`; `PAPER_figures/ipta_array.csv`, `job58b_A3_headline.csv`, `job58b_A3_certification.csv`, `job58b_A3_running_tally.csv`, `job58b_A4_by_pulsar.csv`.
