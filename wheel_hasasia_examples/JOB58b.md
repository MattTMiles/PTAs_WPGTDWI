# Job 58b — the real array: 135 pulsars with checked distances

Written 2026-11-26. Repository `HSYMT`, branch `MM_playground`, HEAD `31d823b`; everything staged, nothing committed. Holodeck skies and the corrected machine as Job 57 left them. Part A in full (first pass, 100 skies, and the table by pulsar): `JOB58b_partA.md`.

## Five lines

1. **Headline, 200 skies, twelve binaries known, 45 years:** 7.4% of the 135 pulsars come out right with each pulsar's own noise, 13.2% with 100 ns for all. At 20 years 3.4% and 4.8%; at 15 years 2.9% and 3.6%.
2. **A larger array does not help a given known set.** With twelve known the fraction right is 0.073–0.080 (own noise) and 0.130–0.135 (100 ns) from 60 to 480 pulsars. It helps only by making more binaries detectable.
3. **The detectable count has been too generous.** Treating the background's Earth term as one wave field common to all pulsars, a 480-pulsar array at 100 ns detects 7.5 binaries per sky, not 38.6. It still grows faster than the square root of array size (index 0.68; own noise 0.87).
4. **Localisation with a few known distances (Part D):** on the real array the two best-timed pulsars' distances cut the sky area tenfold, because five pulsars hold 65–83% of the pulsar-term signal. The twelve nearest, or the 1–6 whose distances are good enough today, give a factor 2–8.
5. **Fisher localisation (Part E):** at today's distances Fisher says 0.2 deg²; the likelihood says 100 deg². They agree only once 40–76 of the 135 pulsars are phased (distance errors 600–1,000 times smaller than today). An average sky moves the Fisher curve by less than a factor 2 in distance error at 10 nHz.

## Where the prompt and the code disagree

- **Part A:** see `JOB58b_partA.md` (no per-pulsar noise in the machine before this job; the table's rms is per sub-banded arrival time; no antenna pattern in the machine; no par directory covers the 135).
- **Part C, "the Job 51 definition"** of detectable treats all gravitational-wave power from other binaries as independent in each pulsar. That is not right for its Earth-term half (below). Every "detectable set" in Jobs 51–57 and in Part A uses it.
- **Part C, I4:** the count of detectable binaries grows faster than the square root of array size under both treatments.
- **Part D:** Job 58a's Change 2 put pulsars at 300 pc (309 wavelengths), not "a few to 160 wavelengths". I5b is wrong for best-timed-first.
- **Part D:** the rule "known set's pulsar-term SNR² of 13–26" from Job 58a is not sufficient on the real array; the signal must also be spread over several pulsars.
- **Part E:** the fall of the Fisher area starts at 100 times today's distance errors, not at 1, so the grid 1 to 10⁻⁴ misses its start; the slope is 1.4, not 2.
- **Part E:** Fisher too small by 2 × 10² to 7 × 10⁴ here; 10⁶ was not reached.

## Part A — the paper's array (second pass, 200 skies)

Skies 100–299; 135 pulsars per sky; fraction with the recovered distance within 0.25 pc, [95% interval over skies]. `job58b_partA.py` with `JOB58B_SKIES=100,300`; CSVs `PAPER_figures/job58b_A3_*_200.csv`, `job58b_A4_by_pulsar_200.csv`. Noise each pulsar gets, the machine option and its test: `JOB58b_partA.md`.

| Span | Timing | Known | Own noise | of 135 | 100 ns for all | of 135 |
|---|---|---|---|---|---|---|
| 45 yr | ×1 | 12 binaries | 0.074 [0.070, 0.078] | 10.0 | 0.132 [0.125, 0.139] | 17.8 |
| 45 yr | ×1 | detectable set (strict) | 0.039 [0.035, 0.043] | 5.3 | 0.126 [0.116, 0.135] | 16.9 |
| 45 yr | ×1 | detectable set (optimal) | 0.058 [0.053, 0.063] | 7.9 | 0.209 [0.197, 0.222] | 28.2 |
| 45 yr | ×1 | every candidate | 0.446 [0.435, 0.457] | 60.2 | 0.780 [0.770, 0.789] | 105.3 |
| 45 yr | ×10 | 12 binaries | 0.134 [0.126, 0.143] | 18.2 | 0.176 [0.166, 0.186] | 23.8 |
| 45 yr | ×10 | detectable set (strict) | 0.058 [0.052, 0.064] | 7.8 | 0.168 [0.155, 0.181] | 22.7 |
| 45 yr | ×10 | detectable set (optimal) | 0.100 [0.091, 0.109] | 13.5 | 0.291 [0.275, 0.308] | 39.3 |
| 45 yr | ×10 | every candidate | 0.681 [0.667, 0.693] | 91.9 | 0.845 [0.836, 0.854] | 114.1 |
| 20 yr | ×1 | 12 binaries | 0.034 [0.032, 0.037] | 4.6 | 0.048 [0.045, 0.051] | 6.5 |
| 20 yr | ×1 | detectable set (strict) | 0.017 [0.015, 0.018] | 2.3 | 0.026 [0.024, 0.028] | 3.5 |
| 20 yr | ×1 | detectable set (optimal) | 0.021 [0.019, 0.023] | 2.8 | 0.038 [0.035, 0.041] | 5.2 |
| 20 yr | ×1 | every candidate | 0.106 [0.102, 0.110] | 14.3 | 0.232 [0.224, 0.240] | 31.3 |
| 15 yr | ×1 | 12 binaries | 0.029 [0.027, 0.030] | 3.9 | 0.036 [0.034, 0.038] | 4.9 |
| 15 yr | ×1 | detectable set (strict) | 0.015 [0.014, 0.016] | 2.0 | 0.019 [0.017, 0.021] | 2.5 |
| 15 yr | ×1 | detectable set (optimal) | 0.017 [0.016, 0.019] | 2.3 | 0.026 [0.024, 0.028] | 3.5 |
| 15 yr | ×1 | every candidate | 0.063 [0.060, 0.066] | 8.5 | 0.121 [0.116, 0.127] | 16.4 |

First pass (100 skies) for comparison, twelve known, 45 yr: own noise 0.073 [0.067, 0.080], 100 ns 0.133 [0.123, 0.144].

| | Own noise 45 / 20 / 15 yr | 100 ns 45 / 20 / 15 yr |
|---|---|---|
| Detectable binaries per sky, strict (median) | 5 / 1 / 1 | 11 / 4 / 3 |
| Detectable, optimal (median) | 8 / 3 / 2 | 19 / 8 / 6 |
| 12 known, Earth terms removed | 0.130 / 0.053 / 0.041 | 0.251 / 0.087 / 0.060 |
| 12 known, retardation off | 0.092 / 0.039 / 0.031 | 0.213 / 0.068 / 0.048 |

**The 90%-pure catalogue** (threshold from the 100 even skies, tested on the 100 odd skies). Make-up = fractions with K < 3 / 3–10 / 10–60 / > 60, K from the known set's coarsest tooth.

| Noise | Span | Timing | Known | Certified per sky | Purity, held out | Make-up by K |
|---|---|---|---|---|---|---|
| own | 45 yr | ×1 | 12 binaries | 1.4 | 1.00 [1.00, 1.00] | 0.94 / 0.05 / 0.01 / 0.00 |
| own | 45 yr | ×1 | detectable (strict) | none reaches 90% | — | — |
| own | 45 yr | ×1 | every candidate | 33.2 | 0.91 [0.90, 0.92] | 0.94 / 0.05 / 0.01 / 0.00 |
| own | 45 yr | ×10 | 12 binaries | 3.9 | 0.91 [0.88, 0.94] | 0.56 / 0.17 / 0.21 / 0.06 |
| own | 45 yr | ×10 | detectable (strict) | 0.7 | 1.00 [1.00, 1.00] | 0.97 / 0.01 / 0.01 / 0.00 |
| own | 45 yr | ×10 | every candidate | 81.1 | 0.91 [0.90, 0.91] | 0.90 / 0.09 / 0.01 / 0.00 |
| own | 20 yr | ×1 | 12 binaries | none reaches 90% | — | — |
| own | 20 yr | ×1 | detectable (strict) | none reaches 90% | — | — |
| own | 20 yr | ×1 | every candidate | 2.6 | 0.94 [0.91, 0.97] | 0.99 / 0.00 / 0.00 / 0.00 |
| own | 15 yr | ×1 | 12 binaries | none reaches 90% | — | — |
| own | 15 yr | ×1 | detectable (strict) | none reaches 90% | — | — |
| own | 15 yr | ×1 | every candidate | none reaches 90% | — | — |
| 100 ns | 45 yr | ×1 | 12 binaries | 3.6 | 0.93 [0.90, 0.95] | 0.53 / 0.18 / 0.23 / 0.06 |
| 100 ns | 45 yr | ×1 | detectable (strict) | 4.0 | 0.90 [0.87, 0.93] | 0.50 / 0.19 / 0.24 / 0.08 |
| 100 ns | 45 yr | ×1 | every candidate | 105.8 | 0.90 [0.89, 0.90] | 0.87 / 0.11 / 0.01 / 0.00 |
| 100 ns | 45 yr | ×10 | 12 binaries | 5.5 | 0.92 [0.90, 0.94] | 0.43 / 0.17 / 0.28 / 0.11 |
| 100 ns | 45 yr | ×10 | detectable (strict) | 6.1 | 0.92 [0.90, 0.94] | 0.39 / 0.17 / 0.28 / 0.16 |
| 100 ns | 45 yr | ×10 | every candidate | 122.8 | 0.89 [0.88, 0.90] | 0.86 / 0.12 / 0.02 / 0.00 |
| 100 ns | 20 yr | ×1 | 12 binaries | none reaches 90% | — | — |
| 100 ns | 20 yr | ×1 | detectable (strict) | none reaches 90% | — | — |
| 100 ns | 20 yr | ×1 | every candidate | 8.5 | 0.92 [0.90, 0.93] | 0.94 / 0.06 / 0.00 / 0.00 |
| 100 ns | 15 yr | ×1 | 12 binaries | none reaches 90% | — | — |
| 100 ns | 15 yr | ×1 | detectable (strict) | none reaches 90% | — | — |
| 100 ns | 15 yr | ×1 | every candidate | 2.5 | 0.92 [0.89, 0.96] | 0.98 / 0.02 / 0.00 / 0.00 |

**Running tally out of 135, twelve known:**

| Step | Own noise | 100 ns for all |
|---|---|---|
| 1. Known binaries and timing noise only | 105.2 | 132.9 |
| 2. Add the faint background | 46.7 | 117.7 |
| 3. Add every other binary | 12.4 | 28.8 |
| 4. Add the pulsar term's time delay (the reference) | 10.0 | 17.8 |
| 5. Timing ×10 | 18.2 | 23.8 |
| 6. Perfect timing | 19.0 | 23.9 |
| 7. 20-year span (timing ×1) | 4.6 | 6.5 |
| 8. 15-year span (timing ×1) | 3.9 | 4.9 |

**By pulsar (200 skies), the ten tightest priors.** Full table of 135: `PAPER_figures/job58b_A4_by_pulsar_200.csv`; the 100-sky version is printed in `JOB58b_partA.md`.

| Pulsar | σ_d [pc] | K (10 nHz, 90°) | Noise per 14 d [ns] | Right, own noise | Certified, own noise | Right, 100 ns | Certified, 100 ns |
|---|---|---|---|---|---|---|---|
| J0437−4715 | 0.11 | 0.7 | 88 | 1.00 | 0.96 | 0.99 | 0.96 |
| J2222−0137 | 0.97 | 6.0 | 299 | 0.69 | 0.19 | 0.84 | 0.55 |
| J1909−3744 | 3.00 | 18.5 | 51 | 0.58 | 0.10 | 0.59 | 0.21 |
| J1744−1134 | 3.68 | 22.7 | 85 | 0.57 | 0.13 | 0.69 | 0.34 |
| J0030+0451 | 5.41 | 33.4 | 549 | 0.28 | 0.01 | 0.62 | 0.19 |
| J1713+0747 | 12.91 | 79.7 | 33 | 0.31 | 0.01 | 0.30 | 0.04 |
| J2145−0750 | 13.56 | 83.7 | 196 | 0.29 | 0.00 | 0.40 | 0.09 |
| J1730−2304 | 13.88 | 85.7 | 281 | 0.29 | 0.01 | 0.40 | 0.07 |
| J1022+1001 | 17.78 | 109.8 | 236 | 0.29 | 0.00 | 0.39 | 0.04 |
| J0636−3044 | 19.40 | 119.8 | 516 | 0.14 | 0.00 | 0.40 | 0.13 |

## Part C — does a larger array help?

The 135 rows resampled with replacement (position, distance, σ_d and noise together) to 60, 120, 240, 480 pulsars; a fresh resample per sky; 40 holodeck skies (100–139); 45 years; timing ×1. Runs `job58b_run.py C45` with `JOB58B_NPSR`; analysis `job58b_partC.py` → `job58b_logs/partC.log`, `PAPER_figures/job58b_C_array_size.{png,csv}`, `job58b_C_detectable_vs_size.csv`.

### C.1 and C.3 — fraction right, number right, and how many of those have K < 3

K < 3 columns: by the known set's coarsest tooth / by the pulsar's own K at 10 nHz and 90°.

| Noise | Pulsars | 12 known: fraction right | number right | of those, K < 3 | Detectable set (strict): size (median) | fraction right | number right | of those, K < 3 |
|---|---|---|---|---|---|---|---|---|
| own | 60 | 0.078 [0.064, 0.094] | 4.7 | 0.30 / 0.09 | 2 | 0.018 [0.013, 0.025] | 1.1 | 0.39 / 0.36 |
| own | 120 | 0.073 [0.061, 0.085] | 8.8 | 0.30 / 0.09 | 4 | 0.035 [0.025, 0.046] | 4.2 | 0.35 / 0.20 |
| own | 240 | 0.080 [0.069, 0.093] | 19.1 | 0.31 / 0.09 | 9 | 0.068 [0.056, 0.082] | 16.3 | 0.30 / 0.10 |
| own | 480 | 0.076 [0.067, 0.087] | 36.7 | 0.30 / 0.10 | 19 | 0.105 [0.092, 0.120] | 50.6 | 0.30 / 0.07 |
| 100 ns | 60 | 0.132 [0.110, 0.155] | 7.9 | 0.20 / 0.05 | 5 | 0.049 [0.037, 0.062] | 2.9 | 0.24 / 0.13 |
| 100 ns | 120 | 0.134 [0.114, 0.153] | 16.1 | 0.16 / 0.05 | 10 | 0.113 [0.092, 0.135] | 13.6 | 0.18 / 0.06 |
| 100 ns | 240 | 0.130 [0.114, 0.148] | 31.2 | 0.18 / 0.06 | 20 | 0.206 [0.182, 0.229] | 49.5 | 0.18 / 0.03 |
| 100 ns | 480 | 0.135 [0.119, 0.150] | 64.6 | 0.19 / 0.06 | 40 | 0.347 [0.321, 0.374] | 166.8 | 0.20 / 0.02 |

- Twelve known: the fraction right does not move with array size (spread 0.007 with own noise, 0.005 at 100 ns). The number right grows in proportion to the array.
- Detectable set known: the fraction right grows, because a larger array detects more binaries ("strict" here is the independent-background count; see C.2).
- Of the pulsars that come out right with twelve known, 30% (own noise) and 16–20% (100 ns) have K < 3 by the known-set definition; 9% and 5–6% by their own K at 10 nHz. Array size does not change this.

### C.2 — detectable binaries per sky, two treatments of the background

Mean over 40 skies of the number of candidates whose Earth term has array signal-to-noise ratio ≥ 3.

| Noise | Pulsars | Worth this many 100-ns pulsars | Independent in each pulsar (Job 51) | Same, with real antenna patterns | Earth-term background common to all pulsars |
|---|---|---|---|---|---|
| own | 60 | 20 | 1.6 | 1.6 | 0.7 |
| own | 120 | 40 | 3.8 | 3.8 | 1.5 |
| own | 240 | 76 | 9.0 | 9.0 | 2.9 |
| own | 480 | 163 | 18.8 | 19.4 | 4.2 |
| 100 ns | 60 | 60 | 4.3 | 4.4 | 1.9 |
| 100 ns | 120 | 120 | 9.6 | 9.3 | 3.3 |
| 100 ns | 240 | 240 | 19.6 | 19.1 | 5.9 |
| 100 ns | 480 | 480 | 38.6 | 37.8 | 7.5 |

Growth with array size, 60 to 480 pulsars (power-law index; square root = 0.50): independent 1.20 (own noise), 1.05 (100 ns); common 0.87, 0.68.

**How "common" is computed** (`job58b_partC.py`, function `detect`). For each candidate, SNR² = Σ over the two polarisations of sᵀ C⁻¹ s. C has, on the diagonal, each pulsar's timing noise plus the pulsar-term power of all other binaries at that frequency (independent between pulsars); and, between every pair of pulsars, the Earth-term power of all other binaries and of the faint background times the Hellings–Downs correlation for their separation (1 on the diagonal). s is the candidate's real antenna response in each pulsar for its sky position, normalised so that its sky average equals the machine's factor 0.2. With the off-diagonal terms set to zero it returns the independent count (third numeric column: within 3% of the machine's own).

**Which is right, and why.** The common treatment. The Earth term of every other binary is the same wave arriving at every pulsar; two pulsars see it with a known correlation, so adding pulsars does not average it away as it does timing noise. Only the differences between the candidate's response pattern across the array and the background's correlation pattern let the array tell them apart, and that improves with array size more slowly. The independent treatment is right only for the pulsar-term half. The common treatment here is still approximate: it uses the sky-averaged background per frequency, treats it as Gaussian and isotropic, and resampled arrays contain duplicated positions.

**Consequence for the detectable set elsewhere.** On the 135-pulsar array (between the 120 and 240 rows) the common count is about 1.7 per sky with own noise and 3.6 at 100 ns, against 5 and 10 by the independent definition used for every "detectable set" row in Part A and in Job 57. With three binaries known the fraction right is 0.026 (own noise) and 0.031 (100 ns) (Part A curve). The "twelve binaries known" rows do not depend on this.

### C.4 — one sentence for the paper

> A larger array does not make a known binary more useful for measuring a pulsar's distance — with twelve binaries known the fraction of pulsars recovered is the same from 60 to 480 pulsars — it only raises the number of binaries that can be detected, and that number grows more slowly once the background is treated as the common signal it is.

## Part D (steps 4–7) — Tsai, Jow & Pen on real distances and the real array

All numbers below come from `job58b_tjp_run.py` (GPU, env `sculpt`), which calls `job58a_tjp_like.run_pass` unchanged, and are tabulated by `job58b_tjp_summary.py` / `job58b_tjp_tables.py` (`crossing` as in Job 58a). Settings, unless stated: 10 nHz (wavelength 0.9716 pc, the frequency Job 58a used), chirp mass 1 Msun (no evolution), face-on source, psi = 0, expected (noise-free data) log-likelihood, other source parameters at truth, grid budget 10⁷ cells, 15 yr of weekly epochs. "Area" is the 90% credible sky area in deg². "SNR" is the whole-array timing signal-to-noise ratio, Earth plus pulsar terms, as in `job58a_tjp_like.h_for_snr`. "Islands" are 8-connected pieces of the 90% set. "÷10" and "÷1000" are the first N_dist on the run list at which the area is 10 or 1,000 times below its N_dist = 0 value. Medians and ranges are over 8 cases.

### Verdict on I5b

**"I5b: a few known distances are still not enough at Change 4 for orderings (i) and (ii)." — FALSE for (i), TRUE for (ii).**

| Change 4, real 135-pulsar array | SNR 10: N_dist for ÷10 | SNR 10: ÷1000 | SNR 20: ÷10 | SNR 20: ÷1000 |
|---|---|---|---|---|
| (i) best-timed first | 2 (2–5) | 25 (10–60; not reached for 1 of 8 sources) | 1 (1–2) | 4 (3–8) |
| (ii) nearest first | 60 (60 for all 8) | 80 (60–135; not reached for 1 of 8) | 16 (3–50) | 30 (25–60) |
| random order (reference) | 50 (30–80; not reached for 3 of 8) | not reached by N_dist = 80 for 5 of 8 | 16 (8–50) | 50 (30–80) |
| (iii) the 1–6 pulsars with sigma_d < lambda/(1 − cos xi) | area ÷2.8 (1–9.8) | — | area ÷6.1 (1–124) | — |

Entries: crossing of the median curve (range of the per-source crossings).

- (i): the real array's sensitivity is concentrated. For the 8 source positions the single strongest pulsar holds 36–64% of the whole array's pulsar-term SNR², the top three 58–76%, the top five 65–83% (`rho2_p` from `run_pass`). Five pulsars lead the best-timed list: J2241−5236 (23 ns per 14 days), J1713+0747 (33), J1909−3744 (51), J1744−1134 (86), J0437−4715 (88). Knowing the distance to the first one or two cuts the area tenfold. At SNR 20 four give a factor 1,000 and 12 reach the floor (1.7×10⁻⁵ deg², one island). At SNR 10 the first factor 10 still comes at 2, but the factor 1,000 needs 25 (10–60) and for one source is never reached (next bullet).
- A limit at SNR 10: for source 5 (RA 69.7°, Dec −43.4°) the area is still 36 deg² in 67,000 islands with all 135 distances known. J2241−5236 alone holds 23.7 of the array's pulsar-term SNR² of 37.3. One pulsar fixes the source to a set of rings; the other 134 together have pulsar-term SNR² 13.6, below the 18–26 that Job 58a found is needed to pick one fringe. At SNR 20 the same source reaches 1.3×10⁻⁵ deg².
- (ii): the nearest pulsars are not the well-timed ones. The first twelve by distance (88–344 pc) leave the area at 162 deg² (SNR 10) and 11 deg² (SNR 20) from 409 and 83. The only steps are at N_dist = 3 (J0437−4715 enters) and 16–25. At SNR 10 the ÷10 crossing is at 60 for every source: that is where the list reaches the kpc-distance best-timed pulsars (J2241−5236 is at 1,042 pc).
- Random order is as slow as (ii).

### Step 4 — Change 3: real distances

Set-up: the 100 isotropic pulsars of Job 58a step 3 (arrays with seeds 58000–58007, source at (π/2, 0), equal noise). Each pulsar's 300 pc is replaced by a distance drawn with replacement from the 135 `dist_pc` values of `ipta_array.csv` (`np.random.default_rng(58400 + seed).integers(0, 135, 100)`; median 1.29 kpc, range 88 pc–8.2 kpc, i.e. 90 to 8,400 wavelengths). The known set is the first N_dist pulsars (a random subset, as in 58a), or the nearest N_dist. The reference table is 58a's own output for the same 8 arrays (58a quoted 20 arrays and a finer N_dist list, hence 34/38 there against 40/40 here).

**Reference: Job 58a step 3, 100 pulsars all at 300 pc, the same 8 arrays (seeds 58000–58007)**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 390 (121–609) | 1 | 111 (52–181) | 1 |
| 1 | 388 (121–608) | 16 | 79 (47–157) | 23 |
| 2 | 379 (121–583) | 594 | 60 (30–91) | 542 |
| 4 | 350 (117–550) | 2280 | 27 (13–58) | 2455 |
| 8 | 261 (102–472) | 4404 | 4 (0.6–17) | 1333 |
| 12 | 223 (75–436) | 5362 | 0.52 (0.0071–12) | 294 |
| 16 | 188 (31–408) | 6098 | 0.0033 (0.0011–1.4) | 3 |
| 20 | 146 (13–406) | 6170 | 0.0013 (0.00088–0.47) | 1 |
| 25 | 104 (0.04–256) | 6456 | 0.001 (0.00075–0.0017) | 1 |
| 30 | 73 (0.0032–137) | 6010 | 0.00084 (0.00063–0.0016) | 1 |
| 40 | 0.0039 (0.0021–61) | 1 | 0.00059 (0.00049–0.00096) | 1 |
| 50 | 0.002 (0.0017–0.0037) | 1 | 0.00047 (0.0004–0.00073) | 1 |
| 100 | 0.00095 (0.00085–0.0013) | 1 | 0.00023 (0.00021–0.00031) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 40 (20–50) | | 7 (5–14) | |
| N_dist for area ÷1000 (median curve; range over cases) | 40 (25–50) | | 15 (11–25) | |

**Change 3: same 8 arrays, real distances, known set = random subset**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 354 (139–630) | 1 | 111 (45–174) | 1 |
| 1 | 341 (139–630) | 1259 | 63 (39–174) | 946 |
| 2 | 333 (139–589) | 11288 | 53 (22–82) | 11780 |
| 4 | 312 (133–548) | 35252 | 21 (14–48) | 69466 |
| 8 | 244 (111–454) | 74158 | 3.2 (0.9–13) | 27672 |
| 12 | 215 (85–405) | 74708 | 0.85 (0.051–8.9) | 7424 |
| 16 | 174 (45–363) | 84761 | 0.1 (4.5e-05–2.5) | 1340 |
| 20 | 136 (31–360) | 91940 | 6.7e-05 (2.9e-05–0.98) | 1 |
| 25 | 105 (14–209) | 95305 | 3.4e-05 (1.1e-05–0.0015) | 1 |
| 30 | 77 (6.9–92) | 99564 | 2.1e-05 (1.1e-05–3.4e-05) | 1 |
| 40 | 9.9 (8e-05–61) | 27748 | 1.3e-05 (7.9e-06–2e-05) | 1 |
| 50 | 7.7e-05 (3.6e-05–12) | 1 | 7.5e-06 (5.7e-06–1.7e-05) | 1 |
| 100 | 2e-05 (1.3e-05–2.3e-05) | 1 | 4.2e-06 (2.9e-06–5.2e-06) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 40 (25–40) | | 6 (5–14) | |
| N_dist for area ÷1000 (median curve; range over cases) | 50 (40–60) | | 16 (12–25) | |

**Change 3: same, nearest first**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 354 (139–630) | 1 | 111 (45–174) | 1 |
| 1 | 321 (127–617) | 6 | 76 (18–172) | 6 |
| 2 | 314 (115–616) | 70 | 43 (10–131) | 91 |
| 4 | 254 (108–609) | 614 | 8.6 (4.9–103) | 285 |
| 8 | 173 (79–349) | 3349 | 2.1 (0.06–17) | 325 |
| 12 | 124 (37–330) | 6186 | 0.042 (0.00089–9) | 74 |
| 16 | 95 (35–294) | 14206 | 0.0016 (0.0003–2.1) | 1 |
| 20 | 82 (29–233) | 15698 | 0.00045 (0.00023–0.00078) | 1 |
| 30 | 32 (3.6–95) | 17228 | 0.00017 (0.00012–0.00029) | 1 |
| 40 | 0.00057 (0.00041–26) | 1 | 9.3e-05 (5.3e-05–0.00013) | 1 |
| 50 | 0.00025 (0.00014–0.00041) | 1 | 5.7e-05 (3.3e-05–8.2e-05) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 30 (30–40) | | 4 (4–12) | |
| N_dist for area ÷1000 (median curve; range over cases) | 40 (40–50) | | 12 (8–20) | |

- Real distances change the threshold very little. ÷10 at N_dist = 40 (SNR 10) and 6 (SNR 20), against 40 and 7 at 300 pc. ÷1000 at 50 and 16, against 40 and 15.
- The rule from Job 58a holds: the known set's own pulsar-term SNR² at the ÷10 crossing is 18.8 [17.3, 22.0] (SNR 10) and 13.0 [10.5, 16.8] (SNR 20); at ÷1000 it is 26.7 [24.5, 28.0] and 31.9 [30.2, 40.7] (median [min, max] over the 8 arrays; whole array 50.8 and 203).
- What changes: the floor is 50 times lower (2.0×10⁻⁵ against 9.5×10⁻⁴ deg² at SNR 10 with all known), because the baselines are longer; and before the threshold the 90% set is cut into about ten times more islands (finer fringes).
- Nearest first helps a little (÷10 at 30 and 4), because near pulsars have coarse fringes that leave fewer false peaks.

### Step 5 — Change 4: the real 135-pulsar array

Set-up: positions, distances and noise of the 135 pulsars of `ipta_array.csv`. Noise per pulsar proportional to `s14_us` (identical to `job58b_common.load_array("own")`; checked equal), so each pulsar's share of SNR² is response²/s14². 47 pulsars have no measured noise and carry the median 0.387 µs; they sit together in the middle of the best-timed order, in table order. 8 source positions, isotropic, `np.random.default_rng(58500)`. Whole-array SNR 10 and 20 for each source. One pass per source and SNR serves all orderings on the same grid.

**Change 4, ordering (i): best-timed first (8 source positions)**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 409 (35–870) | 1 | 83 (11–246) | 1 |
| 1 | 83 (4–153) | 48082 | 8.1 (0.6–21) | 21354 |
| 2 | 19 (1.2–153) | 91512 | 0.83 (0.087–21) | 19346 |
| 3 | 6.4 (0.35–130) | 35966 | 0.13 (0.011–7.1) | 3516 |
| 4 | 4.4 (0.24–129) | 25724 | 0.036 (0.0024–6.9) | 994 |
| 5 | 2.3 (0.15–63) | 12546 | 0.012 (0.00058–1.6) | 300 |
| 6 | 1.3 (0.079–49) | 6877 | 0.0034 (5.8e-05–0.48) | 122 |
| 8 | 1.2 (0.05–42) | 6363 | 0.0015 (1.4e-05–0.17) | 55 |
| 10 | 0.97 (0.03–41) | 5102 | 0.00018 (1.1e-05–0.12) | 7 |
| 12 | 0.79 (0.019–39) | 4268 | 1.7e-05 (1.1e-05–0.071) | 1 |
| 16 | 0.56 (0.0015–39) | 3069 | 1.3e-05 (8.4e-06–0.028) | 1 |
| 20 | 0.43 (6.9e-05–38) | 2315 | 1.3e-05 (8.2e-06–0.0015) | 1 |
| 25 | 0.33 (5.5e-05–38) | 1800 | 1.2e-05 (8.1e-06–1.8e-05) | 1 |
| 30 | 0.25 (4e-05–37) | 1389 | 1.2e-05 (7.9e-06–1.5e-05) | 1 |
| 40 | 0.071 (3.4e-05–37) | 438 | 1.2e-05 (7.7e-06–1.4e-05) | 1 |
| 50 | 0.036 (3.3e-05–37) | 227 | 1.1e-05 (7.6e-06–1.4e-05) | 1 |
| 60 | 7.1e-05 (3.2e-05–36) | 1 | 1.1e-05 (7.4e-06–1.4e-05) | 1 |
| 80 | 4.3e-05 (2.9e-05–36) | 1 | 9.9e-06 (6.8e-06–1.4e-05) | 1 |
| 100 | 4e-05 (2.9e-05–36) | 1 | 9e-06 (6.5e-06–1.3e-05) | 1 |
| 135 | 3.9e-05 (2.7e-05–36) | 1 | 8.8e-06 (6.2e-06–1.3e-05) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 2 (2–5) | | 1 (1–2) | |
| N_dist for area ÷1000 (median curve; range over cases) | 25 (10–60, not reached in 1 of 8) | | 4 (3–8) | |

**Change 4, ordering (ii): nearest first**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 409 (35–870) | 1 | 83 (11–246) | 1 |
| 1 | 407 (35–870) | 1 | 80 (11–246) | 1 |
| 2 | 396 (34–862) | 6 | 55 (8.7–212) | 14 |
| 3 | 165 (21–422) | 125 | 12 (2.1–54) | 81 |
| 4 | 165 (21–422) | 126 | 12 (2.1–54) | 82 |
| 5 | 163 (21–422) | 168 | 12 (2.1–54) | 89 |
| 6 | 163 (21–422) | 196 | 11 (2.1–49) | 118 |
| 8 | 162 (21–421) | 365 | 11 (2.1–48) | 210 |
| 10 | 162 (21–421) | 384 | 11 (2–48) | 215 |
| 12 | 162 (21–421) | 382 | 11 (2–45) | 222 |
| 16 | 139 (15–420) | 1332 | 3.6 (0.38–43) | 623 |
| 20 | 136 (15–415) | 1645 | 2.1 (0.26–41) | 562 |
| 25 | 117 (14–414) | 5401 | 0.13 (0.0021–39) | 244 |
| 30 | 115 (14–414) | 5460 | 0.0038 (0.00093–39) | 7 |
| 40 | 92 (13–405) | 10364 | 0.00062 (0.00033–28) | 1 |
| 50 | 58 (11–382) | 15764 | 0.00032 (0.00019–14) | 1 |
| 60 | 0.43 (0.022–56) | 2492 | 3.1e-05 (1.4e-05–0.0013) | 1 |
| 80 | 0.00015 (6.5e-05–56) | 1 | 2.5e-05 (1.2e-05–5.7e-05) | 1 |
| 100 | 9.5e-05 (4.7e-05–48) | 1 | 2e-05 (1.1e-05–3.6e-05) | 1 |
| 135 | 3.9e-05 (2.7e-05–36) | 1 | 8.8e-06 (6.2e-06–1.3e-05) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 60 (60–60) | | 16 (3–50) | |
| N_dist for area ÷1000 (median curve; range over cases) | 80 (60–135, not reached in 1 of 8) | | 30 (25–60) | |

**Change 4, random order (reference)**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 409 (35–870) | 1 | 83 (11–246) | 1 |
| 1 | 409 (35–870) | 12 | 83 (11–245) | 23 |
| 2 | 409 (34–870) | 443 | 82 (6.7–245) | 705 |
| 4 | 339 (34–868) | 1494 | 46 (6.7–233) | 1792 |
| 8 | 295 (15–865) | 11572 | 13 (1–226) | 16038 |
| 16 | 233 (13–836) | 33780 | 6.7 (0.18–156) | 42376 |
| 30 | 106 (12–601) | 61052 | 1.3 (0.0052–36) | 15356 |
| 50 | 27 (4.5–248) | 42546 | 3.4e-05 (1.3e-05–1.6) | 1 |
| 80 | 2.7 (5.8e-05–215) | 12446 | 1.5e-05 (8.7e-06–2.5e-05) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 50 (30–80, not reached in 3 of 8) | | 16 (8–50) | |
| N_dist for area ÷1000 (median curve; range over cases) | not reached (80–80, not reached in 5 of 8) | | 50 (30–80) | |

**Change 4, largest pulsar-term SNR² first (reference: the best possible order)**

| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |
|---|---|---|---|---|
| 0 | 409 (35–870) | 1 | 83 (11–246) | 1 |
| 1 | 57 (4–153) | 76440 | 5.6 (0.6–21) | 25702 |
| 2 | 19 (1.1–75) | 58083 | 0.83 (0.078–4.9) | 10012 |
| 3 | 6.4 (0.35–64) | 28291 | 0.13 (0.011–1.7) | 3516 |
| 4 | 2.4 (0.18–49) | 13555 | 0.023 (0.0024–0.52) | 616 |
| 6 | 1.1 (0.079–41) | 5899 | 0.0016 (5.8e-05–0.16) | 44 |
| 8 | 0.78 (0.05–39) | 4292 | 4.9e-05 (1.4e-05–0.09) | 2 |
| 12 | 0.61 (0.013–38) | 3396 | 1.4e-05 (1.1e-05–0.033) | 1 |
| 16 | 0.41 (0.00028–38) | 2287 | 1.3e-05 (8.9e-06–0.0033) | 1 |
| 25 | 0.089 (4e-05–37) | 528 | 1.2e-05 (8e-06–1.5e-05) | 1 |
| 40 | 6.1e-05 (3.1e-05–36) | 1 | 1.1e-05 (7.2e-06–1.4e-05) | 1 |
| N_dist for area ÷10 (median curve; range over cases) | 2 (2–2) | | 1 (1–1) | |
| N_dist for area ÷1000 (median curve; range over cases) | 25 (8–40, not reached in 2 of 8) | | 4 (3–6) | |

**Ordering (iii): pulsars whose published sigma_d is below lambda/(1 − cos xi)**

Counts (`job58b_tjp_qual.py`, CPU, 20,000 isotropic source positions, rng 58700):

| N_qual | 1 | 2 | 3 | 4 | 5 | 6 | 7–10 |
|---|---|---|---|---|---|---|---|
| fraction of source positions | 24.4% | 38.5% | 17.2% | 10.7% | 5.1% | 1.8% | 2.4% |

Median 2, mean 2.5, maximum 10, never 0. J0437−4715 (sigma_d 0.11 pc) qualifies for every source position. J2222−0137 (0.97 pc) qualifies over 51% of the sky (xi < 90°), J1909−3744 (3.0 pc) over 16% (xi < 47.5°), J1744−1134 (3.7 pc) over 13%, J0030+0451 (5.4 pc) over 9%. Every other pulsar qualifies over less than 4% of the sky, only when the source is within about 22° of it.

Area with exactly those pulsars known (`job58b_tjp_run.run_c4`, label `iii`):

| source | RA, Dec [deg] | N_qual | SNR 10: area at N_dist = 0 → with them known [deg²] | factor | islands | their pulsar-term SNR² | SNR 20: area [deg²] | factor | islands | their pulsar-term SNR² |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 276.8, −38.7 | 5 | 156 → 16 | 9.8 | 3572 | 16.7 | 18.7 → 0.151 | 124 | 158 | 66.9 |
| 1 | 153.4, −46.1 | 3 | 464 → 183 | 2.5 | 306 | 4.3 | 106 → 18.7 | 5.7 | 134 | 17.0 |
| 2 | 232.7, +16.6 | 1 | 355 → 355 | 1.0 | 1 | 0.04 | 60 → 59.9 | 1.0 | 2 | 0.16 |
| 3 | 275.4, −79.8 | 3 | 34.8 → 5.9 | 5.9 | 1344 | 10.2 | 10.5 → 0.328 | 32 | 352 | 40.8 |
| 4 | 113.2, −5.7 | 1 | 487 → 162 | 3.0 | 171 | 6.0 | 111 → 17.2 | 6.5 | 88 | 23.9 |
| 5 | 69.7, −43.4 | 1 | 870 → 427 | 2.0 | 96 | 2.8 | 246 → 56 | 4.4 | 18 | 11.1 |
| 6 | 129.9, −28.4 | 2 | 857 → 358 | 2.4 | 653 | 4.5 | 229 → 41 | 5.6 | 434 | 17.8 |
| 7 | 273.6, −29.8 | 6 | 121 → 14.4 | 8.4 | 1231 | 14.1 | 23.5 → 0.282 | 83 | 145 | 56.2 |

Median factor 2.8 (range 1–9.8) at SNR 10 and 6.1 (1–124) at SNR 20. The set that qualifies today is J0437−4715 plus whatever lies near the source. The three largest gains (÷5.9–9.8 at SNR 10, ÷32–124 at SNR 20) are the three sources whose set includes J1909−3744 (sources 0, 3, 7), which happens for the 16% of the sky within 47.5° of it. It never gives a factor 1,000, and it leaves the area in many islands (up to 3,600).

### Step 6 — summary of the crossings

| Step | SNR 10: ÷10 | SNR 10: ÷1000 | SNR 20: ÷10 | SNR 20: ÷1000 |
|---|---|---|---|---|
| 58a step 3 (Change 2), 100 pulsars at 300 pc, same 8 arrays | 40 | 40 | 7 | 15 |
| Change 3, real distances, random subset | 40 | 50 | 6 | 16 |
| Change 3, nearest first | 30 | 40 | 4 | 12 |
| Change 4 (i) best-timed first | 2 | 25 | 1 | 4 |
| Change 4 (ii) nearest first | 60 | 80 | 16 | 30 |
| Change 4 random order | 50 | not reached (N_dist ≤ 80) | 16 | 50 |
| Change 4 best possible order (largest pulsar-term SNR² first) | 2 | 25 | 1 | 4 |

Best-timed first is within one list step of the best possible order.

### Step 7 — when are a few known distances enough?

A few known distances are enough when those few pulsars carry most of the array's pulsar-term signal, and when what they carry is enough to pick one fringe. In Tsai, Jow & Pen's construction both hold by fiat: the known-distance pulsars get a map of their own with full weight (0.73 dex of area per pulsar, saturating at about 10). Change 1 breaks it: in one map with true weights, 10 equal pulsars of 100 are 10% of the signal (0.09 dex per pulsar), and 10 of 4,800 are nothing. Change 2 turns the slow fall into a threshold: nothing happens until the known set's own pulsar-term SNR² reaches about 13–19 (area ÷10) and 18–32 (÷1000), which for equal pulsars is 6–40 of 100. Change 3, real distances, does not move that threshold; it only lowers the final floor about 50-fold and multiplies the islands. Change 4 restores "a few", but for a different reason than theirs: in the real array five pulsars hold 65–83% of the pulsar-term SNR², so the distances to the 1–2 best-timed pulsars give a factor 10 and, at SNR 20, 4 give a factor 1,000. The condition is on which pulsars, not on how many: the 12 nearest pulsars, or the 1–6 whose distances are good enough today, give a factor of 2–8 in the median case, and at SNR 10 one of eight sources is not localised even with every distance known, because a single pulsar holds most of the signal and the others cannot choose among its rings.


### Figure

`/home/mattm/projects/HSYMT/PAPER_figures/job58b_D_area_vs_ndist.png`, data `job58b_D_area_vs_ndist.csv` (one row per plotted point: series, SNR, N_dist, median, min, max area, islands; ordering (iii) one row per source). Made by `job58b_tjp_summary.py`. Two panels (SNR 10, 20): 58a step 3 on the same 8 arrays, Change 3 (random subset), Change 4 (i), (ii), random order, and ordering (iii) as one star per source. Lines are medians, bands the full range.

### Where the brief differs from the code or the results

- "Equidistant at a few to 160 wavelengths": Job 58a's Change 2 (step 3) put all pulsars at 300 pc = 309 wavelengths, not a few to 160. That is the reference used here.
- Job 58a quoted ÷10 at 34 and ÷1000 at 38 pulsars (SNR 10) from 20 arrays and a finer N_dist list. On the standard list and the 8 arrays rerun here the same files give 40 and 40 (SNR 20: 7 and 15, against 7 and 14).
- The threshold "pulsar-term SNR² of the known set ≈ 13–26" holds for equal pulsars (Changes 2, 3). In the real array it is not a sufficient statement: the signal has to be spread over several pulsars. With (i) the first pulsar alone already brings SNR² 7–41 (SNR 10) and gives ÷3–9, not ÷1000; and source 5 at SNR 10 is not localised with all 135 known.
- "Best-timed first" is not fully defined for the 47 pulsars that carry the median noise; they are tied (ranks about 45–91) and were taken in table order. This does not touch the first 40.
- The (iii) criterion admits poorly measured pulsars that happen to lie within about 22° of the source (e.g. J1012−4235, J1045−4509, J0900−3144, J1804−2717 in the 8 run sources). They qualify because their fringes are coarse there, and for the same reason they add little.

### What was run, wall time

| Step | Script | Env | Time |
|---|---|---|---|
| ordering (iii) counts | `job58b_tjp_qual.py` | `sculpt` python, CPU | 2 s |
| Change 4: 8 sources × 2 SNR, all orderings in one pass | `job58b_tjp_run.py c4 SNR 0,...,7` (`run_c4`) | `sculpt`, GPU under `flock gpu.lock` | 2–13 s per pass; 11 min wall including compilation and the shared lock |
| Change 3: 8 arrays × 2 SNR | `job58b_tjp_run.py c3 SNR 0,...,7` (`run_c3`) | same | 6–13 s per pass; 20 min wall including the lock |
| tables, figure, CSV | `job58b_tjp_summary.py`, `job58b_tjp_tables.py` | `sculpt` python, CPU | 10 s |
| coarse-grid check | `job58b_tjp_run.py {c4 SNR 0,1; c3 SNR 0} 2e5` | CPU (`JAX_PLATFORMS=cpu`) | 14–26 s per pass |

Session wall time 22:59–00:25, about 86 min. 46 min of it was waiting for the earlier GPU job (`CHAIN_C_DONE` appeared at 23:45). GPU chain 23:45–00:16.

### Verified / not verified

Verified:
- The re-implemented array loader equals `job58b_common.load_array("own")` (`s14_us`, `dist_pc`; `np.allclose`).
- The truth is inside the 90% set in every case (`truth_in` = 1 for all 32 passes and all cases).
- Change 3 reproduces Job 58a where it must: same arrays, same crossing rule, thresholds within one list step.
- Grid dependence of the areas: 6 passes repeated with 50 times fewer cells (grid step 7 times coarser, budget 2×10⁵ against 10⁷). For areas above 0.01 deg² the median ratio coarse/fine is 0.75–1.03 per ordering; the worst single point is 0.25 (Change 4, (i), SNR 10, source 1, in the steep part) and 1.8 (SNR 20, source 1). All 20 ÷10 crossings are identical on the two grids. 17 of 20 ÷1000 crossings are identical; the three that move are all at SNR 10: (i) source 1, 10 against 12, and the best-possible order, 12 against 8 and 6 against 12.

Not verified:
- **Island counts are lower bounds and depend on the grid.** At kpc distances the finest fringes are 0.6–4 grid steps wide (Change 4 at SNR 10: 4 steps for N_dist ≤ 5, 1.3 for 6–12, 0.6 beyond; SNR 20: 10, 4, 1.6). The coarse-grid repeat gives up to 40 times fewer islands. Counts above about 10⁴ should be read as "tens of thousands or more".
- A finer grid (4×10⁷ cells) was queued for four passes but did not get the GPU lock before the deadline; it was stopped and not run.
- Source 5 at SNR 10 staying at 36 deg² with all distances known rests on a grid that under-resolves the fringes (0.018° step). The area agrees with the SNR² argument but was not repeated on a finer grid.
- Source 7 at SNR 10 ran on a coarser grid than the others (0.052° step, 2.4×10⁶ cells), because its 99.9% region wraps the sky and the bounding-box rule of `run_pass` sets the step.
- Change 1 (the one-map construction, `run_map`) was not rerun with real distances or the real array. Steps 4–5 were done on the likelihood (Change 2) only.
- Expected likelihood only: no noise realisations; frequency, amplitude, inclination and polarisation fixed at truth; face-on source only; one frequency (10 nHz).
- Known distances are exact. For ordering (iii) the qualifying pulsars are treated as exactly known, which is optimistic for those just under the criterion.
- Noise is white only, with every pulsar given the same 15 yr span; the pulsars' real spans and red noise are not used.
- 8 source positions and 8 arrays: medians carry that sampling error; ranges are full ranges.

## Part E (steps 2-5) — Taylor's Fisher argument on the real array, with a sky

### What was run

All CPU, env `sculpt` (holodeck average: default python). No GPU process was started. Wall time about 30 min (22:59-23:28); compute: Fisher 50 s per frequency, likelihood 20-270 s per source.

- `job58b_taylor_fisher.py F_NHZ [avg]` — Fisher sky area. Imports `res_parts`, `sky_fisher`, `area_sr` of `job58a_taylor_fisher.py` unchanged. Array = the 135 pulsars of `ipta_array.csv` (positions, `dist_pc`, sigma_L,a = factor x `sigma_d_pc`, white noise `s14_us` per 14-day epoch, 14-day cadence). 12 random sources (`sources()`, seed 5802: position, inclination, polarisation angle, phase all random), array SNR 10 (Earth + pulsar terms). Factor grid 10^4 to 10^-7 in steps of 0.25 dex, plus "no distance prior" (plateau) and "distances exact" (floor). Runs: 5, 10, 20 nHz x spans 45 and 15 yr x redshifted chirp mass 3e9 and 1e9 Msun. Check: the 58a anchor through the new code path gives 361.7 / 4.185 / 4.777e-5 deg^2 (58a: 362 / 4.19 / 4.78e-5).
- `job58b_taylor_holo.py` — average of the 200 holodeck skies. `job58b_taylor_post.py` — tables (`job58b_logs/taylor_post.log`, `job58b_data/taylor_post.json`).
- `job58b_taylor_like.py SRC BUDGET [sky]` — step 4; `job58a_tjp_like.run_pass` unchanged, on CPU. `job58b_taylor_likepost.py TAG` — its tables (`job58b_logs/taylor_likepost.log`).
- `job58b_taylor_fig.py` — figure.

Areas are Taylor's definition, 2 pi sin(theta) sqrt(det C), in deg^2, unless "90%" is written (90% area = 2.303 x Taylor's). Entries are median [min, max] over sources. lambda_GW = 0.97 pc at 10 nHz. Median sigma_d of the array = 232 pc; "median sigma_L" = factor x 232 pc.

**How the sky enters (step 3).** The unmodelled sky is treated as extra noise in each pulsar, independent between pulsars. The Earth-term part of the signal is weighted with sigma_E^2 = s14^2 + S(f)/(2 dt), the pulsar-term part with sigma_P^2 = s14^2 + S(f_P,a)/(2 dt), where S(f) = hc^2/(12 pi^2 f^3), dt = 14 d, hc = 3.07e-15 (f yr)^(-2/3), and f_P,a is that pulsar's retarded frequency. Equivalent white noise of the sky per 14-day epoch: 1.75 us at 5 nHz, 0.39 us at 10 nHz, 0.087 us at 20 nHz (the median pulsar's own noise is 0.387 us). f_P/f over all pulsars and sources at 10 nHz: 0.45-1.00, median 0.84 (3e9 Msun); 0.75-1.00, median 0.97 (1e9 Msun). Two readings are given, because "add the sky" changes the SNR:
- **same source**: the amplitude that gave SNR 10 without the sky is kept. The SNR falls to 2.95 [2.3, 5.2] at 10 nHz, 1.03 [0.83, 1.8] at 5 nHz, 5.0 [4.1, 7.5] at 20 nHz (3e9 Msun, 45 yr).
- **SNR 10 restored**: the amplitude is raised until the SNR against noise + sky is 10 again.

**Power law against the direct average** (`job58b_taylor_holo.py`, 200 realisations, discrete sources after the upper-limit cut + sea, 30-yr bins): ratio of mean hc^2 to the power law = 1.09 at 5 nHz, 0.89 at 10 nHz (0.94 averaged over +-20% in f), 0.79 at 20 nHz (0.73 averaged). Holodeck's own 45-yr-bin numbers without the cut: 1.13, 1.06, 1.16. So the power law is within 27% in power (13% in noise amplitude). Rerunning 10 nHz with the direct average instead of the power law (`taylor_fisher_f10_avg.npz`) changes no number below by more than 3%.

### Step 2 and 3 — Fisher area against the common factor (10 nHz, 45 yr, 3e9 Msun, 12 sources)

"Phased" = pulsars with pulsar-term phase uncertainty 2 pi f_P (1 - cos xi) factor sigma_d / c below 1 rad.

| factor | median sigma_L [pc] | pulsars phased | no sky, phases linked | sky, same source, linked | sky, SNR 10 restored, linked | no sky, phases free | sky, same source, phases free | sky, SNR 10, phases free |
|---|---|---|---|---|---|---|---|---|
| no prior | — | 0 | 360 [45, 550] | 1270 [280, 5100] | 124 [51, 260] | 395 [52, 620] | 1400 [290, 5700] | 137 [56, 290] |
| 1e3 | 2.3e5 | 0 | 343 [44, 500] | 1250 [280, 2000] | 124 [51, 210] | 393 | 1400 | 137 |
| 100 | 2.3e4 | 0 | 95 [20, 280] | 164 [72, 560] | 65 [24, 110] | 367 | 1280 | 135 |
| 10 | 2320 | 0 [0, 1] | 3.8 [1.1, 10] | 7.4 [1.8, 15] | 3.7 [1.1, 10] | 204 | 700 | 106 |
| 1 | 232 | 1 [0, 1] | 0.20 [0.030, 0.30] | 0.38 [0.092, 0.66] | 0.17 [0.028, 0.32] | 120 [33, 240] | 550 [180, 1600] | 64 [35, 87] |
| 0.1 | 23 | 2 [2, 4] | 7.8e-3 [2.6e-3, 1.4e-2] | 1.35e-2 [1.0e-2, 3.0e-2] | 7.4e-3 [3.2e-3, 1.2e-2] | 112 [31, 220] | 548 | 61 |
| 0.01 | 2.3 | 13 [9, 20] | 4.0e-4 [2.5e-4, 7.8e-4] | 9.3e-4 [6.6e-4, 1.7e-3] | 3.6e-4 [2.3e-4, 4.7e-4] | 112 | 548 | 61 |
| 1e-3 | 0.23 | 62 [55, 76] | 5.8e-5 [4.1e-5, 1.2e-4] | 3.0e-4 [1.6e-4, 5.6e-4] | 4.3e-5 [3.1e-5, 5.8e-5] | 112 | 548 | 61 |
| 1e-4 | 0.023 | 135 | 4.2e-5 [2.4e-5, 6.6e-5] | 2.8e-4 [1.3e-4, 5.3e-4] | 2.7e-5 [2.2e-5, 3.8e-5] | 112 | 548 | 61 |
| exact | 0 | 135 | 4.05e-5 [2.2e-5, 6.3e-5] | 2.77e-4 [1.3e-4, 5.3e-4] | 2.69e-5 [2.2e-5, 3.8e-5] | 112 [31, 220] | 548 [180, 1600] | 61 [34, 80] |

(`job58b_taylor_post.py`, key `f10_T45_mc3e+09`. Half-decade rows and both area definitions are in the CSV.)

**Without the sky (step 2):**
- The area falls by 7 decades, from 360 to 4.05e-5 deg^2. The fall is already three decades deep at factor 1 (0.20 deg^2), with one pulsar phased.
- **Start of the fall** (area = half the plateau): factor 107 [50, 500]. That is where the best-measured pulsars reach sigma_L ~ 0.1-1 of their distance (J0437-4715 has sigma_d/d = 7e-4, J1909-3744 2.6e-3, J2222-0137 3.6e-3; the median pulsar 0.20). The range 1 to 1e-4 asked for in the brief does not contain the start; the grid was extended to 1e4.
- **Floor reached** (area = twice the floor): factor 1.3e-3 [8e-4, 3e-3], median sigma_L 0.31 pc = 0.32 lambda. 62 of 135 pulsars are phased there.
- **Slope**: 1.40 [0.99, 1.5] between factor 1 and 0.03; never steeper than 1.69 [1.6, 1.8]. Not 2: the pulsars have very different sigma_d and noise, so they leave the sigma_L^2 regime one after another.
- **Phases free** (the present search method): 395 deg^2 with no distance information, 112 deg^2 [31, 220] at every factor below 0.3. Distances do not help beyond a factor 3.5. That factor 3.5 is not phase information: a known distance fixes the pulsar-term frequency of an evolving source. With 1e9 Msun it is 571 -> 484 deg^2; at 5 nHz 293 -> 269 deg^2; with a 15-yr span 561 -> 371 deg^2.
- The pulsar-term SNR is carried by few pulsars: effective number 4.8 [1.9, 17] of 135. J2241-5236 or J1713+0747 holds 20-64% of the pulsar-term SNR^2, depending on the source position.

**With the sky (step 3):**
- **Same source.** Between factor 100 and 0.03 the area is larger by 1.7-2.0 (per-source range 1.3-4.8). To get back the no-sky area the factor must be smaller by 0.16-0.25 dex in the median, i.e. sigma_L 1.4-1.8 times smaller (worst source 0.6 dex = 4 times). Below factor 0.01 the loss cannot be bought back with distances: the floor is 7.6 [5.4, 9.8] times higher (2.8e-4 against 4.05e-5 deg^2) and is reached earlier, at factor 5.5e-3 instead of 1.3e-3. The plateau is 3.5 times higher (1270 against 360 deg^2).
- **SNR 10 restored.** No delay: area ratio 0.84-1.01 between factor 10 and 0.01, shift below 0.07 dex; the floor is 0.69 [0.43, 1.7] of the no-sky floor (the sky evens out the noise between pulsars, so more pulsars share the SNR: effective number 34-66 instead of 2.4-17).
- **Phases free.** Same source: 550 deg^2 at every factor below 1 (plateau 1400). SNR 10 restored: 61 deg^2 (plateau 137). The sky does not change the conclusion that distances do not help without the phase link.

**Other frequencies, spans and chirp masses** (no sky, linked: plateau / factor 1 / factor 0.01 / floor in deg^2; then the sky with the same source):

| case | plateau | factor 1 | factor 0.01 | floor | start (factor) | floor reached (factor) | slope 1-0.03 | SNR with sky | area ratio at factor 1 | floor ratio | shift at factor 10 / 1 / 0.1 [dex] (worst source) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 nHz, 45 yr, 3e9 | 360 | 0.20 | 4.0e-4 | 4.05e-5 | 107 | 1.3e-3 | 1.40 | 2.95 | 1.94 | 7.6 | 0.16 / 0.18 / 0.20 (0.60) |
| 10 nHz, 45 yr, 1e9 | 534 | 0.19 | 3.7e-4 | 3.1e-5 | 136 | 9.7e-4 | 1.38 | 3.12 | 1.93 | 4.6 | 0.14 / 0.19 / 0.18 (0.59) |
| 10 nHz, 15 yr, 3e9 | 514 | 0.27 | 4.0e-4 | 3.7e-5 | 102 | 1.4e-3 | 1.51 | 2.97 | 1.43 | 7.5 | 0.18 / 0.10 / 0.21 (0.52) |
| 10 nHz, 15 yr, 1e9 | 787 | 0.26 | 3.8e-4 | 3.9e-5 | 156 | 1.1e-3 | 1.48 | 2.88 | 1.54 | 4.6 | 0.16 / 0.12 / 0.16 (0.57) |
| 5 nHz, 45 yr, 3e9 | 281 | 0.29 | 6.2e-4 | 9.1e-5 | 114 | 2.1e-3 | 1.33 | 1.03 | 4.35 | 55 | 0.45 / 0.47 / 0.65 (1.03) |
| 5 nHz, 45 yr, 1e9 | 435 | 0.28 | 6.7e-4 | 1.0e-4 | 128 | 2.1e-3 | 1.34 | 1.11 | 4.40 | 43 | 0.46 / 0.46 / 0.69 (1.30) |
| 5 nHz, 15 yr, 3e9 | 353 | 0.32 | 6.0e-4 | 1.1e-4 | 114 | 2.1e-3 | 1.39 | 1.04 | 3.81 | 54 | 0.30 / 0.41 / 0.65 (1.02) |
| 20 nHz, 45 yr, 3e9 | 292 | 0.12 | 2.7e-4 | 1.85e-5 | 100 | 1.1e-3 | 1.39 | 5.00 | 1.47 | 3.1 | 0.04 / 0.11 / 0.07 (0.34) |
| 20 nHz, 45 yr, 1e9 | 283 | 0.11 | 2.3e-4 | 1.0e-5 | 97 | 6.6e-4 | 1.37 | 5.63 | 1.33 | 1.9 | 0.02 / 0.09 / 0.04 (0.31) |
| 20 nHz, 15 yr, 3e9 | 280 | 0.22 | 2.7e-4 | 1.85e-5 | 108 | 1.1e-3 | 1.55 | 4.99 | 1.22 | 3.1 | 0.08 / 0.05 / 0.07 (0.29) |

- **Span.** It enters the code (number of epochs and frequency resolution) but hardly the result, because the SNR is fixed at 10: the fall, slope and floor change by less than 35% between 45 and 15 yr. What does change is the plateau (360 -> 514 deg^2) and the phases-free area with known distances (112 -> 371 deg^2 at 10 nHz, 3e9 Msun), both of which depend on telling the Earth-term and pulsar-term frequencies apart.
- **Chirp mass.** 3e9 against 1e9 Msun: floor 4.05e-5 against 3.1e-5 deg^2, plateau 360 against 534 deg^2, floor ratio with the sky 7.6 against 4.6 (heavier sources have pulsar terms at lower frequency, where the sky is louder).
- **5 nHz.** A source at SNR 10 against white noise alone is at SNR 1 once the sky is in. The "same source" column there is a formal number for an undetectable source.

### Step 4 — where Fisher stops being true

Set-up (`job58b_taylor_like.py`): real array, 10 nHz, 3e9 Msun, 45 yr, SNR 10, sources 0-7 of the 12. Likelihood = `run_pass` (Job 54 measure b): expected log-likelihood on the sky, the six other source parameters at truth, phased pulsars coherent with exact distance, unphased pulsars with the pulsar-term phase marginalised. Phased = phase uncertainty below 1 rad at that factor, i.e. factor x sigma_d < lambda_P / [2 pi (1 - cos xi)]. All areas in this table are 90% areas. "Fisher (Taylor)" = linked, Gaussian prior factor x sigma_d, other parameters fixed (like-for-like with the likelihood; the marginal Fisher is 1.2-2 times larger). "Fisher (same model)" = the likelihood's own model linearised (phased exact, unphased free phase).

**No sky** (grid budget 5e6 cells; factors 1, 0.1, 0.01, 1e-3, 1e-4 repeated at 2e7 cells: areas agree to 1%):

| factor | pulsars phased | pulsar-term SNR in the phased set | Fisher (Taylor) 90% [deg^2] | Fisher (same model) 90% | likelihood 90% [deg^2] | likelihood / Fisher (Taylor) | islands | sources within 2x of Fisher |
|---|---|---|---|---|---|---|---|---|
| 1 | 1 [0, 1] | 1.5 [0, 1.9] | 0.12 [0.056, 0.30] | 2.0 [0.5, 100] | 100 [27, 170] | 650 [210, 2100] | 35 [1, 71] | 0 of 8 |
| 0.1 | 2.5 [2, 4] | 1.7 [0.6, 6.2] | 7.5e-3 [1.9e-3, 1.5e-2] | 0.057 [8.6e-4, 2.7] | 63 [0.96, 170] | 1.2e4 [510, 2.2e4] | 350 [9, 1.5e4] | 0 |
| 0.01 | 13.5 [11, 20] | 4.9 [3.0, 6.8] | 6.1e-4 [3.0e-4, 8.0e-4] | 4.5e-4 [2.3e-4, 1.1e-3] | 8.3 [0.14, 44] | 1.6e4 [400, 6.6e4] | 1.4e4 [420, 3.7e4] | 0 |
| 3.16e-3 | 28 [25, 46] | 6.3 [4.7, 7.1] | 1.9e-4 [1.1e-4, 2.3e-4] | 2.4e-4 [8.2e-5, 3.8e-4] | 3.1 [3.8e-4, 8.0] | 1.6e4 [2.3, 6.1e4] | 9500 [1, 1.8e4] | 0 |
| 1.78e-3 | 41.5 [40, 63] | 6.4 [5.9, 7.2] | 1.3e-4 [8.0e-5, 1.5e-4] | 1.5e-4 [7.6e-5, 3.1e-4] | 0.32 [1.6e-4, 7.5] | 4000 [1.5, 5.1e4] | 2600 [1, 1.7e4] | 2 |
| 1e-3 | 62.5 [55, 76] | 6.7 [6.1, 7.3] | 8.6e-5 [6.1e-5, 1.1e-4] | 1.2e-4 [6.8e-5, 1.9e-4] | 0.080 [8.2e-5, 6.9] | 1300 [1.3, 6.0e4] | 680 [1, 1.3e4] | 4 |
| 3.16e-4 | 116 [100, 125] | 7.0 [6.5, 7.6] | 5.6e-5 [4.4e-5, 7.9e-5] | 6.4e-5 [4.5e-5, 7.4e-5] | 8.1e-5 [5.0e-5, 3.0] | 1.25 [1.1, 3.8e4] | 1 [1, 9500] | 5 |
| 1e-4 | 135 | 7.2 [6.9, 7.6] | 4.9e-5 [3.9e-5, 6.6e-5] | 4.5e-5 [3.8e-5, 6.5e-5] | 6.3e-5 [4.1e-5, 2.7] | 1.14 [0.92, 4.3e4] | 1 [1, 8800] | 6 |

No pulsar phased: likelihood 150 [52, 300] deg^2, Fisher (same model) 118, ratio 1.4 [1.1, 2.3]. The truth is inside the 90% region in every case.

**Sky in, SNR 10 restored** (2e6 cells; one noise level per pulsar, the Earth-term-frequency value, because `run_pass` has one):

| factor | pulsars phased | pulsar-term SNR in the phased set | Fisher (Taylor) 90% | likelihood 90% [deg^2] | likelihood / Fisher (Taylor) | islands | sources within 2x |
|---|---|---|---|---|---|---|---|
| 1 | 1 [0, 1] | 0.9 [0, 1.3] | 0.14 [0.061, 0.41] | 130 [60, 250] | 1100 [190, 2900] | 15 [1, 44] | 0 of 8 |
| 0.1 | 2.5 [2, 4] | 1.4 [0.6, 2.2] | 8.3e-3 | 86 [38, 200] | 8800 [4700, 3.6e4] | 1300 [30, 6200] | 0 |
| 0.01 | 13.5 [11, 20] | 3.3 [2.9, 3.7] | 6.7e-4 | 30 [4.7, 70] | 5.2e4 [5400, 9.3e4] | 9100 [1600, 2.8e4] | 0 |
| 3.16e-3 | 28 [25, 46] | 4.5 [4.1, 5.1] | 1.8e-4 | 0.022 [2.7e-4, 15] | 91 [2.0, 7.9e4] | 55 [1, 1.5e4] | 0 (3 within 3x) |
| 1.78e-3 | 41.5 [40, 63] | 5.2 [4.9, 5.8] | 9.7e-5 | 2.5e-4 [1.0e-4, 3.4e-4] | 2.2 [1.4, 3.1] | 1 [1, 1] | 3 (7 within 3x) |
| 1e-3 | 62.5 [55, 76] | 5.9 [5.7, 6.2] | 5.7e-5 | 9.8e-5 [6.0e-5, 1.7e-4] | 1.8 [1.2, 2.0] | 1 | 8 |
| 1e-4 | 135 | 7.1 [6.9, 7.4] | 3.0e-5 | 3.1e-5 [2.6e-5, 4.7e-5] | 1.04 [1.0, 1.1] | 1 | 8 |

What this shows:
- **At the three factors of the brief:** factor 1 — Fisher too small by 650 (210-2100); factor 0.01 — by 1.6e4 (400-6.6e4); factor 1e-4 — agreement (1.14) in 6 of 8 sources. Job 54's "1e2 to 1e6" is confirmed at the low end and the middle: 2e2 to 7e4 here.
- **The Fisher area is at its worst in the middle of the fall**, not at its start: the ratio peaks at factor 0.03-0.003 (5-30 pulsars phased), where the likelihood has 1e4 islands.
- **No sky: the likelihood joins Fisher late and not always.** Per source, the factor from which the ratio stays below 2 is 1.78e-3 (40 phased), 1e-3 (71), never, never (2.1 at 135), 1e-4 (135), 1.78e-3 (40), 3.16e-4 (125), 1e-3 (58). In the source that never joins, J2241-5236 alone holds 64% of the pulsar-term SNR^2 (effective number of pulsars 2.4); with every distance exact its likelihood still has 2e4 islands and a 90% area of 2.7 deg^2 against 6e-5.
- **Sky in at SNR 10: the likelihood joins at 40-71 phased** in all 8 sources (factor 1e-3 to 1.8e-3), because the sky makes the pulsars more equal. In both cases the join happens when the phased set holds pulsar-term SNR of about 5.2-6 out of 7.1, and the SNR is not concentrated in one pulsar.
- The likelihood's own linearisation ("same model") fails in the same way (ratio 1e3-4e4 in the middle), so the failure is the many peaks, not Taylor's Gaussian distance prior.
- Likelihood area against factor is nearly flat down to factor 0.03 (100 -> 51 deg^2) while Fisher falls by 60. The first 5 phased pulsars buy almost nothing.

### Step 5 — what the Fisher argument promises, and what survives

The Fisher argument promises that every improvement in pulsar distances pays: on the real array the area falls from 360 deg^2 with no distance information to 0.2 deg^2 with today's distances, as the 1.4 power of the distance errors from there down, and reaches 4e-5 deg^2 once the errors are 800 times smaller than today (median 0.3 pc). An average sky does little to this curve. For the same source it costs a factor 2 in area, or a factor 1.6 in distance error, on the falling part and a factor 8 at the floor at 10 nHz (3 at 20 nHz, 55 at 5 nHz, where the source is no longer detectable); at fixed SNR it costs nothing. What does not survive is the curve itself above the floor. The likelihood area at today's distances is 100 deg^2, not 0.2; it stays between 50 and 100 deg^2 until the errors are 30 times smaller, and it is 1e4 times the Fisher area when they are 100 times smaller, because the sky posterior is then some 1e4 separate peaks. Fisher and likelihood agree only at the two ends: with no phase information (within 1.4) and once 40-76 of the 135 pulsars are phased (errors 600-1000 times smaller than today) — and with the present noise levels, where one or two pulsars carry most of the pulsar-term signal, not even then for 2-4 of 8 source positions. With pulsar-term phases left free, as in present searches, distances give at most a factor 3.5 (112 deg^2), with or without the sky. So the promise that survives a realistic sky is the floor and the condition for reaching it, not the power law on the way there.

### Verdict on I6

*"With the sky in, the fall of Fisher area with sigma_L is delayed by less than a factor of 10 in sigma_L, but the likelihood area does not follow Fisher until most of the array is phased."*

| part | deciding numbers | verdict |
|---|---|---|
| delay below 10 | same source, 10 nHz: 1.4-1.8 in the median, 4 for the worst of 12 sources; 20 nHz: 1.1-1.3 (worst 2.2); 5 nHz: 2.0-4.9 in the median, worst source 11-20. SNR 10 restored: below 1.2 at all three frequencies. The fall is not so much delayed as cut short: the floor is 7.6 (10 nHz), 3.1 (20 nHz), 55 (5 nHz) times higher. | **Holds** at 10 and 20 nHz and in the median at 5 nHz; fails for the worst source positions at 5 nHz. |
| likelihood does not follow until most are phased | no sky: 0 of 8 sources within 2x of Fisher at 28 phased or fewer, 2 at 40-63, 4 at 55-76, 5 at 100-125, 6 at 135. Sky in at SNR 10: 0 at 25-46, 3 at 40-63, 8 at 55-76. Before that Fisher is too small by 2e2 to 7e4. | **Holds.** "Most" is 40-76 of 135 when the signal is spread over many pulsars, and all 135 or never when one pulsar dominates. |

### Where the brief had it wrong

- "The area falls as sigma_L^2 once sigma_L is below lambda/(1 - cos xi)": on the real array the fall starts at factor ~100 (sigma_L of order the distance, for the best pulsars), the slope is 1.4 not 2, and sigma_L ~ 0.3 lambda (median) is where the fall ends. Same finding as 58a.
- "Factor from 1 down to 1e-4" misses the start of the fall by two decades.
- "Each [Earth-term and pulsar-term part of the sky] is half of the total timing power": true of the sky, but for the noise seen by one pulsar at one frequency both halves count, so the full S(f) was added at f and the full S(f_P) at f_P. Using half would lower the sky noise by 1.41.
- "A spectrum 1.07-1.26 x the power law at 2-10 nHz": the direct average of the cut population gives 1.09 at 5 nHz and 0.89-0.94 at 10 nHz, 0.73-0.79 at 20 nHz.
- "Fisher too small by 1e2 to 1e6": 2e2 to 7e4 here; 1e6 was not reached.
- Job 54's expectation that all-phased Fisher and likelihood agree within 2 does not hold for every source on this array without the sky: one of 8 is off by 2.1, one by 4e4.

### Figure

`/home/mattm/projects/HSYMT/PAPER_figures/job58b_E_fisher_area.png` (+ `.pdf`), data `job58b_E_fisher_area.csv` (exactly the plotted points: median, min, max, number of sources). Fisher area against the common factor (top axis: median sigma_L) at 10 nHz, 45 yr, 3e9 Msun: no sky, sky with the same source, sky with SNR 10 restored, each phase-linked; no sky and sky with phases free; Fisher floors; likelihood 90% areas divided by 2.30, without the sky and with it at SNR 10. The likelihood points hold the other source parameters fixed, so at the floor they sit 1.2-2 below the (marginal) Fisher curves.

### Not verified

- The sky is noise independent between pulsars. Its Earth-term half is in truth common to all pulsars; a fit that models the common process would lose less. Not run.
- The sky is the average over 200 realisations. No single realisation, no loud individual interferer at the source frequency.
- "Same source" with the sky in the likelihood (SNR 3) was not run; only SNR 10 restored. The likelihood with the sky uses one noise level per pulsar (at the Earth-term frequency), not separate levels for the two terms.
- Step 4 is at 10 nHz, 45 yr, 3e9 Msun only, 8 sources, expected (noiseless) likelihood, other source parameters at truth, phased = exact distance and unphased = no phase information (no intermediate prior width). Pulsars with phase uncertainty between 1 rad and 2 pi are counted as unphased.
- Island counts are not converged where there are thousands (8983 against 7083 for one source between 2e7 and 2e6 cells); the 90% areas are (within 1%). The sky-in likelihood ran at 2e6 cells only.
- No timing-model fit, no red noise in the pulsars, 47 pulsars carry the median white noise (as in Part A).
- 12 sources for Fisher, 8 for the likelihood; one seed.
- Taylor's paper was not re-read for this part; the comparison is with the 58a reproduction.

### Files

Code (work dir): `job58b_taylor_holo.py`, `job58b_taylor_fisher.py`, `job58b_taylor_post.py`, `job58b_taylor_like.py`, `job58b_taylor_likepost.py`, `job58b_taylor_fig.py`.
Data (`job58b_data/`): `taylor_holo_sky.json`, `taylor_fisher_f5.npz`, `taylor_fisher_f10.npz`, `taylor_fisher_f20.npz`, `taylor_fisher_f10_avg.npz`, `taylor_post.json`, `taylor_like_src{0-7}_b2e+07.npz`, `taylor_like_src{0-7}_b5e+06_fine.npz`, `taylor_like_src{0-7}_sky_b2e+06.npz`, `taylor_like_src{0-7}_sky_b2e+06_fine.npz`, `taylor_like_src0_b2e+06.npz`, `taylor_like_src4_b2e+06.npz`, `taylor_likepost_*.json`, `PARTE_DRAFT.md`.
Logs (`job58b_logs/`): `taylor_holo.log`, `taylor_fisher_f*.log`, `taylor_post.log`, `taylor_like_{A,B,sky,fine,sky_fine}.log`, `taylor_likepost.log`.
Figure: `PAPER_figures/job58b_E_fisher_area.{png,pdf,csv}`.
Nothing committed or staged; no existing file edited.

## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| I1 | Three pulsars at or below 3 pc unless a par file adds one; median above 100 pc | Three; none added; median 232 pc | **Holds** |
| I2 | Twelve known, 45 yr: 5–20% right; certified set almost entirely K < 3 | 7.4% (own noise), 13.2% (100 ns), 200 skies. Certified with K < 3: 94% (own), 53% (100 ns) | **First half holds; second half holds with own noise only** |
| I4 | Fraction right does not change with array size (within 0.02); detectable binaries grow slower than √N with a common background | Twelve known: spread 0.007 (own), 0.005 (100 ns). Common-background index 0.87 (own), 0.68 (100 ns) | **First half holds; second half wrong** (slower than the independent count, faster than √N) |
| I5b | A few known distances still not enough at Change 4 for orderings (i) and (ii) | (i) best-timed first: area ÷10 at 2 pulsars (SNR 10), 1 (SNR 20); ÷1000 at 25 and 4. (ii) nearest first: ÷10 at 60 and 16 | **Wrong for (i), holds for (ii)** |
| I6 | With the sky in, the Fisher fall is delayed by less than ×10 in σ_L; the likelihood does not follow Fisher until most of the array is phased | Delay ×1.4–1.8 at 10 nHz (median; worst source ×4), up to ×11–20 for the worst sources at 5 nHz. Likelihood within ×2 of Fisher for 0 of 8 sources below 28 pulsars phased; all 8 only at 55–76 (sky in) | **Holds** (fails for the worst source positions at 5 nHz) |

## Time each part took

Part A: A1 about 1 h; A2 25 min; first pass 29 min on the GPU; second pass 59 min wall (sharing the GPU with Part D). Part C: 47 min on the GPU (8 runs of 40 skies), analysis 4 min. Part D: 86 min wall, 46 of them waiting for the GPU. Part E: 30 min, CPU only.

## Limits

- Own noise is white, averaged from the par files' rms; 47 pulsars carry the median; no red noise.
- The machine has no antenna pattern in the distance fit; the common-background detectable count (C.2) does use real patterns.
- The joint fits for "detectable set" use the independent-background count throughout; rerunning with the common count would lower those rows.
- Parts D and E: one frequency (10 nHz) for the likelihood work, 8 source positions, noise-free expected likelihood, other source parameters at truth; island counts above 10⁴ are lower bounds.
- The MPTA par-file parallax errors were used as written (16 of 83 files have reduced χ² above 2).

## Files

Reports: `JOB58b.md`, `JOB58b_partA.md`, `JOB58b_STATUS.md`. Code: `job50_common.py` (`array=` option), `job58b_common.py`, `job58b_run.py`, `job58b_test.py`, `job58b_partA.py`, `job58b_partC.py`, `job58b_report.py`, `job58b_array.py`, `job58b_tjp_*.py`, `job58b_taylor_*.py`. Data: `job58b_data/` (per-sky parts, `partA.json`, `partA_200.json`, `partC.json`, drafts). Figures and CSVs in `PAPER_figures/`: `ipta_array.csv`, `job58b_A3_*`, `job58b_A4_*`, `job58b_C_*`, `job58b_D_area_vs_ndist.*`, `job58b_E_fisher_area.*`.
