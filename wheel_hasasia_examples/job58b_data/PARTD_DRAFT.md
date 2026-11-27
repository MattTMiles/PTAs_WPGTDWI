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
