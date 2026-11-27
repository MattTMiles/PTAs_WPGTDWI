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
