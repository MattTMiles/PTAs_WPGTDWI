# JOB 56 — hasasia sensitivity curve, and a holodeck check of the simulated skies

HEAD: `31d823b` (branch `MM_playground`). Job 56 files staged, not committed. Written 2026-11-16.

**Finished:** Part 0 (8 min), Part A (6 min). **Part B** all finished: B0 (1.5 min), B1 (7 min), B2 (22 min at 45 yr, 6 min at 15 yr); all 40 holodeck skies completed in both runs.

**Headline of Part B: unrescaled holodeck skies have 0.42 of the hand-built strain (0.90 of the 15-year line), and the fraction of pulsars with the right distance is 0.120 [0.100, 0.141] at N = 12 against 0.041: three times higher, still a small minority (10 of 80).**

## Where the prompt and the code disagree

- **`job54_data/array_check.json` does not exist.** The array was rebuilt from the same random draws as `job54_loc_core.build_all` (positions: 116 draws with seed 777; census distances: seed 54; nearest-first = sorted by distance).
- **hasasia's pulsar-term switch is a single factor of 2, the same at every frequency and for every pulsar.** So "all known ÷ none known" is exactly √2 = 1.414 everywhere, and which pulsars are known only matters through their individual noise (equal here), not their distance.
- **The free-spectrum posteriors on disk (`data_ng15_freespec/`) were not used.** My conversion of the stored densities gave implausible strains (10⁻¹³ and up) and the time box ran out; only the power-law comparison is reported.
1. **Keyword and routine names.** holodeck 1.5.2 has no `ss_gwb` and no `nloudest`. The call is `sam.gwb(fobs_gw_edges, hard, realize, loudest=1000, params=True)`, which calls `holodeck.single_sources.ss_gws_redz`.
2. **Pair fraction.** The notebook's `NG_P0 = 0.033` (cell 3 line 41) and holodeck's `gpf_frac_norm_allq = 0.025` are the same number in two conventions: holodeck divides 0.025 by (1 − 0.25) = 0.0333 per unit mass ratio (`GPF_Power_Law.__init__`, `obs_conv_qlo=0.25`). I left holodeck's 0.025.
3. **The factor 2.47 has no holodeck counterpart.** Notebook cell 3 line 51: `RATE_RESIDUAL = 2.47` multiplies every count. holodeck was not rescaled, so it carries 1/2.47 of the hand-built rate at equal parameters.
4. **The two reference lines differ by 2.67.** Notebook cell 3 line 30 calls `A_NG15 = 6.4e-15` "NANOGrav 15 yr, gamma = 13/3". The brief's 15-yr line is 2.4e-15. The hand-built skies sit at 2.24 × the 2.4e-15 line; holodeck at the same parameters sits at 0.90 × that line (`job56_holo_b1.py`, `hc_over_ng15_line`).
5. **Cosmology.** Notebook cell 3 line 60: `_Ez = np.sqrt(0.228*(1+_zg)**3 + 0.772)` (matter density 0.228). holodeck uses 0.288 (`holodeck.cosmo`: `H0 = 69.33, Om0 = 0.288`). Not changed.
6. **"Bins 2–30 nHz"** = the 39 bins of width 1/(45 yr) that lie wholly inside 2–30 nHz: 2.11 to 29.58 nHz.
7. **holodeck gives no per-source frequency.** Every source sits at its bin centre. I drew each frequency uniformly inside its 45-yr bin (as `draw_population` does for 30-yr bins) and recomputed h at that frequency.
8. **CW upper limit hardly bites on holodeck.** 0.4 sources per sky are above `h95_of_f` (median 0, most 3). "With" and "without" rejection are nearly the same sky. The hand-built draw rejects 1.8 per sky (mean).
9. **Looks wrong, not verified, not changed:** the machine scales the sea by `T_OBS/Ts` but single sources by `Ts/T_OBS`. `job50_common.py:236`: `bsea = lambda f: sea[np.clip(np.digitize(f, be)-1, 0, len(bc)-1)]*(T_OBS/Ts)`; same in `job49_common.py:103`: `res = (c.sum()-P0[k]*(T/T_OBS)+sea[b]*(T_OBS/T))*rate        # inv_rate verbatim`. `S_faint` is a characteristic strain squared per bin (cell 3 line 206), which does not change with the span. If so the sea is under-weighted by 1.5 at 45 yr. It acts the same way on both sky types.
- **Possible mis-scaling of the sea with span (not verified, not changed).** The machine scales the sea by `T_OBS/Ts` and single sources by `Ts/T_OBS` (`job50_common.py`, `bsea = … *(T_OBS/Ts)`; inherited from `job43c_rebooking.py:503`, `sea[b]*(T_OBS/T)`). A background's power per bin should not depend on the span, so at 45 years the sea looks under-weighted by 1.5 relative to the sources. It acts on both sky types and on every job since 43; the sea is 14% of what a known pulsar term competes with, so the effect on the headline should be small. Worth a check after the talk.

---

## Part 0 — Is the simulated background the right loudness?

Source: `job56_part0.py` → `job56_logs/part0.log`. Natural skies, seeds 5100–5119 (20 skies), 30-year bins as drawn. Nothing was changed.

- `fit_A`: notebook cell 3, lines 247–250: `m = (bins > 0) & (bin_cent < 1e-8) & (bin_cent >= max(1/T_OBS, F_BEND))` / `return np.exp(np.mean(np.log(np.sqrt(bins[m])) + (2/3)*np.log(bin_cent[m]/F_YR)))`. Reference frequency 1/yr; fitted over bins from 2 to 10 nHz with slope −2/3 fixed.
- **Realised amplitude: 6.32 × 10⁻¹⁵ (16–84%: 6.13–6.57 × 10⁻¹⁵)**; the notebook's target is `A_NG15 = 6.4e-15` (cell 3, line 30, commented "gamma = 13/3").

| Frequency (nHz) | Simulated h_c, median [16–84%] | NANOGrav 15-yr power law, A = 2.4 × 10⁻¹⁵, γ = 13/3 | Simulated ÷ 15-yr |
|---|---|---|---|
| 1.8 | 3.89 × 10⁻¹⁴ [3.84, 4.07] | 1.63 × 10⁻¹⁴ | 2.4 |
| 3.9 | 2.59 × 10⁻¹⁴ [2.51, 2.78] | 9.70 × 10⁻¹⁵ | 2.7 |
| 6.0 | 1.93 × 10⁻¹⁴ [1.82, 2.15] | 7.27 × 10⁻¹⁵ | 2.7 |
| 10.2 | 1.26 × 10⁻¹⁴ [1.16, 1.36] | 5.10 × 10⁻¹⁵ | 2.5 |
| 19.7 | 7.06 × 10⁻¹⁵ [5.33, 8.61] | 3.29 × 10⁻¹⁵ | 2.1 |

**Yes: the simulated background is louder than the 15-year γ = 13/3 measurement by a factor 2.6 in strain (2.4 to 2.7 across 2–10 nHz), which is a factor 6.9 in power, that is about 7 times too many sources at fixed masses** (`RATE_RESIDUAL = 2.47` supplies 2.5 of that 7; the rest is in the base rate). This rests on 2.4 × 10⁻¹⁵ being the γ = 13/3 amplitude and 6.4 × 10⁻¹⁵ the free-γ one, which I state from memory of the 15-year paper and did not check against a file.

---

## Part A — hasasia sensitivity curve

Source: `job56_hasasia.py` → `job56_logs/hasasia.log`, `talk_data/sensitivity_hasasia.csv`, `talk_data/sources_strain_full.csv`. hasasia 1.2.3.

- **Array:** 116 pulsars (positions and distances as above), 45 yr, 14-day cadence (1,174 observations), 100 ns white noise, hasasia's default timing model (`hasasia.sim.sim_pta`), background self-noise with **A = 6.53 × 10⁻¹⁵** (`fit_A` on natural sky 100).
- **Curve:** strain at signal-to-noise 3, h = 3 h_c/√(fT) (the notebook's `det_curve`), 300 log-spaced frequencies from 2 to 100 nHz.
- **What the pulsar-term switch does** (`hasasia/sensitivity.py:699-700`): `norm = 4./5 if self.pulsar_term else 2./5` / `self._S_eff = np.power(norm * sum1,-1)`. It doubles the summed signal-to-noise squared, on the assumption that every pulsar term adds the same power as its Earth term at the same frequency; nothing else changes.
- **In between:** effective noise built as 1/S_eff = (2/5) Σ_I w_I (T_I/T)/S_I with w = 2 for a known distance and 1 otherwise. All weights 1 and all weights 2 reproduce hasasia's own two curves exactly (difference 0).

| Pulsars with known distance (nearest first) | Binaries of sky 100 above the curve, 2–16 nHz | 2–100 nHz | Curve ÷ none-known (any frequency) |
|---|---|---|---|
| 0 | 7 | 13 | 1.000 |
| 10 | 7 | 13 | 0.959 |
| 20 | 8 | 15 | 0.924 |
| 40 | 12 | 20 | 0.862 |
| 80 | 17 | 29 | 0.769 |
| 116 | 20 | 35 | 0.707 |

- **None-known ÷ all-known at 5, 10 and 30 nHz: 1.414, 1.414, 1.414.**
- None-known strain at signal-to-noise 3: 3.6 × 10⁻¹⁵ at 5 nHz, 1.7 × 10⁻¹⁵ at 10 nHz, 7.6 × 10⁻¹⁶ at 30 nHz.
- `sources_strain_full.csv`: 1,425 binaries (2–35 nHz, strain above one tenth of the none-known curve).

**Against the Job 54 curve:** the hasasia curve is smooth (a power-law background, no bumps from individual loud binaries), sits 0.76 to 0.78 of the Job 54 version-(B) curve at 5–10 nHz and 1.2 to 1.3 times above it at 30 nHz, moves by exactly √2 at every frequency instead of 1.39 with less gain at high frequency, and counts 13 → 35 binaries above it (2–100 nHz) where Job 54 counted 15 → 23.

Why the counts differ: hasasia assumes the pulsar term has the Earth term's frequency and strength (no retardation), and its background is the fitted power law rather than what each binary actually competes with in its own bin.

---

## Part B — B0. Is holodeck usable? (1.5 minutes)

Yes. Existing install: `/home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python`, holodeck 1.5.2, python 3.11. Nothing was installed. Realisations are made in that venv and saved as `.npz`; the machine (env `discotech`) reads them.

## Part B — B1. The two populations side by side (7 minutes)

### Model and every value used

Script: `job56_holo_gen.py`. Class: `holodeck.librarian.param_spaces_classic.PS_Classic_Phenom_Uniform` (file line 92), built with `space.model_for_params(PARAMS)`.

| holodeck parameter | value | source |
|---|---|---|
| `gsmf_phi0_log10` | −2.0 | notebook `NG_PSI0` |
| `gsmf_mchar0_log10` | 11.4 | notebook `NG_MPSI0` |
| `mmb_mamp_log10` | 8.60 | notebook `NG_MU` |
| `mmb_scatter_dex` | 0.30 | notebook `NG_EPS` |
| `hard_time` | 3.0 Gyr | holodeck fiducial |
| `hard_gamma_inner` | −1.0 | holodeck fiducial |
| `gsmf_phiz`, `gsmf_mcharz`, `gsmf_alpha0`, `gsmf_alphaz` | −0.6, 0.11, −1.21, −0.03 | holodeck defaults = notebook `NG_PSIZ, NG_MPSIZ, NG_APSI0, NG_APSIZ` |
| `gpf_frac_norm_allq`, `gpf_malpha`, `gpf_qgamma`, `gpf_zbeta`, `gpf_max_frac` | 0.025, 0, 0, 1.0, 1.0 | holodeck defaults (= notebook `NG_P0` 0.033 per unit q, `NG_BETP` 1.0) |
| `gmt_norm`, `gmt_malpha`, `gmt_qgamma`, `gmt_zbeta` | 0.5 Gyr, 0, −1.0, −0.5 | holodeck defaults = notebook `NG_T0GYR, NG_GAMT, NG_BETT` |
| `mmb_plaw` | 1.10 | holodeck default = notebook `NG_AMU`; bulge fraction 0.615 in both |
| `hard_sepa_init`, `hard_rchar`, `hard_gamma_outer` | 10⁴ pc, 100 pc, +2.5 | holodeck defaults |
| grid | total mass 10⁴–10¹² M☉ (91), mass ratio 0.001–1 (81), redshift 0.001–10 (101) | holodeck default `Semi_Analytic_Model` |

Hand-built only (no holodeck counterpart): `RATE_RESIDUAL = 2.47`; `F_BEND = 2e-9` Hz with pure GW-driven hardening above it; chirp-mass floor `MC_MIN = 1e8` M☉; stellar mass ratio 0.25–1 and redshift 0.02–2 only; one scatter draw per system with q_BH = q_star^1.1; the CW upper-limit reject-and-redraw; the split into drawn sources and closed-form faint sea.
holodeck only: the hardening model (`Fixed_Time_2PL_SAM`: 3 Gyr lifetime, inner slope −1, outer slope +2.5, 100 pc break, start at 10⁴ pc), which also removes binaries that do not reach the band ("zeroing out 7.53e-01 bins stalled from GMT" in `job56_logs/holo_gen_0.log`); mass ratios down to 0.001; redshifts to 10; masses on a grid (sources in one grid cell share one mass, ratio and redshift).

### What was drawn

- 40 realisations, `real_000.npz` … `real_039.npz` in `job56_data/holodeck/`, seeds `np.random.seed(56000 + first index of each block of 5)`.
- Frequency bins: edges k/T, T = 45 yr (365.25-day years), k = 1 … 142, so 141 bins from 0.704 to 100.0 nHz. The machine's `bin_edges` are 30-yr bins from 0.2 nHz (`np.arange(2e-10, 1e-7, 1/T_OBS)`); the two grids do not line up, and holodeck has nothing below 0.704 nHz.
- Kept: the 1,000 loudest binaries in every bin (141,000 per sky) with total mass, mass ratio, initial and final redshift, and holodeck's background characteristic strain per bin (everything else). The hand-built skies hold a median of 18,619 drawn sources.
- Nothing rescaled.

### Check of the strain formula

`job56_holo_b1.py` (`chk_centre`, `chk_rand`), 39 bins × 40 realisations, ratio = (sum of h² f T from the notebook formula + holodeck background) / (holodeck's own total):

| frequencies used | lowest | highest |
|---|---|---|
| holodeck's bin centres | 1.0004 | 1.0006 |
| my uniform-in-bin frequencies (per bin, per realisation) | 0.938 | 1.108 |
| the same, median over realisations in each bin | 0.997 | 1.012 |

The formula matches holodeck to 0.06% (the residue is the notebook's constants). Moving sources inside a bin changes single bins by up to 11% in single realisations (one bin-realisation above 10%); medians move by at most 1.2%.

### Table (45 yr, bins 2.11–29.58 nHz, Earth terms only, 40 skies each)

Per-bin quantities: the first number is the median over the 39 bins of the across-sky median; brackets are the same for the 16th and 84th percentile. From `job56_holo_b1.py` → `job56_data/holo_b1_summary.json`. Hand-built = `draw_population(seed=5100…5139)`. "holodeck, cut" = sources above `h95_of_f` removed (not redrawn; their power is dropped).

| quantity | hand-built | holodeck, all | holodeck, cut |
|---|---|---|---|
| 1. characteristic strain per bin | 8.5e-15 [7.3e-15, 1.10e-14] | 3.4e-15 [2.7e-15, 5.1e-15] | 3.3e-15 [2.7e-15, 5.1e-15] |
|    … divided by the 15-yr line 2.4e-15 (f yr)^(−2/3) | 2.24 | 0.90 | 0.90 |
| 2. share of bin power, loudest binary | 0.215 [0.128, 0.402] | 0.285 [0.153, 0.566] | 0.273 [0.150, 0.541] |
|    share of bin power, 2nd binary | 0.096 [0.059, 0.147] | 0.105 [0.056, 0.161] | 0.106 [0.056, 0.170] |
|    share of band power, 12 loudest by power h²fT (per sky) | 0.132 [0.115, 0.171] | 0.281 [0.201, 0.390] | 0.238 [0.184, 0.302] |
|    share of band power, 12 loudest by residual amplitude h/f (per sky) | 0.073 [0.045, 0.110] | 0.105 [0.062, 0.240] | 0.104 [0.058, 0.232] |
| 3. binaries per bin above 1% of bin power | 12.5 [8.2, 16.8] | 11 [7, 15.5] | 11 [7, 15.8] |
|    binaries per bin above 10% of bin power (mean in last column of json) | 1 [1, 2], mean 1.31 | 2 [1, 2], mean 1.49 | 2 [1, 2], mean 1.50 |
| 4. redshifted chirp mass of the 12 loudest (by h/f), M☉, median (10–90%) | 7.8e9 (2.3e9–2.0e10) | 3.4e9 (1.3e9–7.2e9) | 3.4e9 (1.3e9–7.2e9) |
|    f_pulsar/f_earth after 1,000 pc, median (10–90%) | 0.975 (0.880–0.997) | 0.993 (0.970–0.999) | 0.994 (0.970–0.999) |
|    frequency of those 12, nHz, median (10–90%) | 2.44 (2.15–3.77) | 2.65 (2.25–4.00) | 2.64 (2.24–3.95) |
| 5. binaries per sky with `arr_bg >= 3` (mean; 10–90%) | 12.2 (9–16), 200 skies, Job 55 | not run | 9.85 (6–13) |
|    binaries per sky with `arr_opt >= 3` (mean; 10–90%) | 29.7 (23–36), 200 skies, Job 55 | not run | 17.9 (15–22) |

Item 5 is from the machine (B2): `collect50(..., hook=H52.Stat52(store=False), cand_bg=300, sky="holodeck")` in `job56_holo_run.py`, read by `job56_holo_post.py`.

Selected bins (median [16%, 84%] of 40 skies):

| bin centre | characteristic strain, hand-built | holodeck, all | loudest share, hand-built | holodeck, all |
|---|---|---|---|---|
| 2.46 nHz | 3.6e-14 [3.45e-14, 3.8e-14] | 1.7e-14 [1.62e-14, 1.8e-14] | 0.052 [0.024, 0.113] | 0.072 [0.038, 0.182] |
| 5.28 nHz | 2.3e-14 [2.0e-14, 2.5e-14] | 9.8e-15 [8.6e-15, 1.18e-14] | 0.109 [0.044, 0.231] | 0.162 [0.087, 0.411] |
| 10.2 nHz | 1.26e-14 [1.07e-14, 1.41e-14] | 5.4e-15 [4.5e-15, 7.4e-15] | 0.186 [0.099, 0.316] | 0.193 [0.105, 0.510] |
| 20.1 nHz | 6.5e-15 [5.3e-15, 8.5e-15] | 2.6e-15 [2.1e-15, 4.3e-15] | 0.256 [0.149, 0.408] | 0.366 [0.187, 0.648] |
| 29.2 nHz | 3.8e-15 [3.0e-15, 5.1e-15] | 1.6e-15 [1.2e-15, 2.6e-15] | 0.289 [0.176, 0.504] | 0.430 [0.238, 0.632] |

Ratios holodeck (all) / hand-built, per bin, median over bins (lowest–highest bin): characteristic strain 0.42 (0.35–0.50); loudest binary's share 1.31 (0.85–1.98); below 10 nHz 1.48, above 10 nHz 1.26.

Files: `job56_fig_holodeck_vs_handbuilt.png` (drawn by `job56_holo_fig.py` from `job56_data/holo_b1_stats.npz`); `talk_data/holodeck_compare.csv` (columns `population, quantity, frequency_nHz, median, p_lo, p_hi, interval`; the `interval` column says whether the limits are 16–84% or 10–90%).

### Three sentences

- **Agree:** the two populations are equally grainy bin by bin: the loudest binary holds 0.29 (holodeck) against 0.22 (hand-built) of its bin, the second 0.105 against 0.096, and 11 against 12.5 binaries per bin are above 1% of the bin's power.
- **Differ by more than 2:** holodeck's characteristic strain is 0.42 of the hand-built one (0.17 in power), its 12 loudest binaries have 2.3 times lower redshifted chirp mass (3.4e9 against 7.8e9 M☉) so their pulsar terms sit 3.8 times closer in frequency to the Earth terms (1 − f_p/f_e = 0.007 against 0.025), and its 12 most powerful binaries hold 2.1 times more of the band's power (0.28 against 0.13).
- **Direction:** more pulsar distances are recovered on holodeck skies — the machine gets 0.120 of pulsars right at N = 12 against 0.041 on hand-built skies (B2).

## Part B — B2. holodeck skies through the machine (22 minutes for 45 yr, 6 more for 15 yr)

### What was added

`job50_common.py`, one block, reached only with `sky="holodeck"`:

- `job50_common.py:96` `holodeck_load(r, ul=None)` and `:122` `holodeck_pop(j)`; sky j uses realisation j − 100 (`:85` `HOLO_J0 = 100`).
- `:193` `elif sky == "holodeck": sd, f2, h2, P0, sea = holodeck_pop(j)`
- `:229` `tc_all = NAT_TC[j] if (sky in ("natural", "holodeck") and mass == "exact") else _mcz_tc(f2, h2)`
- Discrete list: all 141,000 kept sources (1,000 loudest per 45-yr bin, 0.70–100 nHz). Sea: holodeck's background.
- Sea units. `:111` `s45 = d["hc_bg"]**2/(d["fcent"]*float(d["T45"]))` turns holodeck's background into a sum of h² per 45-yr bin. `:113` `sea = _rebin_power(e45, s45, be)*bc*NS["T_OBS"]` moves that sum onto the 30-yr bins by overlap and multiplies by bin centre × 30 yr, the units of `S_faint` (cell 3 line 206: `S_faint[k] = n_per_bin[k]*(...)*fc**(4/3)*fc*T_OBS`). Test: summed h² after rebinning / before = 0.999999997 on all 40 realisations (`job56_holo_b1.py`, `chk_sea`).
- Chirp time from each source's own redshifted chirp mass (`:127`). `NAT_REJ[j]` = number of sources removed by the upper limit.
- Upper limit: default `JOB56_HOLO_UL=cut` removes sources above `h95_of_f` (0.4 per sky), to match the hand-built skies. `raw` keeps them; not run through the machine.
- Defaults unchanged: natural sky 100 rerun with the edited file gives records and sky info identical to `job55_data/parts/statbg_100.pkl` (`job56_holo_regress.py`, log line "sky info identical True | records identical True").

### Results, 45 yr, 40 holodeck skies (all 40 finished), 3,160 pulsars

Scripts: `job56_holo_run.py 16 45` (ranking run then `Joint54(rank, arms, diag=True, randph=True)`, `cand_bg=300`), `job56_holo_post.py cut_T45` → `job56_data/holo_b2_cut_T45.json`. Intervals: 95%, resampling skies (`job53_lib.frac`).

| quantity | holodeck (40 skies) | hand-built reference (200 skies, brief) |
|---|---|---|
| fraction of pulsars with the right distance, N = 12 (`w|ref|12|t1`) | **0.120 [0.100, 0.141]** | 0.041 |
| the same, N = 30 | 0.274 [0.247, 0.303] | 0.098 |
| the same, N = 7 / N = 13 | 0.063 [0.051, 0.076] / 0.132 [0.113, 0.153] | — |
| N = 12, Earth terms removed (arm A) | 0.235 [0.202, 0.268] | — |
| ladder, N = 12, pulsars of 80: known binaries + timing only (q1) | 78.4 | 80 |
| … add sea (q2) | 71.1 | 60 |
| … add other binaries (off) | 16.4 | 6 |
| … add retardation (ref) | 9.6 | 3 |
| share of a known pulsar term (`d_bun_on`), median (10–90%) | 0.173 (0.054–0.42) | 0.060 (0.006–0.23) |
| detectable per sky, `arr_bg >= 3`, mean (10–90%) | 9.85 (6–13) | 12.2 |
| detectable per sky, `arr_opt >= 3`, mean (10–90%) | 17.9 (15–22) | 29.7 |
| candidates per sky | 720 | 1,494 |

Same 40 sky indices (100–139) on hand-built skies, from the Job 55 run (`job55_data/run_mainbg.pkl`, not rerun): N = 12: 0.034 [0.027, 0.041]; N = 30: 0.092 [0.080, 0.105].

### 15 yr

`job56_holo_run.py 16 15` (`T=15, noskip=True` in both runs), `job56_holo_post.py cut_T15` → `job56_data/holo_b2_cut_T15.json`. All 40 skies finished (6 minutes). No hand-built 15-yr reference was given in the brief.

| quantity, 15 yr | holodeck (40 skies) |
|---|---|
| fraction right, N = 12 | 0.029 [0.023, 0.035] |
| fraction right, N = 30 | 0.043 [0.035, 0.050] |
| fraction right, N = 7 / N = 13 | 0.019 / 0.029 |
| N = 12, Earth terms removed (arm A) | 0.050 [0.042, 0.058] |
| ladder, N = 12, of 80: q1 → q2 → off → ref | 66.0 → 16.1 → 2.9 → 2.3 |
| share of a known pulsar term, median (10–90%) | 0.049 (0.015–0.165) |
| detectable per sky, `arr_bg >= 3`, mean (10–90%) | 2.35 (1–4) |
| detectable per sky, `arr_opt >= 3`, mean (10–90%) | 4.8 (2–7) |
| candidates per sky | 391 |

At 15 yr only 4.8 binaries per sky are detectable, so a known set of 12 is mostly binaries below the detection bar.

## Part B — Not verified

- Item 9 at the top (sea scaling in the machine).
- The machine on holodeck skies without the upper-limit cut (`raw`); it differs by 0.4 sources per sky.
- Whether the missing sources and sea below 0.704 nHz matter (hand-built skies have them from 0.2 nHz; candidates start at 2 nHz).
- Why holodeck does better was not taken apart; the table only shows what differs (quieter sky at the same timing noise, lighter and slower-drifting loud binaries).
- holodeck's masses sit on a grid; the 12 loudest can share identical parameters.

**Figure:** `job56_fig_holodeck_vs_handbuilt.png`. **Table file:** `talk_data/holodeck_compare.csv`. Full notes: `job56_data/PARTB_DRAFT.md`.

---


## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| Y0 | Simulated background louder than the 15-year measurement by 2 to 3 in strain at 2–10 nHz | 2.4 to 2.7 | **Holds** (given A = 2.4 × 10⁻¹⁵ at γ = 13/3) |
| Y1 | hasasia all-known curve 1.3 to 1.5 times below none-known at 10 nHz; 5 to 20 binaries above the none-known curve | 1.414; 13 (2–100 nHz), 7 (2–16 nHz) | **Holds** |
| Y2 | Unrescaled holodeck skies quieter and less crowded: loudest binary's share of its bin larger by 1.5 to 3 | quieter, yes (strain × 0.42); share larger by 1.31 (1.48 below 10 nHz, 1.26 above); binaries per bin above 1%: 11 against 12.5 | **Half right.** Quieter but about as crowded |
| Y3 | On holodeck skies the fraction right is between 0.04 and 0.15 | 0.120 [0.100, 0.141] at N = 12 (0.274 at N = 30); 15-year span 0.029 | **Holds** |
