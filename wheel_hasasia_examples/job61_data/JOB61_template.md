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

{{P1}}

- Detectable per sky, median (10th–90th pct; mean; fraction of skies with none): 45 yr 5 (2–7; 4.59; 0.005). 30 yr 3 (1–5; 2.71; 0.075). 20 yr 2 (0–3; 1.62; 0.175). 15 yr 1 (0–2; 1.14; 0.285).
- At threshold 5: 45 yr median 1 (mean 1.38; none in 0.235 of skies). 30 yr 1 (0.79; 0.43). 20 yr 0 (0.42; 0.645). 15 yr 0 (0.23; 0.795).
- "Prior alone" certifies one pulsar per sky at p = 0.1: J0437−4715 (probability outside ±0.25 pc: 0.020).
- Right among certified: lowest value at p = 0.1 is 0.943 (15 yr, one binary known); at p = 0.01 it is 0.974 (20 yr, threshold-5 set, 39 cases).
- Removing unknown Earth terms perfectly: detectable set 0.064 → 0.094; twelve known 0.160 → 0.275.

## Part 2 — by pulsar

All 135 in `paper/table2_by_pulsar.csv` (also p = 0.01 at 15 yr). Twenty tightest priors below. K = 6σ_d ÷ (tooth spacing of a 10 nHz binary at 90°, 0.97 pc). Fractions are over the 200 skies.

{{P2}}

- Detectable set, 45 yr, p = 0.1: 1.71 certified per sky; the five pulsars with σ_d below 6 pc hold 1.53 (89%); J0437−4715 holds 0.95 (56%). At p = 0.01: 0.98 per sky, J0437−4715 0.77 (79%).
- Twelve known, 45 yr, p = 0.1: 3.45 per sky; the five hold 2.30 (67%); J0437−4715 0.96 (28%). At p = 0.01: 1.68; the five hold 1.49 (88%).

## Part 3 — running tally of 135

CSV: `paper/table3_running_tally.csv`.

{{P3}}

- As before, the other binaries do the damage, not the faint background: detectable set 56.5 → 11.2 with the binaries first, then 10.7 with the background added; twelve known 131.2 → 29.9 → 28.5.
- Step 1 for the detectable set is 56.5, not 135: five known binaries leave many pulsars without a fine enough tooth.

## Part 4 — the mechanism, in this configuration

### 4.1 Share of its bins held by a known binary

Share = its own power in its bins ÷ (its own power + the unmodelled power of the reference fit in the same bins), weighted by its leakage profile (`job61_common.py`, `Joint61.psr`, diagnostics block). "As an Earth term": the same ratio for its Earth term. CSV: `paper/table4_shares.csv`.

{{P4_shares}}

### 4.2 Phase error against share

45 yr, eight equal-count bins. Exact relation: ⟨cos δφ⟩ = (√(πk)/2) e^(−k/2) [I₀(k/2) + I₁(k/2)], k = share ÷ (1 − share). CSV: `paper/fig1_phase_error_vs_share.csv`.

{{P4_rice}}

- Detectable set: within 2 standard errors in 8 of 8 bins. Twelve known: 6 of 8; the two misses are 0.006 and 0.007 in ⟨cos δφ⟩, visible only because each bin holds 40,500 pairs.

### 4.3 Per-bin model fed these shares

Model: each known pulsar term is a unit phasor plus complex Gaussian noise of variance (1 − share) ÷ share; the fit's grid, prior and both tests. 4,000 pulsar cases per known set, the same pulsars in both columns. CSV: `paper/table4_per_bin_model.csv`.

{{P4_model}}

- Largest difference: 0.013 (right), 0.022 (certified), both twelve known.

**Every pulsar given the same prior width** (200 skies; data for figure 5: `paper/fig5_vs_prior_width.csv`):

{{P4_width}}

### 4.4 The time delay

CSV: `paper/table4_time_delay.csv`. Diagnostics at 45 yr; 10th / median / 90th percentile over (pulsar, known binary) pairs.

{{P4_delay}}

- With the delay off the fraction right is higher: 0.079 against 0.064 (detectable set), 0.211 against 0.160 (twelve known). At 15 yr the difference is within the intervals.
- A known pulsar term keeps a median 0.67–0.77 of its power and moves a median 2–3.5 bins; 64–76% move more than one bin.
- It competes about equally with other binaries' pulsar terms (0.43–0.45) and Earth terms (0.47); timing noise is a median 0.07–0.08 of the unmodelled power, the faint background 0.04–0.05.

## Part 5 — robustness

Skies 100–139 unless the "Skies" column says otherwise. CSV: `paper/table5_robustness.csv`.

{{P5}}

{{P5_TEXT}}

## Part 6 — figure data

| Figure | Files in `PAPER_figures/paper/` | Content |
|---|---|---|
| 1. Phase error against share | `fig1_phase_error_vs_share.csv`, `fig1_exact_curve.csv`, `fig1_share_histogram.csv`, `.png` | Part 4.2 points, the exact curve, histogram of shares of known pulsar terms (detectable set and twelve) |
| 2. Earth term against pulsar term | `fig2_dotplot.json`, `.png` | {{DOT}} |
| 3. The map | `fig3_map_overlay.json` | Nothing rerun. Shares of known pulsar terms (10th / median / 90th pct) per span and known set, and the 135 σ_d values |
| 4. Against number known | `fig4_vs_number_known.csv`, `.png` | Fraction right and certified per sky against number of binaries known, four spans, detectable range marked |
| 5. Against prior width | `fig5_vs_prior_width.csv`, `.png` | Fraction right and certified against the width given to every pulsar, with the prior-alone curve |

## Part 7 — what this supersedes

CSV: `paper/table7_supersedes.csv`. "Earlier value" as printed in the earlier report.

{{P7}}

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
| L4 | No robustness row moves twelve-known, 45 yr outside 0.07–0.25; array size moves it by less than 0.02 | {{L4_RESULT}} | {{L4_VERDICT}} |
| L5 | Knee exponent 0.95–1.05; curves agree within bands against binaries per pulsar; 464 knee within 10% of 4 × 116 knee | Exponent 1.013 [1.009, 1.016]; within bands for 58 pulsars and up, 30 pulsars lower by up to 0.034; ratio 1.010 | **Holds**, with the 30-pulsar curve slightly low |
| L6 | Paper's array, 45 yr: knee 1,500–4,000 (about 2,700) | 1,852 | **Holds**, a third below the scaled law |

## Time

{{TIME}}

## Limits

- 100 ns white noise for all, no red noise: the best case.
- The detectable count's noise level has no patterns (see the top).
- Certification is slightly over-confident for one or two known binaries (see the top); the level of unmodelled power is known to the fit, not estimated.
- Robustness rows are 40 skies (10–20 for the long spans): intervals are 2–3 times wider than the headline's.
- Resampled arrays draw rows with replacement, so a pulsar can appear more than once.
- Fisher: equal-strain binaries, no frequency evolution, uniform sampling, as the existing figures.

## Files

Code (all in `wheel_hasasia_examples/`): `job61_common.py`, `job61_run.py`, `job61_analysis.py`, `job61_dot.py`, `job61_supersede.py`, `job61_readme.py`, `job61_fisher.py`, `job61_fisher_fig.py`. Logs: `job61_logs/`. Per-sky results: `job61_data/parts_*/` (not staged: large; regenerated by `job61_logs/sky_chain.sh`). Summaries: `job61_data/job61.json`, `job61_data/fisher.json`, `job61_data/fisher/*.npz`. Deliverables: `PAPER_figures/paper/` with `README.md`. No file of Jobs 43–59 was changed.
