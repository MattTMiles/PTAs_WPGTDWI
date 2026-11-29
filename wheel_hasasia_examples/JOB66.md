# Job 66 — The paper run with the full pulsar-term template

Finished 29 Nov 2026, 03:22. Every table with its intervals is in `JOB66_interim.md`; every CSV is in `PAPER_figures/paper_v2/` (list in its `README.md`).

## What was run

- **The fit.** For each known binary and each trial distance, the pulsar-term template now uses the retarded frequency, the amplitude at that frequency and the full phase (`job66_common.py`, `Direct66` / `Joint66`). Nothing else changed from Job 61: 135 real pulsars, 100 ns per 14 d, antenna patterns on, prior, ±3σ_d range, "right" = tallest posterior peak within 0.25 pc of the truth, "certified at p" = posterior probability outside that window ≤ p.
- **The population (Matt, 28 Nov).** The paper's main population is the same holodeck model with `gsmf_phi0_log10 = −2.18` instead of −2.0. Its measured amplitude at 1/yr is **2.433e-15** (median over 200 skies of the γ = 13/3 fit; 16–84% 2.30–2.64e-15), 1.4% above the NANOGrav 15-yr 2.4e-15. 200 new skies with new seeds, `job66_data/holo_ng15/`, made by `job66_holo_gen.py`. Everything below is on these skies unless it says "old skies".
- **Old skies** (−2.0, amplitude 3.068e-15): the 45- and 20-yr headline rows only, as the "louder population" row of the robustness table. No further runs.

## Part 0 — checks, grid, cost (old skies; sent 28 Nov)

| Check | Result |
|---|---|
| 1. New code path with frequency, amplitude and phase forced to Job 61's forms, sky 100 | PASS: 0 of 11,340 flags differ from Job 61 |
| 2. Full template, skies 100–119, 20 yr, within 0.01 of Job 61 | PASS |
| 3. J1629−6902, sky 100, old and new template over the whole range | `check3_old_vs_new_template.png/.json` |

- **Grid.** Step of Job 61 ÷ step of Job 66 at 45 yr: median 1.00, mean 1.04, largest 1.80. 7% of pulsars have a range that reaches zero distance; the template is held at zero distance there.
- **Cost.** New fit against old, 200 skies at 45 yr, full set of arms: 6,649 s against 794 s (8.4×). At 20 yr: 1,626 s against 475 s. "Every candidate" is 86% of the 45-yr cost.

## Part 1 — Headline (new skies, timing ×1 unless stated)

Fraction of pulsars right [95%]; 200 skies, except "every candidate" at 30, 20 and 15 yr (50 skies).

| Known set | 45 yr | 30 yr | 20 yr | 15 yr |
|---|---|---|---|---|
| Detectable (SNR ≥ 3) | 0.078 [0.070, 0.087] | 0.036 [0.032, 0.040] | 0.022 [0.020, 0.024] | 0.017 [0.016, 0.019] |
| Detectable at SNR ≥ 5 | 0.031 | 0.018 | 0.015 | 0.013 |
| 1 loudest | 0.019 | 0.016 | 0.016 | 0.016 |
| 3 loudest | 0.045 | 0.033 | 0.027 | 0.024 |
| 7 loudest | 0.115 | 0.072 | 0.049 | 0.039 |
| 12 loudest | 0.198 [0.186, 0.210] | 0.114 [0.107, 0.122] | 0.070 [0.066, 0.075] | 0.051 [0.048, 0.054] |
| 30 loudest | 0.400 | 0.223 | 0.124 | 0.080 |
| 100 loudest | 0.665 [0.649, 0.679] | 0.387 [0.372, 0.402] | 0.206 [0.197, 0.216] | 0.124 [0.117, 0.130] |
| Every candidate | 0.823 [0.811, 0.834] | 0.507 [0.479, 0.539] | 0.264 [0.243, 0.286] | 0.151 [0.139, 0.166] |
| Prior alone | 0.012 | 0.012 | 0.012 | 0.012 |

Pulsars certified per sky at p = 0.1 (p = 0.01):

| Known set | 45 yr | 30 yr | 20 yr | 15 yr |
|---|---|---|---|---|
| Detectable (SNR ≥ 3) | 1.96 (1.11) | 1.15 (0.74) | 1.00 (0.52) | 1.01 (0.43) |
| 12 loudest | 4.71 (2.10) | 2.04 (1.11) | 1.34 (0.88) | 1.18 (0.77) |
| 100 loudest | 52.73 (29.71) | 15.94 (6.37) | 4.46 (1.73) | 1.80 (1.07) |
| Every candidate | 85.36 (60.40) | 27.20 (12.38) | 7.20 (2.20) | 2.34 (1.14) |
| Prior alone | 1.00 (0.00) | 1.00 (0.00) | 1.00 (0.00) | 1.00 (0.00) |

- Fraction right among certified (p = 0.1): 0.956 to 0.991 in every row.
- Detectable binaries per sky, mean (skies with none): 45 yr 4.30 (1.0%); 30 yr 2.66 (3.5%); 20 yr 1.57 (17%); 15 yr 1.07 (30.5%).
- **Timing, 45 yr:** detectable 0.078 → 0.117 (×10) → 0.118 (perfect); twelve loudest 0.198 → 0.300 → 0.302.
- **Unknown Earth terms removed, 45 yr:** detectable 0.119 [0.106, 0.133]; twelve loudest 0.331 [0.314, 0.348]. At 20 yr: 0.025 and 0.118.
- **Windows.** The gain over the prior alone barely depends on the window: twelve loudest at 45 yr, +0.176 (0.1 pc), +0.185 (0.25 pc), +0.185 (0.5 pc), +0.180 (1 pc), +0.172 (2 pc). Full table: `table1_windows.csv`.

### Job 61 beside Job 66

Same skies (old skies), old template → new template:

| Row | Job 61 | Job 66, old skies | Job 66, new skies |
|---|---|---|---|
| 45 yr, detectable: fraction right | 0.064 | 0.080 | 0.078 |
| 45 yr, twelve loudest | 0.160 | 0.191 | 0.198 |
| 45 yr, twelve, Earth terms removed | 0.275 | 0.327 | 0.331 |
| 45 yr, certified per sky (p = 0.1), detectable | 1.71 | 1.84 | 1.96 |
| 45 yr, certified per sky (p = 0.1), twelve | 3.45 | 4.20 | 4.71 |
| 20 yr, detectable | 0.020 | 0.021 | 0.022 |
| 20 yr, twelve loudest | 0.067 | 0.069 | 0.070 |
| 20 yr, every candidate | 0.287 | 0.289 | 0.264 (50 skies) |

The old-sky and new-sky columns differ by less than their intervals in every row with 200 skies. Full old-sky rows: `table_robustness_louder_population.csv`; side by side with the new skies: `table1_headline_ng15_amplitude.csv`.

## Part 2 — By pulsar (45 yr; `table2_by_pulsar.csv`)

| Pulsar | σ_d (pc) | Detectable: right | certified p = 0.1 | Twelve: right | certified p = 0.1 |
|---|---|---|---|---|---|
| J0437−4715 | 0.11 | 0.975 | 0.990 | 0.995 | 0.980 |
| J2222−0137 | 0.97 | 0.680 | 0.315 | 0.865 | 0.585 |
| J1909−3744 | 3.00 | 0.490 | 0.110 | 0.720 | 0.305 |
| J1744−1134 | 3.68 | 0.425 | 0.110 | 0.700 | 0.310 |
| J0030+0451 | 5.41 | 0.340 | 0.025 | 0.595 | 0.175 |
| J1713+0747 | 12.91 | 0.190 | 0.020 | 0.405 | 0.090 |

Of the 1.96 pulsars certified per sky with the detectable set, 0.99 is J0437−4715 (which the prior alone certifies) and 1.55 have σ_d below 6 pc. With twelve known: 4.71, of which 2.35 have σ_d below 6 pc.

## Part 3 — Running tally, 45 yr (pulsars right, of 135)

| Step | What is added | Detectable set | 12 loudest |
|---|---|---|---|
| 1 | Known binaries and timing noise only | 54.0 | 130.1 |
| 2 | Add the faint background | 28.4 | 97.6 |
| 3 | Add every other binary | 10.3 | 28.3 |
| 4 | Add the pulsar term's time delay (reference) | 10.6 | 26.7 |
| 5 | Timing ×10 | 15.7 | 40.5 |
| 6 | Perfect timing | 16.0 | 40.8 |
| 7 | 30-yr / 20-yr / 15-yr span | 4.8 / 3.0 / 2.3 | 15.4 / 9.5 / 6.9 |
| 2 swapped | Binaries first, no faint background | 10.4 | 29.7 |

Steps 1–3 have the time delay off, so the new template changes nothing there. Step 4, old template against new, on the old skies where both exist: detectable 8.6 → 10.8, twelve loudest 21.5 → 25.8 of 135. With the old template the delay cost pulsars (10.7 → 8.6 and 28.5 → 21.5); with the full template it is about neutral.

## Part 4 — Mechanism

- **Shares** (`table4_shares.csv`). Median share of its bins held by a known pulsar term: detectable set 0.256 (45 yr), 0.227, 0.199, 0.176 (15 yr); twelve loudest 0.143, 0.096, 0.061, 0.042. Not copied from Job 61, because the skies are new.
- **Phase errors** (`fig1_phase_error_vs_share.csv`). Measured ⟨cos δφ⟩ against share is within 2 standard errors of the exact relation in 7 of 8 bins (45 yr, detectable), 8 of 8 (45 yr, twelve), 7 of 8 (20 yr, detectable), 7 of 8 (20 yr, twelve). Largest deviation 0.015.
- **Per-bin model (4.3).** The model uses phase only. With real priors it now falls short of the sky result: detectable 0.061 against 0.085; twelve loudest 0.177 against 0.199. With one prior width for every pulsar it agrees to 0.01 up to 30 pc and falls short at 100–300 pc (twelve loudest at 300 pc: 0.107 against 0.156). In Job 61 the largest gap was 0.013. So the extra pulsars come from the frequency and amplitude information, and they show where the prior is wide.
- **σ_eff test not done.** Job 64's σ_eff exists only for the old skies, so the question "does σ_eff as the prior width restore the agreement" is open on the new population.
- **Time delay (4.4).** Fraction right with the delay off → on: detectable 0.076 → 0.078 (45 yr), 0.018 → 0.017 (15 yr); twelve loudest 0.210 → 0.198 (45 yr), 0.057 → 0.051 (15 yr). 70% of known pulsar terms of the detectable set move by more than one bin (median 2.7 bins).
- **Prior width** (`fig5_vs_prior_width.csv`, all 200 skies). Twelve loudest, every pulsar given the same width: 0.789 right at 1 pc, 0.452 at 10 pc, 0.201 at 100 pc. Detectable set: 0.600, 0.215, 0.065.

## Part 5 — Robustness (40 skies each; `table5_robustness.csv`)

45 yr:

| Case | Detectable per sky, median (mean) | Detectable: fraction right [95%] | 12 loudest: fraction right [95%] | Certified per sky p = 0.1: detectable | 12 loudest |
|---|---|---|---|---|---|
| This configuration (same 40 skies) | 4 (4.1) | 0.071 [0.052, 0.092] | 0.195 [0.171, 0.221] | 1.93 | 4.62 |
| Strain ×0.7 (1.70e-15) | 3 (3.5) | 0.053 [0.040, 0.070] | 0.161 [0.142, 0.184] | 1.32 | 3.12 |
| Strain ×1.4 (3.41e-15) | 4 (4.5) | 0.067 [0.049, 0.090] | 0.189 [0.165, 0.216] | 2.25 | 4.22 |
| No upper-limit cut | 4 (4.2) | 0.075 [0.054, 0.099] | 0.202 [0.175, 0.233] | 2.30 | 5.03 |
| Heavy-binary case (2.45e-15) | 6 (5.8) | 0.165 [0.133, 0.204] | 0.310 [0.274, 0.350] | 5.20 | 12.78 |
| Louder population (old skies, 3.07e-15, 200 skies) | 4.59 (mean) | 0.080 [0.072, 0.090] | 0.191 [0.181, 0.201] | 1.84 | 4.20 |
| 60 pulsars | 2 (2.0) | 0.042 [0.029, 0.056] | 0.205 [0.177, 0.235] | 0.38 | 2.05 |
| 240 pulsars | 5 (5.0) | 0.087 [0.066, 0.111] | 0.193 [0.169, 0.219] | 3.92 | 8.30 |
| 480 pulsars | 6 (6.8) | 0.115 [0.089, 0.144] | 0.180 [0.156, 0.206] | 9.93 | 16.27 |
| Antenna patterns off | 4 (4.2) | 0.057 [0.044, 0.071] | 0.145 [0.127, 0.163] | 1.35 | 2.77 |
| 100-yr span (20 skies) | 10 (10.3) | 0.444 [0.355, 0.534] | 0.500 [0.441, 0.563] | 28.10 | 29.95 |
| 200-yr span (10 skies) | 23 (22.3) | 0.947 [0.923, 0.969] | 0.816 [0.739, 0.881] | 118.50 | 82.20 |

The 15-yr rows are in `JOB66_interim.md`; only two differ from the base case (twelve loudest 0.051) by more than the intervals: the heavy-binary case (0.078) and antenna patterns off (0.035).

How the variants were made:

- **Strain ×0.7 and ×1.4:** every binary's strain and the faint background scaled; the upper-limit cut is applied after scaling, so ×1.4 gains few detectable binaries.
- **Heavy-binary case:** the 40 Job 57 heavy skies, unchanged. Their measured amplitude, 2.452e-15, already matches the new population.
- **Louder population:** not a rerun; the old 200 skies.

## Part 6 — Figure data

1. **Likelihood figure** (`fig1_likelihood_surfaces.json/.png`). J1629−6902. Sky rule: first sky from 100 upward where, at 20 yr with the twelve loudest known, the clean sky is right and the realistic sky wrong. Sky 100 qualifies; none skipped. Clean / realistic: 15 yr wrong / wrong; 20, 30, 45 yr right / wrong.
   Share of all 27,000 (pulsar, sky) cases (`fig1_outcome_shares.csv`):

   | Span (yr) | Clean right, realistic right | Clean right, realistic wrong | Clean wrong, realistic right | Clean wrong, realistic wrong |
   |---|---|---|---|---|
   | 15 | 0.050 | 0.844 | 0.001 | 0.104 |
   | 20 | 0.070 | 0.862 | 0.001 | 0.068 |
   | 30 | 0.114 | 0.852 | 0.000 | 0.034 |
   | 45 | 0.198 | 0.787 | 0.000 | 0.015 |

2. **Against number known and prior width:** `fig4_vs_number_known.csv`, `fig5_vs_prior_width.csv`.
3. **Shares figures.** The brief said not to regenerate them; the new population made that necessary. Remade on the new skies: stacked histograms and counts (`fig2_stacked_histograms.csv`, `fig2_share_counts.csv`), dot plots for the figure pulsar and sky (`fig2_dotplot_<span>yr.json`), and the Job 62 stack (`fig2_stacked_pairs.csv`, `fig2_stacked_conditional.csv`, `fig2_stacked_counts.csv`). Per pulsar at 45 yr, binaries holding more than 10% of their bin: 148.9 as Earth terms, 103.0 as pulsar terms; more than 50%: 30.6 and 14.3.

## Part 7 — What this supersedes

Job 61 is on the old skies with the old template, so each JOB61.md number changes for two reasons. Where the old-sky Job 66 value exists it separates them (table in Part 1). The rest, Job 61 → Job 66 on the new skies:

| Quantity | JOB61.md | Job 66 (new skies) |
|---|---|---|
| 45 yr, every candidate: fraction right | 0.823 | 0.823 |
| 45 yr, detectable, timing ×10 / perfect | 0.085 / 0.086 | 0.117 / 0.118 |
| 45 yr, twelve, timing ×10 / perfect | 0.221 / 0.223 | 0.300 / 0.302 |
| 45 yr, detectable, Earth terms removed | 0.094 | 0.119 |
| 30 yr, detectable / twelve / every candidate | 0.032 / 0.102 / 0.521 | 0.036 / 0.114 / 0.507 |
| 15 yr, detectable / twelve / every candidate | 0.017 / 0.049 / 0.159 | 0.017 / 0.051 / 0.151 |
| Tally step 4, detectable / twelve (of 135) | 8.6 / 21.5 | 10.6 / 26.7 |
| Heavy-binary case, 45 yr, detectable / twelve (same skies) | 0.131 / 0.259 | 0.165 / 0.310 |
| 100-yr span, detectable / twelve | 0.392 / 0.413 | 0.444 / 0.500 |
| 200-yr span, detectable / twelve | 0.918 / 0.675 | 0.947 / 0.816 |
| Array 60 / 240 / 480 pulsars, 45 yr, twelve | 0.169 / 0.166 / 0.159 | 0.205 / 0.193 / 0.180 |
| Antenna patterns off, 45 yr, twelve | 0.130 | 0.145 |
| Per-bin model against sky, largest gap in fraction right, twelve | 0.013 | 0.049 |

Only the heavy-binary rows compare the two templates on identical skies.

## Verdicts on what Claude expected

| | Expectation | Verdict | Evidence |
|---|---|---|---|
| F1 | 20 and 15 yr: every headline number within 0.01 of Job 61 | **Holds at 20 yr** (same skies: every set within +0.004). **15 yr not tested on the same skies**; on the new skies it is within 0.008 of Job 61 in every row | Part 1 |
| F2 | 45 yr: detectable 0.07–0.10, twelve 0.17–0.24; 30-yr change between the 20- and 45-yr changes | **Holds.** 0.080 / 0.191 (old skies), 0.078 / 0.198 (new). 30 yr twelve: +0.012 against Job 61, between +0.003 (20 yr) and +0.038 (45 yr), but across different skies | Part 1 |
| F3 | Certified per sky at 45 yr: detectable 1.8–2.1, twelve 4–5.5; right among certified ≥ 0.94 | **Holds.** 1.84 / 4.20 (old), 1.96 / 4.71 (new); lowest right-among-certified 0.956 | Part 1 |
| F4 | No row with twelve or fewer known exceeds 0.35 right up to 45 yr | **Holds for the paper's configuration** (largest: twelve with Earth terms removed, 0.331; heavy-binary case 0.310; perfect timing 0.302). It fails only where every pulsar is handed a prior of 10 pc or narrower | Parts 1, 4, 5 |
| F5 | 100- and 200-yr rows rise by more than the 45-yr rows | **Holds, weakly tested.** Against Job 61: twelve loudest +0.087 (100 yr) and +0.141 (200 yr), against +0.038 at 45 yr; detectable set +0.052 and +0.029, against +0.014. These compare different skies, 20 and 10 of them, and the 200-yr detectable row is already at 0.92–0.95 | Part 5 |

## What the code showed that the brief did not expect

- The amplitude of the old population was 3.07e-15, not 2.4e-15; hence the new skies.
- `s07` and `s14` of Job 57 scaled the number of binaries, not the strain. The ×0.7 and ×1.4 rows here scale the strain.
- At 45 yr the grid is not finer in the typical case (median ratio 1.00).
- With ×1.4 strain the upper-limit cut removes most of the gain in detectable binaries.

## Time taken

| Stage | Time |
|---|---|
| Old skies: 45-yr main, full | 6,649 s |
| Old skies: 20-yr main | 1,626 s |
| New skies: 200 skies generated | not timed; CPU, 5 processes at a time |
| New skies: first headline rows (20 and 45 yr, no "every candidate") | 714 s + 1,298 s |
| a. 45-yr main, full | 5,306 s |
| b. 30-yr, 15-yr, 20-yr "every candidate" on 50 skies | 1,420 s + 872 s + 384 s |
| c. Clean/realistic pairs at four spans, then figure | 1,611 s + about 3 min |
| e. Job 62 stack | 335 s |
| f. Variants and array sizes (16 runs) | 2,252 s |
| g. 100- and 200-yr spans | 322 s + 319 s |
| New-sky queue, wall clock | 4 h 07 min (23:15 to 03:22) |

The 12-hour rule was not reached; nothing was dropped.

## Not done

- σ_eff test of the per-bin model (needs Job 64 rerun on the new skies).
- "Every candidate" at 30, 20 and 15 yr on more than 50 skies, and at 100/200 yr (by instruction).
- 15-yr run on the old skies with the new template.
- `job66_extra.py` (Job 61 beside Job 66, key by key) was written for the old skies and was not run; the comparisons above replace it.
