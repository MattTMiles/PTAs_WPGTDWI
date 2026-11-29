# Job 64 — Does the frequency drift of the known binaries carry distance information the fit ignores?

Made at HEAD `2fcd956`. Configuration of Job 61 (holodeck skies 100–299, the real 135 pulsars, 100 ns, antenna patterns, known sets ranked by the common-background signal-to-noise ratio). Scripts: `job64_run.py` (Part 1), `job64_part2.py` (Part 2), `job64_tables.py`.

## Five lines

1. **Yes, it does, and it is not negligible at 45 years.** The pulsar-term frequency of a known binary changes by a median of 1.4 to 2.1 frequency bins across the ±3σ_d prior at 45 years (0.5 to 1.2 bins at 20 years). The expectation was below 0.05.
2. **Taking the brief's formula at face value, the frequency alone halves the prior width for 54% (detectable set) and 66% (twelve loudest) of pulsars at 45 years;** 4% and 8% at 20 years. Part 2 was triggered.
3. **Part 2, 45 years:** the fraction right rises from 0.064 to 0.099 (detectable set) and from 0.160 to 0.238 (twelve loudest). **At 20 years it does not move** (at most +0.006).
4. **Most of that gain comes from pulsar terms too weak to measure one at a time** (median signal-to-noise ratio below 1). Counting only pulsar terms with a ratio of 3 or more, the 45-year rise is +0.007 and +0.011. The truth lies between the two.
5. The paper's fit is therefore not quite the best case at 45 years. It is at 20 years.

## Where the brief and the code disagree

- **The brief's reading of the code is right:** frequency and amplitude of a known pulsar term are fixed at their values for the catalogue distance (`job50_common.py:303-308`); only the phase κL moves with the trial distance.
- **The expectation that the change is tiny is wrong for these skies.** The known binaries are heavy (observer-frame chirp masses of a few 10⁹ M☉ among the best pairs) and their chirp times at 15–30 nHz are a few thousand years, the same size as the light-travel delays. A prior range of ±3σ_d is hundreds of parsecs, so the look-back time changes by hundreds to thousands of years across it.
- **σ_f = √6/(2πTρ) is a large-signal formula.** Only 0.2% to 3% of pairs have ρ ≥ 3 (median ρ 0.4 to 0.8). Summing σ_L,f⁻² over all pairs is the Fisher-information bound, which a fit that let the frequency move with distance could approach only jointly, not pair by pair. I therefore give every result twice: every pair (the brief), and only pairs with ρ ≥ 3 (cautious).
- **Part 2, where the truth sits.** The brief says the narrower prior is "centred on the truth". I kept the truth a fair draw from the narrower prior instead: its offset is scaled by σ_eff/σ_d, as Job 61's prior-width slices do (`job61_common.py:72`). This is not generous. Pulsars whose width did not change reproduce Job 61 exactly (checked on sky 100: 80 and 85 pulsars).
- **Not measured:** the pulsar term's amplitude also changes with trial distance (as frequency to the power 7/3), and the timing-noise weight changes with frequency. Both add a little more information.

## Convention for ρ

ρ² = 2 Σ_bins |pulsar-term template|² / Pun, with Pun the noise the fit uses (`job54_common.py:94,99`: timing noise, faint background and the expected power of every unmodelled Earth and pulsar term of that sky). The fit's likelihood per bin is exp(−|d − m|²/Pun), so this is the usual matched-filter ratio (A²N/2σ² for a sinusoid in white noise), the one for which σ_f = √6/(2πTρ) holds. Code: `job64_run.py:38` (ρ) and `:43` (σ_L,f).

Other definitions: frequency change = [f_P(L_cat + 3σ_d) − f_P(L_cat − 3σ_d)] × T with the full chirp formula `job50_common.f_ret` (line 56); d f_P/dL is its analytic derivative at L_cat; the hook asserts that its f_P equals the fit's to 1 part in 10¹².

## Part 1 — frequency change across the prior, per (known binary, pulsar) pair

| Span | Known set | Pairs | Median [bins] | 90th pct | 99th pct | Maximum | Fraction > 0.1 bin | Fraction > 1 bin | Median ρ | Fraction with ρ ≥ 3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | 123930 | 2.14 | 7.19 | 15.5 | 37.1 | 0.912 | 0.668 | 0.797 | 0.033 |
| 45 yr | twelve loudest | 324000 | 1.38 | 6.22 | 13.1 | 37.1 | 0.866 | 0.569 | 0.582 | 0.014 |
| 20 yr | detectable set | 43875 | 1.17 | 3.4 | 7.55 | 16.5 | 0.890 | 0.545 | 0.695 | 0.010 |
| 20 yr | twelve loudest | 324000 | 0.501 | 2.48 | 5.33 | 16.5 | 0.766 | 0.341 | 0.375 | 0.002 |

## Part 1 — effective prior width per pulsar

"Per sky with σ_eff < 1 pc" is 2.00 in every row because two pulsars of the array already have σ_d below 1 pc; no other pulsar gets below 1 pc.

| Span | Known set | Median σ_eff/σ_d | 10th pct | Minimum | Fraction < 0.9 [95%] | Fraction < 0.5 [95%] | Fraction < 0.1 [95%] | Per sky with σ_eff < 1 pc | … of which σ_d ≥ 3 pc | Per sky with σ_d < 1 pc (for scale) |
|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | 0.466 | 0.186 | 0.0348 | 0.844 [0.825, 0.861] | 0.536 [0.507, 0.564] | 0.011 [0.008, 0.016] | 2.00 | 0.00 | 2.00 |
| 45 yr | detectable set, only pairs with ρ ≥ 3 | 1.000 | 0.931 | 0.0352 | 0.095 [0.077, 0.112] | 0.055 [0.043, 0.068] | 0.004 [0.002, 0.006] | 2.00 | 0.00 | 2.00 |
| 45 yr | twelve loudest | 0.374 | 0.169 | 0.0342 | 0.905 [0.900, 0.910] | 0.664 [0.643, 0.684] | 0.014 [0.010, 0.019] | 2.00 | 0.00 | 2.00 |
| 45 yr | twelve loudest, only pairs with ρ ≥ 3 | 1.000 | 0.850 | 0.0347 | 0.107 [0.088, 0.126] | 0.064 [0.051, 0.078] | 0.005 [0.003, 0.007] | 2.00 | 0.00 | 2.00 |
| 20 yr | detectable set | 0.964 | 0.617 | 0.124 | 0.362 [0.323, 0.397] | 0.044 [0.034, 0.055] | 0.000 [0.000, 0.000] | 2.00 | 0.00 | 2.00 |
| 20 yr | detectable set, only pairs with ρ ≥ 3 | 1.000 | 1.000 | 0.195 | 0.005 [0.003, 0.008] | 0.001 [0.000, 0.002] | 0.000 [0.000, 0.000] | 2.00 | 0.00 | 2.00 |
| 20 yr | twelve loudest | 0.840 | 0.528 | 0.122 | 0.630 [0.604, 0.654] | 0.080 [0.067, 0.094] | 0.000 [0.000, 0.000] | 2.00 | 0.00 | 2.00 |
| 20 yr | twelve loudest, only pairs with ρ ≥ 3 | 1.000 | 1.000 | 0.194 | 0.010 [0.006, 0.015] | 0.002 [0.001, 0.003] | 0.000 [0.000, 0.000] | 2.00 | 0.00 | 2.00 |

## Part 1 — the ten pairs with the smallest σ_L,f

Chirp mass is in the observer frame, from the chirp time the machine uses. J0437−4715 appears with a frequency change of 0.01–0.02 bins because its σ_d is 0.1 pc; its σ_L,f is small only because the binary is strong and evolving fast.

| Span | Known set | Sky | Pulsar | σ_d [pc] | Distance [pc] | Chirp mass, observer frame [M☉] | Earth-term f [nHz] | Pulsar-term f [nHz] | ρ | Change across prior [bins] | σ_L,f [pc] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | 195 | J0711-6830 | 21.2 | 106 | 6.89e+09 | 29.32 | 18.09 | 2.9 | 9.37 | 2.02 |
| 45 yr | detectable set | 195 | J1630+3734 | 25.9 | 88 | 6.89e+09 | 29.32 | 16.94 | 2.0 | 16.84 | 2.53 |
| 45 yr | detectable set | 253 | J0711-6830 | 21.2 | 106 | 3.65e+09 | 28.00 | 21.35 | 2.5 | 7.41 | 2.82 |
| 45 yr | detectable set | 121 | J1630+3734 | 25.9 | 88 | 5.53e+09 | 25.77 | 22.93 | 3.7 | 5.93 | 2.84 |
| 45 yr | detectable set | 195 | J0605+3757 | 43.0 | 215 | 6.89e+09 | 29.32 | 16.92 | 4.1 | 9.46 | 2.97 |
| 45 yr | detectable set | 252 | J0437-4715 | 0.1 | 157 | 5.62e+09 | 22.97 | 18.51 | 4.3 | 0.02 | 3.32 |
| 45 yr | detectable set | 195 | J0636-3044 | 19.4 | 237 | 6.89e+09 | 29.32 | 17.10 | 4.0 | 3.48 | 3.37 |
| 45 yr | detectable set | 253 | J0437-4715 | 0.1 | 157 | 3.65e+09 | 28.00 | 22.39 | 3.4 | 0.02 | 3.38 |
| 45 yr | detectable set | 203 | J1630+3734 | 25.9 | 88 | 5.62e+09 | 24.11 | 21.51 | 2.8 | 5.45 | 4.02 |
| 45 yr | detectable set | 143 | J1630+3734 | 25.9 | 88 | 4.19e+09 | 18.80 | 17.21 | 4.5 | 3.44 | 4.02 |
| 45 yr | twelve loudest | 195 | J0711-6830 | 21.2 | 106 | 6.89e+09 | 29.32 | 18.09 | 3.0 | 9.37 | 2 |
| 45 yr | twelve loudest | 195 | J1630+3734 | 25.9 | 88 | 6.89e+09 | 29.32 | 16.94 | 2.3 | 16.84 | 2.19 |
| 45 yr | twelve loudest | 121 | J1630+3734 | 25.9 | 88 | 5.53e+09 | 25.77 | 22.93 | 3.8 | 5.93 | 2.76 |
| 45 yr | twelve loudest | 253 | J0711-6830 | 21.2 | 106 | 3.65e+09 | 28.00 | 21.35 | 2.5 | 7.41 | 2.8 |
| 45 yr | twelve loudest | 195 | J0605+3757 | 43.0 | 215 | 6.89e+09 | 29.32 | 16.92 | 4.1 | 9.46 | 2.96 |
| 45 yr | twelve loudest | 195 | J0636-3044 | 19.4 | 237 | 6.89e+09 | 29.32 | 17.10 | 4.0 | 3.48 | 3.32 |
| 45 yr | twelve loudest | 252 | J0437-4715 | 0.1 | 157 | 5.62e+09 | 22.97 | 18.51 | 4.3 | 0.02 | 3.32 |
| 45 yr | twelve loudest | 253 | J0437-4715 | 0.1 | 157 | 3.65e+09 | 28.00 | 22.39 | 3.4 | 0.02 | 3.37 |
| 45 yr | twelve loudest | 182 | J1630+3734 | 25.9 | 88 | 4.01e+09 | 22.35 | 19.73 | 3.1 | 5.41 | 3.76 |
| 45 yr | twelve loudest | 143 | J1630+3734 | 25.9 | 88 | 4.19e+09 | 18.80 | 17.21 | 4.6 | 3.44 | 3.89 |
| 20 yr | detectable set | 195 | J0711-6830 | 21.2 | 106 | 6.89e+09 | 29.32 | 18.09 | 2.0 | 4.17 | 6.76 |
| 20 yr | detectable set | 195 | J1630+3734 | 25.9 | 88 | 6.89e+09 | 29.32 | 16.94 | 1.4 | 7.48 | 8.26 |
| 20 yr | detectable set | 121 | J1630+3734 | 25.9 | 88 | 5.53e+09 | 25.77 | 22.93 | 2.6 | 2.63 | 9.16 |
| 20 yr | detectable set | 253 | J0711-6830 | 21.2 | 106 | 3.65e+09 | 28.00 | 21.35 | 1.6 | 3.30 | 10.2 |
| 20 yr | detectable set | 195 | J0605+3757 | 43.0 | 215 | 6.89e+09 | 29.32 | 16.92 | 2.5 | 4.21 | 11 |
| 20 yr | detectable set | 253 | J0437-4715 | 0.1 | 157 | 3.65e+09 | 28.00 | 22.39 | 2.3 | 0.01 | 11.4 |
| 20 yr | detectable set | 252 | J0437-4715 | 0.1 | 157 | 5.62e+09 | 22.97 | 18.51 | 2.8 | 0.01 | 11.5 |
| 20 yr | detectable set | 195 | J0636-3044 | 19.4 | 237 | 6.89e+09 | 29.32 | 17.10 | 2.4 | 1.54 | 12.3 |
| 20 yr | detectable set | 203 | J1630+3734 | 25.9 | 88 | 5.62e+09 | 24.11 | 21.51 | 1.9 | 2.42 | 13.6 |
| 20 yr | detectable set | 195 | J0437-4715 | 0.1 | 157 | 6.89e+09 | 29.32 | 15.60 | 1.4 | 0.01 | 14.1 |
| 20 yr | twelve loudest | 195 | J0711-6830 | 21.2 | 106 | 6.89e+09 | 29.32 | 18.09 | 2.0 | 4.17 | 6.56 |
| 20 yr | twelve loudest | 195 | J1630+3734 | 25.9 | 88 | 6.89e+09 | 29.32 | 16.94 | 1.4 | 7.48 | 8.17 |
| 20 yr | twelve loudest | 121 | J1630+3734 | 25.9 | 88 | 5.53e+09 | 25.77 | 22.93 | 2.6 | 2.63 | 9.08 |
| 20 yr | twelve loudest | 253 | J0711-6830 | 21.2 | 106 | 3.65e+09 | 28.00 | 21.35 | 1.6 | 3.30 | 10 |
| 20 yr | twelve loudest | 195 | J0605+3757 | 43.0 | 215 | 6.89e+09 | 29.32 | 16.92 | 2.5 | 4.21 | 10.8 |
| 20 yr | twelve loudest | 253 | J0437-4715 | 0.1 | 157 | 3.65e+09 | 28.00 | 22.39 | 2.3 | 0.01 | 11.3 |
| 20 yr | twelve loudest | 252 | J0437-4715 | 0.1 | 157 | 5.62e+09 | 22.97 | 18.51 | 2.8 | 0.01 | 11.5 |
| 20 yr | twelve loudest | 195 | J0636-3044 | 19.4 | 237 | 6.89e+09 | 29.32 | 17.10 | 2.5 | 1.54 | 12.1 |
| 20 yr | twelve loudest | 143 | J1630+3734 | 25.9 | 88 | 4.19e+09 | 18.80 | 17.21 | 3.0 | 1.53 | 13.3 |
| 20 yr | twelve loudest | 182 | J1630+3734 | 25.9 | 88 | 4.01e+09 | 22.35 | 19.73 | 2.0 | 2.41 | 13.3 |

## Part 2 — Job 61 headline rows with prior width σ_eff (200 skies, timing ×1)

| Span | Known set | Fraction right, Job 61 [95%] | Fraction right, prior σ_eff [95%] | Change | Certified per sky (p = 0.1), Job 61 | Certified per sky, prior σ_eff | Certified and right, Job 61 | Certified and right, prior σ_eff |
|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set, every pair | 0.064 [0.057, 0.071] | 0.099 [0.088, 0.110] | +0.035 | 1.72 | 2.02 | 0.965 | 0.965 |
| 45 yr | detectable set, only pairs with ρ ≥ 3 | 0.064 [0.057, 0.071] | 0.071 [0.063, 0.079] | +0.007 | 1.72 | 1.85 | 0.965 | 0.962 |
| 45 yr | twelve loudest, every pair | 0.160 [0.151, 0.168] | 0.238 [0.225, 0.251] | +0.078 | 3.45 | 5.46 | 0.974 | 0.970 |
| 45 yr | twelve loudest, only pairs with ρ ≥ 3 | 0.160 [0.151, 0.168] | 0.170 [0.160, 0.181] | +0.011 | 3.45 | 4.18 | 0.974 | 0.975 |
| 20 yr | detectable set, every pair | 0.020 [0.019, 0.022] | 0.021 [0.019, 0.023] | +0.000 | 0.97 | 0.97 | 0.985 | 0.985 |
| 20 yr | detectable set, only pairs with ρ ≥ 3 | 0.020 [0.019, 0.022] | 0.020 [0.019, 0.022] | -0.000 | 0.97 | 0.97 | 0.985 | 0.985 |
| 20 yr | twelve loudest, every pair | 0.067 [0.063, 0.071] | 0.072 [0.068, 0.077] | +0.006 | 1.29 | 1.29 | 0.992 | 0.992 |
| 20 yr | twelve loudest, only pairs with ρ ≥ 3 | 0.067 [0.063, 0.071] | 0.067 [0.063, 0.071] | +0.000 | 1.29 | 1.29 | 0.992 | 0.992 |

"Certified and right" is the fraction of certified pulsars that are right (0.9 claimed).

## Verdicts

| | Expectation | Verdict |
|---|---|---|
| C1 | Median frequency change below 0.05 bins, both sets, both spans | **Wrong.** 2.14 and 1.38 bins at 45 yr; 1.17 and 0.50 bins at 20 yr |
| C2 | Fewer than 1% of pulsars with σ_eff < 0.5 σ_d; none below 1 pc unless σ_d is already a few parsecs | **First half wrong** (54% and 66% at 45 yr, 4% and 8% at 20 yr; with ρ ≥ 3 only: 5.5%, 6.4%, 0.1%, 0.2%). **Second half holds** |
| C3 | Part 2 not triggered; if it is, the rise is below 0.02 | **Wrong at 45 yr on the brief's formula** (+0.035 and +0.078). Holds at 20 yr (≤ +0.006) and, with ρ ≥ 3 only, at 45 yr (+0.007 and +0.011) |

## What this means for the paper

- At 20 years the claim of a best case stands as it is.
- At 45 years the fit leaves information out. The honest statement is a range: twelve loudest 0.160 to between 0.17 and 0.24; detectable set 0.064 to between 0.07 and 0.10. The upper ends treat a Fisher bound built from weak signals as achieved.
- Settling where in the range the truth lies needs the fit itself to move the pulsar-term frequency with the trial distance. That is a change to the fit and was not done here.

## Files

- `PAPER_figures/paper/job64_chirp_information.csv`: one row per pulsar per sky per known set per span (108,000 rows).
- `PAPER_figures/paper/job64_top_pairs.csv`, `job64_part2_sigma_eff.csv`.
- `job64_data/job64.json`, `T_*.md`; per-sky parts in `job64_data/parts_*`, `parts2_*` (not staged).

## Time

Part 1: 21:40 to 21:54 (14 minutes; runs 5.5 and 4.8 minutes on 4 workers). Part 2: runs 9.5 and 7 minutes, finished 22:17; tables and report at 22:34 (the wait between was mine: a watcher that never fired).
