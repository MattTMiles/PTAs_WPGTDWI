# Job 62 — Earth-term against pulsar-term share, stacked over the paper run

Written 2026-11-26. Repository `HSYMT`, branch `MM_playground`, HEAD `d3c8588`; files staged, nothing committed. Figure data only; no fits. Configuration exactly as Job 61, 45 years: 200 holodeck skies × 135 real pulsars = 27,000 pulsar cases, 100 ns, antenna patterns on (the fit's draw). About 141,000 binaries per pulsar.

## Five lines

1. **A binary holding more than half its bin as an Earth term holds a median 0.29 of its bin as a pulsar term** (0.40 if its Earth-term frequency is at or below 33 nHz; 0.44 for the twelve loudest).
2. **The number of binaries per pulsar above half a bin falls by a factor 2.1–2.4** from Earth term to pulsar term: 30.3 → 12.6 (all), 4.2 → 1.9 (at or below 33 nHz), 2.5 → 1.2 (twelve loudest).
3. **Above a tenth of a bin the fall is milder:** 150 → 97 (factor 1.55), 35.5 → 25.7 (1.38), 8.7 → 6.8 (1.28).
4. **Most binaries barely move:** the histogram is concentrated on the diagonal; the fall comes from the strong, high-frequency ones.
5. **Twelve loudest, median share:** 0.24 as Earth terms, 0.13 as pulsar terms.

## Where the prompt and the code disagree

- **"All binaries" is dominated by bins above 33 nHz.** Of the 30 binaries per pulsar above half a bin, 26 have Earth-term frequency above 33 nHz, where a 45-year bin often holds one binary. The version at or below 33 nHz is the one comparable with the fit's band.
- **The expectations came from one pulsar on one sky.** Both are too pessimistic (below).
- **Underflow.** The two-dimensional histogram has one extra bin on each axis, 0 to 10⁻⁴, so every pair is counted. The conditional file starts at 10⁻⁴.
- **Percentiles for "all" and "at or below 33 nHz"** are read from fine histograms (3.8 × 10⁹ pairs cannot be kept): resolution 0.01 dex in share. The twelve loudest and the detectable set are exact.

## The table

Share as in `fig2_dotplot.json`. "Pairs per pulsar" = mean number of binaries per pulsar in that band. The last four columns are per version, not per band. Counts: `paper/fig2_stacked_counts.csv`.

| Version | Share as an Earth term | Pairs per pulsar | Median share as a pulsar term | Median ratio (pulsar ÷ Earth share) | Per pulsar above 0.1: Earth terms | pulsar terms | Per pulsar above 0.5: Earth terms | pulsar terms |
|---|---|---|---|---|---|---|---|---|
| all binaries (Earth-term frequency <= 100 nHz) | above 0.5 | 30.266 | 0.291 | 0.42 | 150.37 | 96.98 | 30.266 | 12.636 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.2–0.5 | 53.800 | 0.125 | 0.42 | 150.37 | 96.98 | 30.266 | 12.636 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.1–0.2 | 66.308 | 0.069 | 0.50 | 150.37 | 96.98 | 30.266 | 12.636 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.03–0.1 | 217.736 | 0.031 | 0.67 | 150.37 | 96.98 | 30.266 | 12.636 |
| Earth-term frequency <= 33 nHz | above 0.5 | 4.159 | 0.395 | 0.59 | 35.49 | 25.70 | 4.159 | 1.938 |
| Earth-term frequency <= 33 nHz | 0.2–0.5 | 12.561 | 0.201 | 0.68 | 35.49 | 25.70 | 4.159 | 1.938 |
| Earth-term frequency <= 33 nHz | 0.1–0.2 | 18.769 | 0.104 | 0.87 | 35.49 | 25.70 | 4.159 | 1.938 |
| Earth-term frequency <= 33 nHz | 0.03–0.1 | 72.532 | 0.037 | 0.96 | 35.49 | 25.70 | 4.159 | 1.938 |
| twelve loudest | above 0.5 | 2.521 | 0.437 | 0.64 | 8.66 | 6.75 | 2.521 | 1.220 |
| twelve loudest | 0.2–0.5 | 4.213 | 0.238 | 0.87 | 8.66 | 6.75 | 2.521 | 1.220 |
| twelve loudest | 0.1–0.2 | 1.928 | 0.108 | 0.82 | 8.66 | 6.75 | 2.521 | 1.220 |
| twelve loudest | 0.03–0.1 | 1.600 | 0.033 | 0.58 | 8.66 | 6.75 | 2.521 | 1.220 |
| detectable set (subset of the twelve) | above 0.5 | 1.951 | 0.470 | 0.66 | 3.87 | 3.04 | 1.951 | 0.981 |
| detectable set (subset of the twelve) | 0.2–0.5 | 1.544 | 0.272 | 0.88 | 3.87 | 3.04 | 1.951 | 0.981 |
| detectable set (subset of the twelve) | 0.1–0.2 | 0.377 | 0.061 | 0.42 | 3.87 | 3.04 | 1.951 | 0.981 |
| detectable set (subset of the twelve) | 0.03–0.1 | 0.334 | 0.019 | 0.32 | 3.87 | 3.04 | 1.951 | 0.981 |

## Verdicts

| Expectation | Result | Verdict |
|---|---|---|
| Earth-term share above 0.5 → median 0.1–0.25 as a pulsar term | 0.29 (all), 0.40 (≤ 33 nHz), 0.44 (twelve), 0.47 (detectable set) | **Wrong**, the pulsar term keeps more |
| Number per pulsar above half a bin falls by a factor 3 to 8 | 2.4 (all), 2.1 (≤ 33 nHz), 2.1 (twelve), 2.0 (detectable set) | **Wrong**, factor about 2 |
| Twelve loudest: much milder fall (median 0.21 → 0.14) | Median 0.24 → 0.13. Above half a bin the fall is the same factor 2.1; above a tenth it is milder (1.28 against 1.55) | **Median right; "much milder" holds only at the lower threshold** |

## Does this share differ from Job 61 Part 4.1?

Yes, in definition; little in value.

| | Part 4.1 (`job61_common.py`, `Joint61.psr`) | Here (`job62_stack.py`, `Stack.psr`; = `fig2_dotplot.json`) |
|---|---|---|
| Bins | All bins, weighted by the term's leakage profile | Nearest bin only |
| Denominator | Own power + what the reference fit leaves unmodelled (unknown Earth and pulsar terms, faint background, timing noise) | Everything in the bin: all Earth terms, all pulsar terms, faint background; no timing noise |
| Known binaries' Earth terms, other known pulsar terms | Excluded | Included |

Same 324,000 (pulsar, binary) pairs of the twelve loudest, pair by pair:

| Term | Median, Part 4.1 | Median, here | Here ÷ Part 4.1, median (16th–84th pct) | Within a factor 2 | Correlation of logs |
|---|---|---|---|---|---|
| Pulsar term | 0.138 | 0.134 | 1.00 (0.67–1.35) | 0.89 | 0.976 |
| Earth term | 0.213 | 0.241 | 1.10 (0.75–1.91) | 0.81 | 0.947 |

## Tests

- J1603−7202 on sky 100: the twelve shares agree with `fig2_dotplot.json` to 2 × 10⁻⁸ (both terms).
- `stack.psr` quoted: `sE = PE/tot[bE]; sP = PP/tot[bP]`, with `tot = np.bincount(bE, weights=PE, minlength=nb)+np.bincount(bP, weights=PP, minlength=nb)+2.0*np.atleast_1d(loc["bsea"](fb))*rt`.

## Files

In `PAPER_figures/paper/` (listed in its README, HEAD in every header): `fig2_stacked_pairs.csv`, `fig2_stacked_conditional.csv`, `fig2_stacked_counts.csv`, `fig2_stacked.png` (quick look). Code: `job62_stack.py`. Logs: `job62_logs/`. Summary: `job62_data/job62.json`. Per-sky parts `job62_data/parts/` not staged.

## Time

23:05–23:20: code and one-sky test 4 min, 200 skies 8 min on the GPU (three workers), tables 2 min.
