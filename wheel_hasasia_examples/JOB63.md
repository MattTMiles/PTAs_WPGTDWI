# Job 63 — data for the Letter's first two figures

Written 2026-11-27. Repository `HSYMT`, branch `MM_playground`, HEAD `d3c8588`; files staged, nothing committed. Figure data only. Configuration exactly as Job 61: standard holodeck skies 100–299, the 135 real pulsars, 100 ns, antenna patterns on, twelve loudest binaries known, timing ×1. Spans 15, 20, 30, 45 years.

## Five lines

1. **Figure pulsar: J1629−6902**, distance 1,326 pc, σ_d 226 pc, K = 1,395 (array medians 1,269 pc, 232 pc). **Sky 100, no sky skipped.**
2. **Its outcome is the wanted one at every span:** clean sky right (peak at 0.00 pc), realistic sky wrong (tallest peak 311–497 pc from the truth).
3. **That outcome is typical: 86% of all pulsar cases at 20 years** [84.6%, 87.1%]; 85% at 15, 86% at 30, 82% at 45 years.
4. **Binaries holding more than 10% of their bin, per pulsar, at 15 against 45 years:** 51 against 150 as Earth terms (a third), 26 against 97 as pulsar terms.
5. All files are in `PAPER_figures/paper/` and listed in its README.

## Where the prompt and the code disagree

- **"Clean" as step 1 of the running tally has the pulsar term's time delay off.** Its peaks then sit at slightly different spacings from the realistic sky's, which would confuse a figure that overlays the two. Both are delivered: `clean` (known binaries and timing noise only, time delay **on**, same templates as the realistic sky; new variant `q1on`, `job63_common.py:13`) and `clean_tally_step1` (time delay off). The sky rule required both to be right. Fractions are given for both; they differ by under 0.01.
- **The Job 62 histograms could not be reused.** They started at share 10⁻⁴ and kept no per-pulsar counts in bins, so the shares were collected again at all four spans (`job63_common.Stack63`), in the same pass as the fits.
- **Bins are 1/span wide**, so a "share of its bin" at 15 years refers to a bin three times wider than at 45 years. The shares fall with shorter span for that reason.
- **The clean-sky log-likelihood is hundreds to thousands deep; the realistic one varies by a few units.** In the window the two cannot share a linear axis; each is given relative to its own maximum.

## The figure pulsar

Rule: smallest sum of squared differences from the array's median in log distance and log σ_d. Runners-up: J1745+1017, J0709+0458. Fits checked against the 200-sky run at every span (same right/wrong flags).

| Span | Clean (delay on) | Clean (tally step 1) | Realistic | Realistic: log-posterior at the truth below the maximum | Median share of its bins, twelve known pulsar terms (fit definition) | Detectable binaries on this sky | This pulsar over 200 skies: clean right | realistic right | clean right, realistic wrong |
|---|---|---|---|---|---|---|---|---|---|
| 15 yr | right (0.00 pc) | right (0.00 pc) | **wrong** (+446 pc) | -2.5 | 0.052 | 3 | 0.94 | 0.040 | 0.90 |
| 20 yr | right (0.00 pc) | right (0.00 pc) | **wrong** (+311 pc) | -2.6 | 0.073 | 3 | 0.95 | 0.005 | 0.95 |
| 30 yr | right (0.00 pc) | right (0.00 pc) | **wrong** (+459 pc) | -4.1 | 0.123 | 3 | 0.96 | 0.075 | 0.89 |
| 45 yr | right (0.00 pc) | right (0.00 pc) | **wrong** (+497 pc) | -3.1 | 0.154 | 6 | 1.00 | 0.135 | 0.86 |

**How typical is "right in the clean sky, wrong in the realistic one"?** All 135 pulsars × 200 skies, twelve known:

| Span | Clean sky | Clean right | Realistic right | Clean right, realistic wrong [95%] | Both right | Both wrong | Clean wrong, realistic right |
|---|---|---|---|---|---|---|---|
| 15 yr | clean (time delay on) | 0.897 | 0.049 | 0.848 [0.834, 0.863] | 0.048 | 0.103 | 0.001 |
| 15 yr | clean (tally step 1, time delay off) | 0.887 | 0.049 | 0.840 [0.824, 0.855] | 0.048 | 0.111 | 0.001 |
| 20 yr | clean (time delay on) | 0.925 | 0.067 | 0.859 [0.846, 0.871] | 0.066 | 0.074 | 0.001 |
| 20 yr | clean (tally step 1, time delay off) | 0.918 | 0.067 | 0.853 [0.839, 0.866] | 0.066 | 0.081 | 0.001 |
| 30 yr | clean (time delay on) | 0.960 | 0.102 | 0.858 [0.848, 0.868] | 0.101 | 0.040 | 0.000 |
| 30 yr | clean (tally step 1, time delay off) | 0.950 | 0.102 | 0.849 [0.838, 0.859] | 0.101 | 0.049 | 0.001 |
| 45 yr | clean (time delay on) | 0.978 | 0.160 | 0.819 [0.809, 0.828] | 0.159 | 0.022 | 0.000 |
| 45 yr | clean (tally step 1, time delay off) | 0.972 | 0.160 | 0.813 [0.803, 0.822] | 0.159 | 0.028 | 0.001 |

## Part 1 — likelihood against trial distance

`paper/fig1_likelihood_surfaces.json` (quick look: `fig1_likelihood_surfaces.png`). Code: `job63_fig.py`, hook `job63_common.Surf` (`job63_common.py:49-66`), which calls the fit's own `job54_common.stat_fft`; quoted: `lnL = H.stat_fft(B, Gd, G, var, n, d, Pun); ... S = lnL-Lg**2/(2*sd**2)`.

- Per span and per case (`realistic`, `clean`, `clean_tally_step1`): `whole_range` (prior range ±3σ_d = ±678 pc, 27,113 grid points at 0.05 pc, block maximum over 7 points → 3,873 points) and `window` (±15 pc about the truth, full resolution, 601 points). Each holds `offset_pc` (trial minus true distance), `S` (log-posterior), `lnL` (log-likelihood without the prior), each relative to its own maximum, and `prior`.
- Also: `tallest_peak_offset_pc`, `tallest_likelihood_peak_offset_pc`, `right`, grid step, block size, the truth's offset from the prior centre (−343 pc).
- `known_binaries` (twelve per span): Earth-term and pulsar-term frequency, angle to the pulsar, peak spacing with and without the time delay, power kept, antenna gain, share of its bin as an Earth term and as a pulsar term (nearest bin, as Figure 2), and the share as the fit sees it (Job 61 Part 4.1).

The twelve at 20 years:

| Rank | Detectable | f Earth [nHz] | f pulsar [nHz] | Angle [deg] | Peak spacing [pc] | Share as Earth term | Share as pulsar term | Share in the fit |
|---|---|---|---|---|---|---|---|---|
| 1 | yes | 13.85 | 12.78 | 72 | 1.10 | 0.626 | 0.633 | 0.637 |
| 2 | yes | 16.23 | 14.55 | 56 | 1.54 | 0.277 | 0.144 | 0.334 |
| 3 | yes | 15.18 | 11.48 | 65 | 1.45 | 0.506 | 0.412 | 0.350 |
| 4 |  | 21.78 | 14.01 | 86 | 0.75 | 0.304 | 0.017 | 0.055 |
| 5 |  | 19.06 | 13.57 | 142 | 0.40 | 0.038 | 0.001 | 0.004 |
| 6 |  | 5.84 | 5.65 | 94 | 1.60 | 0.091 | 0.084 | 0.061 |
| 7 |  | 5.28 | 5.12 | 72 | 2.78 | 0.066 | 0.062 | 0.084 |
| 8 |  | 6.31 | 6.17 | 41 | 6.52 | 0.067 | 0.064 | 0.072 |
| 9 |  | 4.91 | 4.87 | 124 | 1.27 | 0.009 | 0.009 | 0.013 |
| 10 |  | 7.52 | 7.25 | 67 | 2.21 | 0.092 | 0.085 | 0.074 |
| 11 |  | 12.83 | 12.38 | 83 | 0.90 | 0.029 | 0.027 | 0.067 |
| 12 |  | 4.41 | 4.39 | 40 | 9.24 | 0.097 | 0.096 | 0.114 |

## Part 2 — the binaries this pulsar sees

`paper/fig2_dotplot_15yr.json`, `fig2_dotplot_20yr.json`, `fig2_dotplot_30yr.json`, `fig2_dotplot_45yr.json`: J1629−6902, sky 100, format of `fig2_dotplot.json` (bins and the 3,000 strongest sources plus every candidate, to 100 nHz; `marked_as` = `detectable` or `twelve_only`). Bins are 1/span wide. Job 61's `fig2_dotplot.json` (J1603−7202, 45 years) is unchanged.

## Part 3 — histograms over the whole run

`paper/fig2_stacked_histograms.csv` (quick look `.png`): span, version (all binaries; Earth-term frequency at or below 33 nHz), term, 60 logarithmic bins of share from 10⁻⁵ to 1, mean binaries per pulsar in the bin, 16–84% over the 27,000 pulsar cases. Check: the 45-year counts above 10% and 50% equal Job 62's (150.4, 30.3).

## Tables: figure pulsar beside the array mean

Number of binaries holding more than the stated share of their bin. Figure pulsar on sky 100; array mean over 135 pulsars × 200 skies.

### 15 years

| Binaries | Holding | As Earth terms: J1629-6902 | array mean | As pulsar terms: J1629-6902 | array mean | Array mean, Earth ÷ pulsar |
|---|---|---|---|---|---|---|
| all binaries | more than 1% | 263 | 288.1 | 192 | 212.0 | 1.36 |
| all binaries | more than 10% | 49 | 51.5 | 21 | 26.4 | 1.95 |
| all binaries | more than 50% | 11 | 9.41 | 3 | 2.57 | 3.66 |
| at or below 33 nHz | more than 1% | 74 | 92.4 | 60 | 75.0 | 1.23 |
| at or below 33 nHz | more than 10% | 8 | 10.7 | 7 | 6.55 | 1.63 |
| at or below 33 nHz | more than 50% | 2 | 0.97 | 1 | 0.29 | 3.38 |

### 20 years

| Binaries | Holding | As Earth terms: J1629-6902 | array mean | As pulsar terms: J1629-6902 | array mean | Array mean, Earth ÷ pulsar |
|---|---|---|---|---|---|---|
| all binaries | more than 1% | 348 | 377.2 | 284 | 287.0 | 1.31 |
| all binaries | more than 10% | 63 | 68.4 | 36 | 37.4 | 1.83 |
| all binaries | more than 50% | 14 | 12.9 | 3 | 3.99 | 3.24 |
| at or below 33 nHz | more than 1% | 107 | 123.3 | 98 | 102.5 | 1.20 |
| at or below 33 nHz | more than 10% | 9 | 14.7 | 7 | 9.48 | 1.55 |
| at or below 33 nHz | more than 50% | 3 | 1.48 | 1 | 0.51 | 2.89 |

### 30 years

| Binaries | Holding | As Earth terms: J1629-6902 | array mean | As pulsar terms: J1629-6902 | array mean | Array mean, Earth ÷ pulsar |
|---|---|---|---|---|---|---|
| all binaries | more than 1% | 527 | 548.4 | 432 | 435.2 | 1.26 |
| all binaries | more than 10% | 100 | 101.9 | 57 | 60.4 | 1.69 |
| all binaries | more than 50% | 26 | 19.9 | 8 | 7.17 | 2.78 |
| at or below 33 nHz | more than 1% | 172 | 183.2 | 154 | 156.5 | 1.17 |
| at or below 33 nHz | more than 10% | 20 | 22.9 | 16 | 15.6 | 1.46 |
| at or below 33 nHz | more than 50% | 5 | 2.46 | 4 | 1.02 | 2.42 |

### 45 years

| Binaries | Holding | As Earth terms: J1629-6902 | array mean | As pulsar terms: J1629-6902 | array mean | Array mean, Earth ÷ pulsar |
|---|---|---|---|---|---|---|
| all binaries | more than 1% | 775 | 793.6 | 659 | 658.2 | 1.21 |
| all binaries | more than 10% | 153 | 150.4 | 104 | 96.9 | 1.55 |
| all binaries | more than 50% | 35 | 30.3 | 12 | 12.6 | 2.40 |
| at or below 33 nHz | more than 1% | 287 | 273.2 | 251 | 239.7 | 1.14 |
| at or below 33 nHz | more than 10% | 33 | 35.5 | 27 | 25.6 | 1.38 |
| at or below 33 nHz | more than 50% | 5 | 4.16 | 6 | 1.93 | 2.15 |

## Verdicts

| Expectation | Result | Verdict |
|---|---|---|
| At 15 years about a third as many binaries hold more than 10% of their bin as at 45 years | Earth terms 51.5 against 150.4 (0.34); at or below 33 nHz 10.7 against 35.5 (0.30). Pulsar terms 0.27 and 0.26 | **Holds** |
| Clean-right, realistic-wrong covers most cases at 20 years | 0.859 [0.846, 0.871]. 15 yr 0.848; 30 yr 0.858; 45 yr 0.819 | **Holds** |

## Time

00:02–00:35. Code 6 min; four spans × 200 skies 27 min on the GPU (four workers), the figure-pulsar pass alongside; tables and report 4 min.

## Files

Deliverables in `PAPER_figures/paper/`: `fig1_likelihood_surfaces.json`, `.png`; `fig2_dotplot_{15,20,30,45}yr.json`; `fig2_stacked_histograms.csv`, `.png`; README updated. Code: `job63_common.py`, `job63_run.py`, `job63_fig.py`, `job63_tables.py`. Logs `job63_logs/`; summaries `job63_data/job63.json`, `fig.json`. Per-sky parts `job63_data/parts_*` not staged.
