# JOB 58a — Part B: certification on the map

HEAD: `31d823b` (branch `MM_playground`); Job 58a files uncommitted. Written 2026-11-25. No simulated skies, no pulsar array, nothing from Job 57. CPU only (5 cores, shared with Job 57): grid 13 min, table rows 7 min; two earlier passes (29 + 11 min, 28 + 11 min) were discarded for the reasons in "Checks".

## Five-line summary

1. **The certified region is smaller than the right region by a factor 1.5 to 4.7 in prior width**, growing with the share. For 12 binaries at a share of 0.3: 90% are right out to 0.60 pc, 90% are certified (p = 0.1) only to 0.19 pc: **3.2 times smaller**.
2. **For shares of 0.2 or less the certified region is the region where the prior alone already decides** (90% from the prior at 0.15 pc; certified to 0.11–0.14 pc for 4 to 30 binaries).
3. **The exact certification is honest:** among certified pulsars the fraction right equals the claimed probability to within sampling error in every panel (p = 0.1: 98.5–99.7% right; p = 0.01: 99.86–99.98%).
4. **The margin gate used on the skies certifies a set, not a pulsar**, and tracks "right", not "certified": its 90% contour lies on the 90%-right contour. It is the weaker statement.
5. **At p = 0.01 the certified region shrinks again** by a further factor 2 to 4 in prior width (12 binaries, share 0.5: 0.67 pc against 2.8 pc at p = 0.1 and 11.6 pc for "right").

## Where the prompt and the code disagree

- **"In this experiment … this probability is exact"** is true only if the distance grid resolves the likelihood peaks. On the Job 53 grid (step λ/6) it does not at high share and few binaries: peaks are narrower than the step, and the grid-sampled probability was over-confident (2 and 4 binaries: purity below the claim by up to 30 to 50 standard errors in some cells). Fixed by drawing the true distance on the grid itself, so the discrete posterior is exact. The grid step (≤ 0.05 pc) is far below the 0.25 pc tolerance, so nothing physical changes.
- **The window.** `job52_rest.py:25` and the Job 53 heatmap count grid points within ceil(0.25 pc / step) of the peak, which is ±0.27 pc at a typical step, while "right" is tested at ±0.25 pc. For the exact certification both must be the same event; here both use the grid points within floor(0.25 pc / step).
- **The gate "certified" fraction can exceed the fraction right.** With 85% right, the gate keeps the 94% of pulsars with the largest margins, which are 90% pure. That is what "90% purity" means for a set; it is not a statement about any one pulsar.

## Set-up

Source: `job58a_heatmap.py` (modes `grid`, `rows`), `job58a_post.py` → `job58a_logs/heat_grid.log`, `heat_rows.log`, `post.log`; data `job58a_data/heat_grid.npz`, `heat_rows.json`.

- **Data.** N binaries, each alone in its bin with share β: z_k = e^{iκ_k L}(1 + C_k), C_k complex Gaussian with power (1 − β)/β. No timing noise, no template error.
- **Binaries.** Frequency log-uniform in 2–30 nHz, drawn afresh for every binary and realisation (not from the old source lists). Angle to the pulsar: cos μ uniform in (−0.9, 0.9). Tooth constant κ = 2πf(1 − cos μ)/c, rounded to the FFT grid; data and fit use the same rounded value.
- **Fit.** S(L) = (2/P) Σ Re(z_k e^{−iκ_k L}) − L²/2σ_d², P = (1 − β)/β, on a grid of step min(0.05 pc, shortest tooth spacing ÷ 6) across ±3σ_d. This is the joint fit for one source per bin.
- **Grid.** σ_d: 20 log steps, 0.1 to 300 pc. β: 20 values from 0.02 to 0.98, equal steps in ln[β/(1 − β)]. N = 2, 4, 8, 12, 20, 30. **2,000 realisations per cell** (standard error at most 0.011).
- **Three fractions per cell.**
  1. **Right:** tallest peak within 0.25 pc of the truth.
  2. **Certified, exact:** posterior probability within 0.25 pc of the tallest peak (normalised e^S over the prior range) at least 1 − p, for p = 0.1 and 0.01.
  3. **Certified, by the gate:** margin between the tallest peak and the best value more than 0.25 pc away; threshold set on the first 1,000 realisations of the cell as the lowest margin whose set is still 90% pure; fraction passing measured on the other 1,000.

## Results

### The table asked for: prior width at which 90% are right, and at which 90% are certified

Dedicated rows: 40 log steps in σ_d, 2,000 realisations each. Widths in pc. The prior alone gives 90% right at 0.152 pc.

**N = 12**

| β | 90% right | 90% certified, p = 0.1 | right ÷ certified | 90% certified, p = 0.01 | 90% pass the gate |
|---|---|---|---|---|---|
| 0.1 | 0.17 | 0.11 | 1.5 | below 0.1 | 0.20 |
| 0.2 | 0.24 | 0.13 | 1.8 | below 0.1 | 0.35 |
| **0.3** | **0.60** | **0.19** | **3.2** | 0.11 | 0.83 |
| 0.5 | 11.6 | 2.8 | 4.2 | 0.67 | 23 |
| 0.8 | beyond 300 | beyond 300 | — | beyond 300 | beyond 300 |

**N = 4 and N = 30, for comparison**

| N | β | 90% right | 90% certified, p = 0.1 | right ÷ certified | p = 0.01 | gate |
|---|---|---|---|---|---|---|
| 4 | 0.1 | 0.16 | 0.12 | 1.3 | below 0.1 | 0.16 |
| 4 | 0.2 | 0.16 | 0.12 | 1.4 | below 0.1 | 0.18 |
| 4 | 0.3 | 0.19 | 0.12 | 1.5 | below 0.1 | 0.20 |
| 4 | 0.5 | 0.28 | 0.14 | 2.0 | below 0.1 | 0.42 |
| 4 | 0.8 | 2.4 | 0.74 | 3.2 | 0.30 | 3.4 |
| 30 | 0.1 | 0.28 | 0.14 | 2.0 | below 0.1 | 0.32 |
| 30 | 0.2 | 2.3 | 0.54 | 4.3 | 0.15 | 6.0 |
| 30 | 0.3 | 45 | 9.5 | 4.7 | 2.3 | 115 |
| 30 | 0.5, 0.8 | beyond 300 | beyond 300 | — | beyond 300 | beyond 300 |

**One sentence:** the certified region is 1.5 to 4.7 times narrower in prior width than the right region wherever the right region extends past what the prior alone decides (for 12 binaries: 3.2 times at a share of 0.3, 4.2 times at 0.5), and requiring p = 0.01 narrows it by another factor 2 to 4.

### How much of the map (cells of the 20 × 20 grid with at least 90%)

| N | Right | Certified, p = 0.1 | Certified, p = 0.01 | Pass the gate |
|---|---|---|---|---|
| 2 | 61 | 37 | 16 | 72 |
| 4 | 120 | 90 | 60 | 136 |
| 8 | 197 | 175 | 151 | 208 |
| 12 | 225 | 203 | 184 | 231 |
| 20 | 253 | 234 | 215 | 261 |
| 30 | 274 | 256 | 238 | 281 |

On the map the three contours run parallel: at a given prior width, certification at p = 0.1 needs a share about 0.05 to 0.1 higher than "right" does, and p = 0.01 about 0.1 to 0.15 higher.

## Checks

**Among certified pulsars, the fraction right must be at least 1 − p** (cells with at least 200 certified realisations):

| N | p | Cells | Cells below 1 − p | Lowest cell | Pooled fraction right | Mean claimed probability | Purity minus claim, in standard errors: mean, worst cell |
|---|---|---|---|---|---|---|---|
| 2 | 0.1 | 110 | 0 | 0.917 | 0.9845 | 0.9844 | +0.06, −2.3 |
| 2 | 0.01 | 81 | 1 | 0.989 | 0.9986 | 0.9987 | −0.09, −5.1 |
| 4 | 0.1 | 184 | 1 | 0.895 | 0.9897 | 0.9896 | +0.02, −3.4 |
| 4 | 0.01 | 148 | 0 | 0.992 | 0.9993 | 0.9992 | +0.21, −2.2 |
| 8 | 0.1 | 244 | 0 | 0.917 | 0.9941 | 0.9945 | −0.16, −3.8 |
| 8 | 0.01 | 215 | 0 | 0.990 | 0.9996 | 0.9996 | +0.01, −7.0 |
| 12 | 0.1 | 269 | 0 | 0.927 | 0.9954 | 0.9956 | −0.06, −2.9 |
| 12 | 0.01 | 242 | 3 | 0.985 | 0.9997 | 0.9997 | −0.02, −5.4 |
| 20 | 0.1 | 296 | 0 | 0.928 | 0.9967 | 0.9965 | +0.11, −2.1 |
| 20 | 0.01 | 272 | 1 | 0.990 | 0.9998 | 0.9998 | +0.03, −2.3 |
| 30 | 0.1 | 316 | 0 | 0.922 | 0.9971 | 0.9970 | +0.00, −3.6 |
| 30 | 0.01 | 295 | 0 | 0.991 | 0.9998 | 0.9998 | +0.01, −4.4 |

- **Passes.** The pooled fraction right equals the mean claimed probability to the fourth decimal in every panel, and the mean deviation is zero within a quarter of a standard error.
- 6 of 2,672 cells fall below 1 − p (by 0.005 at most for p = 0.1; by 0.001 to 0.005 for p = 0.01). That is the count expected from sampling. The "worst cell" entries of −5 to −7 standard errors are cells where the claim is 0.9997 or more and one or two wrong decodes among a thousand make a large ratio; the Gaussian error bar is not valid there.
- Tested with "right" defined on the same window as the probability. With the strict 0.25 pc test the pooled figures are lower by 0.0001 to 0.0025 (largest for N = 2).

**The gate.** Held-out purity in cells where the gate certifies more than 1% of pulsars: median 0.91 (N = 2), 0.94 (4), 1.00 (8 and above); 10th percentile 0.86 to 0.90. So the gate delivers its 90% on average and falls a few percent short in a tenth of the cells, as on the skies.

**The two discarded passes** (kept as `job58a_data/heat_grid_v1.npz`, `_v2.npz`):

| Pass | What was wrong | Symptom |
|---|---|---|
| 1 | probability summed over ±0.27 pc, "right" tested at ±0.25 pc | purity 0.85–0.89 in 3 to 7 cells per panel, at prior widths 0.15–0.35 pc |
| 2 | windows matched, truth still off the grid | exact for N ≥ 12; N = 2 and 4 over-confident at high share (purity below claim by up to 50 standard errors) |
| 3 (reported) | truth drawn on the grid | exact for every N |

The 90%-right widths changed by 7% or less between passes (N = 12, β = 0.3: 0.57, 0.57, 0.60 pc); the certified fractions for N = 2 and 4 at high share fell in pass 3 (N = 4, β = 0.8: 90% certified at 0.81, 0.75 and 0.74 pc in passes 1 to 3; N = 4, β = 0.935, σ_d = 197 pc in pass 3: 4% certified against 52% right).

## Files

| File | What |
|---|---|
| `PAPER_figures/job58a_cert_heatmap.png` | six panels (N = 2 to 30): colour = fraction certified (exact, p = 0.1); 90% contours of right (black), certified p = 0.1 (red), p = 0.01 (orange), gate (green dashed); dotted line where the prior alone reaches 90% |
| `PAPER_figures/job58a_cert_heatmap.csv` | every cell: N, prior width, β, the four fractions, purity among certified (p = 0.1, 0.01), gate held-out purity, numbers certified |
| `PAPER_figures/job58a_cert_contours.csv` | 0.5 and 0.9 contours of each fraction (from the 3 × 3 mean), every N |
| `PAPER_figures/job58a_cert_table.csv` | the table above (N = 4, 12, 30) |

## Verdict

| | Expectation | Result | Verdict |
|---|---|---|---|
| I3 | For N = 12 at β = 0.3 the 90% width falls by at least a factor 1.5 when "certified" replaces "right" | 0.60 pc → 0.19 pc: a factor 3.2 | **Holds** |

## Limits

- Equal shares, one binary per bin, no timing noise: the per-bin model. Job 57 Part 3 shows this model, fed the real shares, reproduces the sky result within 0.011.
- The exact certification assumes the unmodelled power is Gaussian with a known level. On real skies the level must be estimated and the power is a few phasors, not a Gaussian.
- Distances live on a grid of step ≤ 0.05 pc.
