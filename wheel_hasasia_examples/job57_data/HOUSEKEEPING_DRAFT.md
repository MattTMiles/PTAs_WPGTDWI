# JOB 57 housekeeping (2026-11-25)

Nothing committed, no existing file modified. Scripts: `wheel_hasasia_examples/job57_hk_*.py`; logs: `job57_logs/hk_*.log`.

## 1. Fisher figures regenerated from the June npz

Job 46 Part A is `PAPER_figures/job46_partA_figure.py`, which draws three figures from
`CW_transition/prong2_results.npz`. `job57_hk_fisher.py` copies that plotting code, changes only the
output names and adds a CSV per figure. The figures use the June npz (25 June; the file on disk has the
same git blob as commit f0e7827, `aa4dc949`), which the current `prong2_transition.py` reproduces
(full rerun 2026-11-12, every array to 6e-7 or better). No sweep was rerun here.

| new (`PAPER_figures/`) | original | plotted arrays | pixels |
|---|---|---|---|
| `job57_fisher_fixed_per_source_strain.png/.csv` | `job46_info_fixed_per_source_strain.png` | `ps_n, ps_cond(_lo/_hi), ps_marg(_lo/_hi)` — same npz, same code | 0 of 1,217,565 differ |
| `job57_fisher_fixed_total_power.png/.csv` | `job46_info_fixed_total_power.png` | `tot_*` — same | 0 of 1,266,081 differ |
| `job57_fisher_surviving_fraction.png/.csv` | `job46_info_surviving_fraction.png` | `ps_marg/ps_cond`, `tot_marg/tot_cond` — same | 0 of 1,070,151 differ |

Numbers in the figures: 16 values of N from 1 to 1000, 30 skies, N_psr = 116, T Δf = 8.047,
`knee_N` = 422.6 (= 0.45 N_psr T Δf). Surviving fraction 0.991 (N=1), 0.874 (100), 0.531 (398),
0.084 (1000); the two normalisations agree to 3e-12.

Not the same figure: `PAPER_figures/P6_the_transition.png` (`p06_transition.py`, July) also reads this
npz but was not part of Job 46 and was not regenerated. Its caption in `CAPTIONS.md` quotes a knee
of N ≈ 412 (key `diag_T15_b3-20_knee`), whereas `knee_N` in the npz is 422.6.

## 2. hasasia curve from 1/T

**The dip below about 2.6 nHz was a grid-edge effect, but of the simulated covariance, not of the
transmission function.** How `freqs` enters (hasasia 1.2.3, `site-packages/hasasia/`):

- `sim.py:117-121` — `sim_pta` builds the background covariance with
  `corr_from_psd(freqs=freqs, psd=gwb, toas=toas)`; `sensitivity.py:1036-1041` shows that is a plain
  sum over the supplied grid, `sqrt(psd*df) exp(2πi f t)`. A grid that starts at 2 nHz therefore gives
  a background with no power below 2 nHz. With 1/T = 0.70 nHz resolution, the noise within a few 1/T of
  the edge is underestimated, so the curve plunges there.
- `sensitivity.py:351, 388, 410` and `get_NcalInv` (`sensitivity.py:219-244`) — `Spectrum` only uses
  `freqs` as the points at which N⁻¹(f) is evaluated. It needs no low-end coverage.

Test that separates the two (`job57_hk_hasasia.py`, strain at S/N 3, no distances known):

| covariance grid | evaluation grid | 2.0 nHz | 2.3 | 2.6 | 3 | 5 | 10 |
|---|---|---|---|---|---|---|---|
| 2 nHz log, 300 (Job 56; reproduces the delivered CSV to 5e-6) | same | 3.57e-15 | 6.51e-15 | 6.70e-15 | 6.07e-15 | 3.61e-15 | 1.66e-15 |
| 2 nHz log, 300 | 1/T log, 400 | 3.57e-15 | 6.51e-15 | 6.70e-15 | 6.07e-15 | 3.61e-15 | 1.66e-15 |
| 1/T log, 400 | same | 1.06e-14 | 9.10e-15 | 7.94e-15 | 6.71e-15 | 3.72e-15 | 1.67e-15 |
| k/T linear, 142 | same | 1.11e-14 | 9.36e-15 | 8.13e-15 | 6.81e-15 | 3.72e-15 | 1.67e-15 |
| 0.1/T in steps of 0.1/T, 1420 (**delivered**) | 1/T log, 400 | 1.08e-14 | 9.22e-15 | 7.98e-15 | 6.75e-15 | 3.72e-15 | 1.67e-15 |
| 0.1/T in steps of 0.1/T | 2 nHz log, 300 | 1.08e-14 | 9.22e-15 | 7.98e-15 | 6.75e-15 | 3.72e-15 | 1.67e-15 |

Changing only the evaluation grid changes nothing; changing only the covariance grid removes the dip.
The Job 56 curve was too low by a factor 3.0 at 2 nHz, 29% at 2.3, 16% at 2.6, 10% at 3, 3% at 5 nHz
(more than 2% low everywhere below 6.1 nHz); above 10 nHz it agrees to 0.6%.

The 400-point log grid from 1/T has the same edge effect at its own low end (32% low at 0.8 nHz, more
than 5% low below 1.48 nHz, at most 2% above 2 nHz). So the delivered curve uses a covariance grid that
starts at 0.1/T (steps of 0.1/T to 100 nHz) and is evaluated on the 400-point log grid from 1/T. One-pulsar
check (`job57_hk_hasasia_conv.py`): starting the covariance at 0.02/T instead changes nothing to three decimals
anywhere from 1/T to 100 nHz. The new curve falls smoothly from 3.65e-14 at 1/T to a minimum near 27 nHz,
with the 1/yr and 2/yr spikes as before.

Binaries of sky 100 above the curve, 2–16 nHz | 2–100 nHz (identical for all three new grids):

| n_known | 0 | 10 | 20 | 40 | 80 | 116 |
|---|---|---|---|---|---|---|
| Job 56 (2 nHz grid) | 7 / 13 | 7 / 13 | 8 / 15 | 12 / 20 | 17 / 29 | 20 / 35 |
| new | 6 / 12 | 6 / 12 | 8 / 15 | 10 / 18 | 14 / 26 | 19 / 34 |

Files: `PAPER_figures/job57_sensitivity_hasasia.csv` (2400 rows), `job57_sensitivity_hasasia.png`,
`job57_sensitivity_hasasia_fig.csv` (everything the figure plots), `job57_data/hk_hasasia_variants.npz`
(all nine variants), `job57_data/hk_hasasia_counts.json`.

## 3. NANOGrav 15-yr free spectrum as characteristic strain

**What is stored.** `density.npy[0, k, :]` is the natural log of the pdf of log10(ρ_k / s) on the grid
(ascending, −9 to −4); `exp` of each row integrates to 1.0000–1.0003. ρ_k is the rms residual in
frequency bin k, in seconds — first-bin median −6.51 (HD), as in the published violin plot. `log.txt`
does not say the density is logged; the notebook does (`active_wheel_demo_v4.ipynb` cell 14, lines
2722–2724, and `ACTIVE_WHEEL_REPORT.md:812-815`). The only other reader is `job56_part0.py:16-22`,
which took a cumulative sum of the log-density as if it were a pdf: that gives a "median" of −5.09
and h_c = 1.76e-13 in bin 1, the implausible value. The formula there was right.

**Formula.** h_c = sqrt(12 π² f³ T) · ρ, T = 1/f₁ = 16.03 yr.

First five bins, HD variant (h_c median [16%, 84%]; power law 2.4e-15 (f yr)^(−2/3)):

| bin | f [nHz] | log10 ρ | h_c | power law | ratio |
|---|---|---|---|---|---|
| 1 | 1.98 | −6.51 [−6.70, −6.35] | 6.6e-15 [4.3, 9.7] | 1.53e-14 | 0.43 |
| 2 | 3.95 | −6.82 [−6.92, −6.72] | 9.3e-15 [7.3, 11.7] | 9.6e-15 | 0.97 |
| 3 | 5.93 | −7.15 [−7.28, −7.04] | 7.9e-15 [5.9, 10.3] | 7.3e-15 | 1.07 |
| 4 | 7.91 | −7.49 [−7.77, −7.30] | 5.5e-15 [2.9, 8.5] | 6.1e-15 | 0.92 |
| 5 | 9.88 | −7.50 [−7.94, −7.30] | 7.6e-15 [2.8, 12.2] | 5.2e-15 | 1.45 |

Bins 2–4 sit on the γ = 13/3 line; bin 1 is a factor 2.3 below it (2.2 for the CURN variant). That low
first bin is why the free-γ fit is shallower.

**Detections and upper limits** (rule: upper limit if more than 5% of the posterior lies within 0.5 dex
of the lower grid edge; a flat posterior would put 10% there):

- `hd` and `cp`: detections in bins 1, 2, 3, 4 and 8 (15.8 nHz, 3.3 × the power law). Bin 5 is
  borderline (5.7% and 7.2% at the edge; peaked, with a low tail). All other bins are prior-dominated;
  use the 95% upper limits in the JSON, not the medians. Bin 16 (31.6 nHz = 1/yr) is essentially unconstrained.
- `hdonly` (HD process alongside monopole, dipole and uncorrelated processes): no bin passes the rule;
  bins 1–5 peak near the HD values but carry 8–20% of their mass at the edge.

**Amplitude at γ = 13/3 versus free γ.** In the repo: `LOTTERY2.md:58` and
`hpc_harbor/lottery/lottery2_realistic_pop.py:81` give A = 2.4 (+0.7/−0.6) e-15 at γ = 13/3 (both marked
[VERIFY]); `ACTIVE_WHEEL_REPORT.md:820-821` gives the free-γ fit as log10 A = −14.19 ± 0.24 (A = 6.5e-15),
γ ≈ 3.2 ± 0.6. The notebook constant `A_NG15 = 6.4e-15` (cell 3, line 30) is commented "gamma = 13/3
(90% CI 3.7-10.6e-15)"; that value and interval are the free-γ result, so the comment is mislabelled.
The reference frequency (1/yr) for the free-γ amplitude is not stated in the repo. Not checked against the paper.

Own fit to the product of the per-bin KDE marginals (HD, first 14 bins, flat priors, reference 1/yr, no
inter-bin covariance): γ = 13/3 → A = 2.3e-15 (90%: 1.8–2.9); free γ → A = 6.3e-15 (3.4–10.7),
γ = 3.24 (2.63–3.87). Both match the quoted values.

Files: `job57_data/ng15_freespec_hc.json` (three variants × 30 bins: f_nHz, log10ρ median/16/84/mode, h_c
median/16/84, 95% upper limit, edge mass, class, power-law value; plus the fits), `job57_logs/hk_ng15_freespec.log`.
