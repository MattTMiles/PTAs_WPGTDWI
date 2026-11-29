# Job 67 — Does working per frequency bin give the same answer as working from timing residuals?

Branch `MM_playground`, 28 Nov 2026. Skies 100–119, all 135 pulsars, 20 and 45 yr, known sets: detectable and twelve loudest; otherwise the Job 66 configuration (full pulsar-term template, 100 ns, antenna patterns on). Code: `job67_common.py`, `job67_run.py`, `job67_tables.py`, `job67_noise.py`. CSVs: `PAPER_figures/paper_v2/job67_*.csv`. Nothing in Jobs 43–66 was changed. Job 66 was not running; the GPU was free.

## Short answer

- **Yes, if the residual-based fit keeps the correlations between bins.** Fraction right agrees with the paper run within 0.008 in all four cases, certified per sky within 0.05 at p = 0.1, and the two fits agree on right/wrong in 95–99% of cases.
- **No, if the transformed residuals are fitted with bins treated as independent** (the literal reading of Part 1). Fraction right falls from 0.087 to 0.020 (20 yr, twelve known) and from 0.205 to 0.027 (45 yr, twelve known).
- **The cause is not one of the three approximations named in the brief.** It is a fourth: the paper run weights leaked power at the *source's* frequency; a transform of residuals weights it at the *bin's* frequency. In amplitude the factor is (f_bin / f_source)^1.5. Low-frequency binaries therefore leak upward far more strongly in real residuals than the paper run assumes: 30–90 times more unmodelled power in the middle and upper bins.
- That extra power is the same few low-frequency sidelobes in every bin, so it is strongly correlated between bins. A fit that keeps the correlation removes it almost for free. This is the standard situation in pulsar timing (steep red signals and a rectangular window), and the standard remedy.
- **Fitting a timing model costs almost nothing:** at most 0.002 in fraction right once correlations are kept.
- **Using the paper run's per-bin variances on transformed residuals is unsafe:** 63 pulsars per sky are "certified" at p = 0.1 and 1–3% of them are right.

What this means for the paper: the per-bin shortcut gives the answer of a residual analysis with a proper covariance. It does not give the answer of a naive transform of residuals. The text should say which is meant.

## Verdicts

| | Expectation | Result |
|---|---|---|
| V1 | Fraction right within 0.01; right/wrong agreement at least 95% | **Fails** with bins independent (differences 0.009 to 0.178; agreement 81–98%). **Passes** with correlations kept (differences 0.000 to 0.008; agreement 94.8–98.9%, the 45 yr twelve-loudest case is 94.8%). |
| V2 | Certified per sky within 0.2 | **Fails** with bins independent at 45 yr (1.90 → 0.95 and 5.00 → 1.00). **Passes** with correlations kept (largest difference 0.05 at p = 0.1, 0.20 at p = 0.01). |
| V3 | Timing model lowers fraction right by < 0.02 (45 yr), < 0.01 (20 yr); loss in terms below 2/T and near 1/yr | Size **passes**: change −0.002 at 20 yr, 0.000 to +0.002 at 45 yr (correlations kept), inside the sky-to-sky scatter. Location: power removed is 12% (median) below 2/T against 1% elsewhere. "Near 1/yr" **cannot be tested**: candidates stop at 30 nHz, 1/yr is 31.7 nHz, no known pulsar term lies within a bin of it. |
| V4 | Part 3 not triggered | **Triggered** (bins-independent reading). Result below. |

## How the residuals were made

- **Sampling.** 522 epochs at 20 yr, 1,174 at 45 yr, evenly spaced over the span (13.994 d and 14.0002 d, not exactly 14 d, so that the fit's frequencies k/T are exact Fourier frequencies). White-noise rms scaled by 0.02% so the noise per bin equals the paper run's.
- **Binaries.** Every Earth term and pulsar term is a sinusoid A cos(2πf(t − t_mid) + θ) with the paper run's own f, θ and antenna factor, and A = h / (2πf), the amplitude that reproduces the paper run's value in the term's own bin. 141,000 binaries per sky, two terms each, summed on the GPU.
- **Phase convention.** The paper run's real sinc with no phase factor is exact when phases are defined at mid-span. I used that. The "leakage phase factor" is therefore a choice of reference time, not an approximation, and it is absent here by construction.
- **Faint background.** A sum of sinusoids at the fit's own frequencies k/T, with complex amplitudes equal to the paper run's Gaussian draws. Its power per bin after the transform equals the paper run's draw exactly (checked to 1e-12 inside the data check below). This is the favourable choice: a background drawn this way does not leak. A continuous background would leak as the binaries do.
- **White noise.** A white Gaussian series whose transform at the fit's bins equals the paper run's noise draw; all other Fourier bins are fresh draws. The two runs therefore share sky, background and noise, and differ only in the transform.
- **Transform.** X_b = (2/n_t) Σ r(t_n) exp(−2πi f_b (t_n − t_mid)), then multiplied by 2π f_b √(f_b T) to reach the paper run's units. Exact; negative-frequency part included automatically.
- **Template.** Closed form of the same transform of a sampled sinusoid (exact, not an approximation) at every grid point of Job 66's grid. Checked against a template built in time and transformed, at the true distance and 24 random grid points for every pulsar: largest relative error 3.6e-14.
- **Residual rms (median, ns):** white 101; faint background 1,006 (20 yr) and 2,498 (45 yr); binaries outside the candidate list 2,300–2,600; candidates 530–600.

**Checks.** This job's per-bin code reproduces Job 66's stored run exactly: 0 of 10,800 flags and probabilities differ. Transform of the time series against closed form: 1.6e-12 (data), 3.6e-14 (template).

## The fits

| Name | Amplitudes | Variance the fit assumes |
|---|---|---|
| Per bin | Paper run (Job 66) | Paper run, bins independent |
| From residuals, bins independent | Exact transform of residuals | Exact expected power per bin of everything not in the template, bins independent |
| From residuals, paper run's variance | Exact transform | Paper run's per-bin variance |
| From residuals, correlations kept | Exact transform | Full covariance between bins (real and imaginary parts) of everything not in the template, Gaussian |
| Timing model removed (two versions) | Quadratic + annual + semi-annual sinusoids removed by least squares before the transform; same projection on the template | As above, after projection |

"Correlations kept" was not in the brief. I added it once the first sky showed the independent-bin fit collapsing; without it the job would report a failure that a competent residual analysis does not have. It uses only the fit's own bins, and the same knowledge of the unmodelled sky that the paper run's per-bin variance already uses.

## Part 1 — headline

| Span | Known set | Fit | Fraction right [95%] | Certified per sky, p = 0.1 | p = 0.01 | Same right/wrong as per bin | Same certified/not, p = 0.1 |
|---|---|---|---|---|---|---|---|
| 20 | Detectable | Per bin | 0.025 [0.020, 0.031] | 1.00 | 0.40 | | |
| | | Residuals, independent | 0.016 [0.013, 0.020] | 1.00 | 0.05 | 0.981 | 1.000 |
| | | Residuals, correlations kept | 0.026 [0.021, 0.033] | 1.00 | 0.40 | 0.989 | 1.000 |
| 20 | Twelve | Per bin | 0.087 [0.073, 0.101] | 1.40 | 0.90 | | |
| | | Residuals, independent | 0.020 [0.015, 0.026] | 1.00 | 0.25 | 0.921 | 0.997 |
| | | Residuals, correlations kept | 0.083 [0.071, 0.095] | 1.35 | 0.80 | 0.969 | 1.000 |
| 45 | Detectable | Per bin | 0.091 [0.064, 0.122] | 1.90 | 0.95 | | |
| | | Residuals, independent | 0.022 [0.018, 0.027] | 0.95 | 0.30 | 0.916 | 0.993 |
| | | Residuals, correlations kept | 0.091 [0.066, 0.119] | 1.90 | 1.15 | 0.968 | 0.999 |
| 45 | Twelve | Per bin | 0.205 [0.173, 0.240] | 5.00 | 1.90 | | |
| | | Residuals, independent | 0.027 [0.020, 0.034] | 1.00 | 0.55 | 0.811 | 0.970 |
| | | Residuals, correlations kept | 0.213 [0.179, 0.248] | 5.00 | 2.05 | 0.948 | 0.992 |

- **Estimates, both right** (correlations kept): median difference 0.00 pc, 90th percentile 0.05 pc (one grid step), largest 0.42 pc.
- **Estimates, both wrong** (correlations kept): the two fits pick the same wrong peak (within 0.25 pc) in 24%, 56%, 53% and 65% of cases (20 det, 20 twelve, 45 det, 45 twelve). With bins independent: 2–4%.
- **Known pulsar term below 3/T.** Read as: cases where at least one known binary's pulsar term lies below 3/T. 20 yr twelve loudest, 1,845 cases: per bin 0.074, correlations kept 0.074, independent 0.018. 45 yr twelve loudest: 135 cases, all from one sky (0.370 / 0.393 / 0.037), so no interval. 20 yr detectable: 134 cases, none right in any fit. 45 yr detectable: no cases.
- **Noise check (step 5).** 2,700 white series per span through the transform: variance over assumed, per bin, median 0.999 (20 yr) and 1.001 (45 yr), range 0.964–1.034; expected scatter 0.019. Largest correlation between any two bin components 0.08 (chance level for this many pairs). `job67_noise_check.csv`.

## Why the independent-bin fit fails

The paper run's amplitude per bin is strain-like: √(h² f T). White timing noise in these units rises as f_b³. Converting a residual amplitude at bin b to these units multiplies by 2π f_b √(f_b T). A sinusoid at f that leaks into bin b therefore arrives with √P (f_b/f)^1.5 sinc, not √P sinc as `gpuport_common.py:126-163` has it. A binary at 1.5/T seen in bin 10 is 17 times larger in amplitude than the paper run assumes.

Power of everything not in the template, exact transform divided by the paper run's value (twelve known, median over cases):

| Span | Bin 1 | Bin 4 | Bin 7 | Bin 10 | Bin 13 | Bin 16 | Bin 19 | Top bin |
|---|---|---|---|---|---|---|---|---|
| 20 yr (21 bins) | 1.4 | 7.5 | 33 | 73 | 87 | 75 | 57 | 49 |
| 45 yr (47 bins) | 0.7 | 1.4 | 2.2 | 4.2 | 7.6 | 13 | 20 | 18 (peak 33 at bin 25) |

Removing a quadratic does not cure this: it absorbs power below 1/T, but binaries at 1–3 cycles per span still leak (the ratios with the timing model removed are within 10% of the table, except bin 1, which drops to 0.08).

## Part 2 — fitting a timing model

| Span | Known set | Correlations kept: no timing model | Timing model | Change | Bins independent: no timing model | Timing model |
|---|---|---|---|---|---|---|
| 20 | Detectable | 0.026 | 0.025 | −0.001 | 0.016 | 0.016 |
| 20 | Twelve | 0.083 | 0.081 | −0.002 | 0.020 | 0.019 |
| 45 | Detectable | 0.091 | 0.093 | +0.002 | 0.022 | 0.016 |
| 45 | Twelve | 0.213 | 0.213 | 0.000 | 0.027 | 0.018 |

Certified per sky (p = 0.1, correlations kept): 1.00 → 1.00, 1.35 → 1.35, 1.90 → 1.80, 5.00 → 5.15. Agreement with the per-bin run on right/wrong: 96.6–99.0%.

Fraction of a known pulsar term's power removed by the projection (twelve loudest, true distance, time domain):

| Span | Pulsar term lies | Terms | Median | 10th pct | 90th pct |
|---|---|---|---|---|---|
| 20 | below 2/T | 760 (2.3%) | 0.115 | 0.041 | 0.448 |
| 20 | within one bin of 1/yr or 2/yr | 0 | | | |
| 20 | elsewhere | 31,640 | 0.010 | 0.003 | 0.044 |
| 45 | below 2/T | 0 | | | |
| 45 | within one bin of 1/yr or 2/yr | 0 | | | |
| 45 | elsewhere | 32,400 | 0.0016 | 0.0006 | 0.0078 |

White-noise variance kept by the projection: 23% in bin 1, 90% in bin 2, 96% in bin 3, above 99% from bin 6; zero in the bin at exactly 1/yr (bin 20 at 20 yr, bin 45 at 45 yr), which is left out of the timing-model fits.

## Part 3 — which approximation is responsible

Each switched on alone in the per-bin run (data, template and variance together):

| Span | Known set | Per bin | + negative-frequency term | + leakage weighted at the bin's frequency | All (= exact transform, independent bins) |
|---|---|---|---|---|---|
| 20 | Detectable | 0.025 | 0.024 | 0.016 | 0.016 |
| 20 | Twelve | 0.087 | 0.082 | 0.021 | 0.020 |
| 45 | Detectable | 0.091 | 0.092 | 0.023 | 0.022 |
| 45 | Twelve | 0.205 | 0.201 | 0.029 | 0.027 |

- **Negative-frequency term:** at most −0.005. Not the cause.
- **Leakage phase factor:** not an approximation (reference-time convention, see above). Not run.
- **Correlated leakage of unmodelled binaries:** already present in the paper run's data (each unmodelled binary enters all its bins with one phase); the paper run's likelihood ignores it and loses nothing measurable, because with its weighting the leakage is small. With the true weighting the leakage is large and the correlation is what rescues the fit.
- **Leakage weight (f_bin/f_source)^1.5:** accounts for the whole drop. Not on the brief's list.

## What the code shows to be wrong in the brief

1. "For evenly sampled data with white noise and no timing-model fit, the residuals and their Fourier amplitudes carry the same information" is true, but the paper run's bins are not the Fourier amplitudes of residuals. They differ by the leakage weight, which is large for sources at low frequency.
2. "The likelihood treats bins as independent" is harmless in the paper run's world and fatal on transformed residuals. The equivalence holds only with the covariance kept.
3. The 14-day cadence cannot be exact with k/T as Fourier frequencies; spacing adjusted by 0.04% at most.
4. No known pulsar term lies near 1/yr: the candidate band stops at 30 nHz.

## Limits

- 20 skies; 95% intervals on fraction right are about ±0.01 (20 yr) and ±0.03 (45 yr). Differences are paired (same sky, background, noise), so they are tighter than the intervals suggest.
- "Correlations kept" uses the fit's bins only (21 or 47 complex amplitudes), a Gaussian model, and the expected covariance from the true amplitudes and frequencies of the unmodelled binaries, the same oracle knowledge as the paper run's variance. A real analysis would have to estimate that covariance. Not tested here.
- Each term is a constant-frequency sinusoid over the span, as in the paper run.
- The faint background does not leak, by construction.
- A tapered window before the transform (the other standard remedy) was not tested.

## Time

Reading code and building the hook with its checks: about 15 min. Run (Parts 1, 2 and 3 together, 3 workers): 372 s at 20 yr, 753 s at 45 yr. Tables and noise check: under 1 min. Total about 35 min of the 4 h.

## Full tables


Checks 20 yr (20 skies, 2700 pulsar cases): right/wrong flags or probabilities that differ from Job 66's stored run: 0; this job's own per-bin code against Job 66's: 0 flags differ; largest relative errors: data assembly 1.7e-14, closed-form transform against the transform of the time series 1.6e-12 (data), 3.6e-14 (template), covariance diagonal 2.0e-14.

Checks 45 yr (20 skies, 2700 pulsar cases): right/wrong flags or probabilities that differ from Job 66's stored run: 0; this job's own per-bin code against Job 66's: 0 flags differ; largest relative errors: data assembly 4.3e-14, closed-form transform against the transform of the time series 5.7e-13 (data), 3.4e-14 (template), covariance diagonal 4.1e-14.

**20 yr, detectable (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | p = 0.01 | Right among certified (p = 0.1) | Same right/wrong as per bin | Same certified/not, p = 0.1 | p = 0.01 |
|---|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.025 [0.020, 0.031] | 1.00 | 0.40 | 1.000 | 1.000 | 1.000 | 1.000 |
| From residuals, bins independent | 0.016 [0.013, 0.020] | 1.00 | 0.05 | 0.950 | 0.981 | 1.000 | 0.997 |
| From residuals, bins independent, paper run's variance | 0.013 [0.010, 0.015] | 3.85 | 1.70 | 0.247 | 0.981 | 0.978 | 0.989 |
| From residuals, correlations between bins kept | 0.026 [0.021, 0.033] | 1.00 | 0.40 | 1.000 | 0.989 | 1.000 | 0.999 |
| Timing model removed, bins independent | 0.016 [0.013, 0.019] | 1.00 | 0.05 | 0.950 | 0.983 | 1.000 | 0.997 |
| Timing model removed, correlations kept | 0.025 [0.020, 0.031] | 1.00 | 0.35 | 1.000 | 0.990 | 1.000 | 0.999 |
| Per bin + negative-frequency term | 0.024 [0.018, 0.031] | 1.00 | 0.40 | 1.000 | 0.994 | 1.000 | 0.999 |
| Per bin + leakage weighted at the bin's frequency | 0.016 [0.012, 0.020] | 1.00 | 0.10 | 0.900 | 0.981 | 1.000 | 0.998 |

**20 yr, detectable: only cases where a known pulsar term lies below 3/T**

| Fit | Cases | Fraction right [95%] | Same right/wrong as per bin | Certified per sky, p = 0.1 |
|---|---|---|---|---|
| Per bin (paper run) | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |
| From residuals, bins independent | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |
| From residuals, bins independent, paper run's variance | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.05 |
| From residuals, correlations between bins kept | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |
| Timing model removed, bins independent | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |
| Timing model removed, correlations kept | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |
| Per bin + negative-frequency term | 134 | 0.007 [0.000, 0.011] | 0.993 | 0.00 |
| Per bin + leakage weighted at the bin's frequency | 134 | 0.000 [0.000, 0.000] | 1.000 | 0.00 |

**20 yr, twelve loudest (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | p = 0.01 | Right among certified (p = 0.1) | Same right/wrong as per bin | Same certified/not, p = 0.1 | p = 0.01 |
|---|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.087 [0.073, 0.101] | 1.40 | 0.90 | 0.964 | 1.000 | 1.000 | 1.000 |
| From residuals, bins independent | 0.020 [0.015, 0.026] | 1.00 | 0.25 | 0.950 | 0.921 | 0.997 | 0.995 |
| From residuals, bins independent, paper run's variance | 0.015 [0.011, 0.019] | 63.85 | 44.20 | 0.014 | 0.920 | 0.534 | 0.676 |
| From residuals, correlations between bins kept | 0.083 [0.071, 0.095] | 1.35 | 0.80 | 0.926 | 0.969 | 1.000 | 0.999 |
| Timing model removed, bins independent | 0.019 [0.016, 0.022] | 1.00 | 0.10 | 1.000 | 0.921 | 0.997 | 0.994 |
| Timing model removed, correlations kept | 0.081 [0.069, 0.095] | 1.35 | 0.80 | 0.926 | 0.966 | 1.000 | 0.999 |
| Per bin + negative-frequency term | 0.082 [0.070, 0.095] | 1.40 | 0.85 | 0.964 | 0.978 | 1.000 | 1.000 |
| Per bin + leakage weighted at the bin's frequency | 0.021 [0.016, 0.026] | 1.00 | 0.25 | 0.950 | 0.921 | 0.997 | 0.995 |

**20 yr, twelve loudest: only cases where a known pulsar term lies below 3/T**

| Fit | Cases | Fraction right [95%] | Same right/wrong as per bin | Certified per sky, p = 0.1 |
|---|---|---|---|---|
| Per bin (paper run) | 1845 | 0.074 [0.055, 0.090] | 1.000 | 0.70 |
| From residuals, bins independent | 1845 | 0.018 [0.012, 0.025] | 0.931 | 0.50 |
| From residuals, bins independent, paper run's variance | 1845 | 0.010 [0.006, 0.014] | 0.929 | 43.60 |
| From residuals, correlations between bins kept | 1845 | 0.074 [0.056, 0.089] | 0.970 | 0.70 |
| Timing model removed, bins independent | 1845 | 0.017 [0.013, 0.020] | 0.931 | 0.50 |
| Timing model removed, correlations kept | 1845 | 0.070 [0.052, 0.086] | 0.966 | 0.70 |
| Per bin + negative-frequency term | 1845 | 0.067 [0.052, 0.080] | 0.981 | 0.70 |
| Per bin + leakage weighted at the bin's frequency | 1845 | 0.015 [0.009, 0.021] | 0.931 | 0.50 |

**45 yr, detectable (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | p = 0.01 | Right among certified (p = 0.1) | Same right/wrong as per bin | Same certified/not, p = 0.1 | p = 0.01 |
|---|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.091 [0.064, 0.122] | 1.90 | 0.95 | 1.000 | 1.000 | 1.000 | 1.000 |
| From residuals, bins independent | 0.022 [0.018, 0.027] | 0.95 | 0.30 | 0.895 | 0.916 | 0.993 | 0.994 |
| From residuals, bins independent, paper run's variance | 0.018 [0.013, 0.023] | 22.00 | 10.65 | 0.043 | 0.918 | 0.847 | 0.925 |
| From residuals, correlations between bins kept | 0.091 [0.066, 0.119] | 1.90 | 1.15 | 0.974 | 0.968 | 0.999 | 0.998 |
| Timing model removed, bins independent | 0.016 [0.013, 0.019] | 1.00 | 0.15 | 0.900 | 0.911 | 0.993 | 0.994 |
| Timing model removed, correlations kept | 0.093 [0.067, 0.121] | 1.80 | 1.10 | 1.000 | 0.968 | 0.999 | 0.998 |
| Per bin + negative-frequency term | 0.092 [0.066, 0.121] | 1.85 | 0.85 | 1.000 | 0.987 | 1.000 | 0.999 |
| Per bin + leakage weighted at the bin's frequency | 0.023 [0.018, 0.029] | 0.95 | 0.60 | 0.947 | 0.916 | 0.993 | 0.997 |

**45 yr, detectable: only cases where a known pulsar term lies below 3/T**

| Fit | Cases | Fraction right [95%] | Same right/wrong as per bin | Certified per sky, p = 0.1 |
|---|---|---|---|---|
| Per bin (paper run) | 0 | nan [nan, nan] | nan | 0.00 |
| From residuals, bins independent | 0 | nan [nan, nan] | nan | 0.00 |
| From residuals, bins independent, paper run's variance | 0 | nan [nan, nan] | nan | 0.00 |
| From residuals, correlations between bins kept | 0 | nan [nan, nan] | nan | 0.00 |
| Timing model removed, bins independent | 0 | nan [nan, nan] | nan | 0.00 |
| Timing model removed, correlations kept | 0 | nan [nan, nan] | nan | 0.00 |
| Per bin + negative-frequency term | 0 | nan [nan, nan] | nan | 0.00 |
| Per bin + leakage weighted at the bin's frequency | 0 | nan [nan, nan] | nan | 0.00 |

**45 yr, twelve loudest (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | p = 0.01 | Right among certified (p = 0.1) | Same right/wrong as per bin | Same certified/not, p = 0.1 | p = 0.01 |
|---|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.205 [0.173, 0.240] | 5.00 | 1.90 | 0.980 | 1.000 | 1.000 | 1.000 |
| From residuals, bins independent | 0.027 [0.020, 0.034] | 1.00 | 0.55 | 0.850 | 0.811 | 0.970 | 0.989 |
| From residuals, bins independent, paper run's variance | 0.022 [0.016, 0.028] | 62.60 | 39.85 | 0.026 | 0.807 | 0.558 | 0.714 |
| From residuals, correlations between bins kept | 0.213 [0.179, 0.248] | 5.00 | 2.05 | 0.980 | 0.948 | 0.992 | 0.997 |
| Timing model removed, bins independent | 0.018 [0.015, 0.021] | 1.00 | 0.35 | 0.900 | 0.805 | 0.970 | 0.989 |
| Timing model removed, correlations kept | 0.213 [0.182, 0.246] | 5.15 | 1.90 | 0.971 | 0.949 | 0.991 | 0.999 |
| Per bin + negative-frequency term | 0.201 [0.169, 0.235] | 4.60 | 1.80 | 1.000 | 0.970 | 0.995 | 0.999 |
| Per bin + leakage weighted at the bin's frequency | 0.029 [0.024, 0.034] | 1.15 | 0.70 | 0.870 | 0.807 | 0.969 | 0.989 |

**45 yr, twelve loudest: only cases where a known pulsar term lies below 3/T**

| Fit | Cases | Fraction right [95%] | Same right/wrong as per bin | Certified per sky, p = 0.1 |
|---|---|---|---|---|
| Per bin (paper run) | 135 | 0.370 [0.000, 0.370] | 1.000 | 0.65 |
| From residuals, bins independent | 135 | 0.037 [0.000, 0.037] | 0.637 | 0.10 |
| From residuals, bins independent, paper run's variance | 135 | 0.044 [0.000, 0.044] | 0.630 | 3.05 |
| From residuals, correlations between bins kept | 135 | 0.393 [0.000, 0.393] | 0.933 | 0.55 |
| Timing model removed, bins independent | 135 | 0.007 [0.000, 0.007] | 0.637 | 0.05 |
| Timing model removed, correlations kept | 135 | 0.370 [0.000, 0.370] | 0.956 | 0.65 |
| Per bin + negative-frequency term | 135 | 0.348 [0.000, 0.348] | 0.963 | 0.55 |
| Per bin + leakage weighted at the bin's frequency | 135 | 0.030 [0.000, 0.030] | 0.630 | 0.10 |

**Difference between the two distance estimates [pc]**

| Span | Known set | Fit | Both right: cases | median | 90th pct | largest | Both wrong: cases | median | 10th pct | 90th pct | Both wrong and within 0.25 pc of each other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 | Detectable | From residuals, bins independent | 29 | 0.0500 | 0.1600 | 0.4000 | 2486 | 36.084 | 1.725 | 293.325 | 0.031 |
| 20 | Detectable | From residuals, correlations between bins kept | 52 | 0.0000 | 0.0500 | 0.4000 | 2482 | 10.700 | 0.000 | 110.870 | 0.239 |
| 20 | Detectable | Timing model removed, bins independent | 31 | 0.0500 | 0.2000 | 0.4000 | 2489 | 37.050 | 1.550 | 283.560 | 0.033 |
| 20 | Detectable | Timing model removed, correlations kept | 52 | 0.0000 | 0.0500 | 0.1000 | 2485 | 10.351 | 0.000 | 106.240 | 0.238 |
| 20 | Twelve loudest | From residuals, bins independent | 38 | 0.0500 | 0.2650 | 0.3373 | 2449 | 90.600 | 6.743 | 487.750 | 0.022 |
| 20 | Twelve loudest | From residuals, correlations between bins kept | 187 | 0.0000 | 0.0500 | 0.4248 | 2429 | 0.050 | 0.000 | 280.340 | 0.559 |
| 20 | Twelve loudest | Timing model removed, bins independent | 36 | 0.0683 | 0.2500 | 0.3373 | 2451 | 93.500 | 6.841 | 460.037 | 0.023 |
| 20 | Twelve loudest | Timing model removed, correlations kept | 181 | 0.0000 | 0.0500 | 0.4248 | 2427 | 0.050 | 0.000 | 279.460 | 0.560 |
| 45 | Detectable | From residuals, bins independent | 40 | 0.0500 | 0.1961 | 0.3000 | 2433 | 102.301 | 5.921 | 615.740 | 0.032 |
| 45 | Detectable | From residuals, correlations between bins kept | 203 | 0.0000 | 0.0453 | 0.1000 | 2411 | 0.050 | 0.000 | 180.050 | 0.529 |
| 45 | Detectable | Timing model removed, bins independent | 24 | 0.0500 | 0.1799 | 0.2500 | 2435 | 103.225 | 7.050 | 562.249 | 0.017 |
| 45 | Detectable | Timing model removed, correlations kept | 206 | 0.0000 | 0.0485 | 0.1000 | 2408 | 0.041 | 0.000 | 172.576 | 0.554 |
| 45 | Twelve loudest | From residuals, bins independent | 59 | 0.0500 | 0.1500 | 0.3000 | 2132 | 150.625 | 9.301 | 729.740 | 0.036 |
| 45 | Twelve loudest | From residuals, correlations between bins kept | 494 | 0.0000 | 0.0488 | 0.1229 | 2066 | 0.000 | 0.000 | 266.000 | 0.646 |
| 45 | Twelve loudest | Timing model removed, bins independent | 38 | 0.0586 | 0.2050 | 0.3000 | 2135 | 140.656 | 9.396 | 689.120 | 0.023 |
| 45 | Twelve loudest | Timing model removed, correlations kept | 495 | 0.0000 | 0.0480 | 0.1229 | 2066 | 0.000 | 0.000 | 253.742 | 0.660 |

**Fraction of a known pulsar term's power removed by the timing-model fit (twelve loudest, all pulsars and skies)**

| Span | Pulsar term lies | Terms | Share of terms | Median | 10th pct | 90th pct |
|---|---|---|---|---|---|---|
| 20 | below 2/T | 760 | 0.023 | 0.1153 | 0.0413 | 0.4484 |
| 20 | within one bin of 1/yr or 2/yr | 0 | 0.000 |  |  |  |
| 20 | elsewhere | 31640 | 0.977 | 0.0096 | 0.0030 | 0.0444 |
| 20 | all | 32400 | 1.000 | 0.0099 | 0.0031 | 0.0493 |
| 45 | below 2/T | 0 | 0.000 |  |  |  |
| 45 | within one bin of 1/yr or 2/yr | 0 | 0.000 |  |  |  |
| 45 | elsewhere | 32400 | 1.000 | 0.0016 | 0.0006 | 0.0078 |
| 45 | all | 32400 | 1.000 | 0.0016 | 0.0006 | 0.0078 |

**20 yr: power per bin of everything not in the template (twelve known), exact transform divided by the paper run's value; median over pulsar cases**

| Bin | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ratio | 1.4 | 2.3 | 4.2 | 7.5 | 13.1 | 20.8 | 33.1 | 44.4 | 57.3 | 72.9 | 80.2 | 82.0 | 87.3 | 80.7 | 78.7 | 74.5 | 68.4 | 62.6 | 57.0 | 50.5 | 48.5 |

Residual rms 20 yr, first pulsar of each sky, median [ns]: white noise 101, faint background 1006, binaries outside the candidate list 2325, candidates 526.

**45 yr: power per bin of everything not in the template (twelve known), exact transform divided by the paper run's value; median over pulsar cases**

| Bin | 1 | 4 | 7 | 10 | 13 | 16 | 19 | 22 | 25 | 28 | 31 | 34 | 37 | 40 | 43 | 46 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ratio | 0.7 | 1.4 | 2.2 | 4.2 | 7.6 | 13.4 | 20.1 | 27.0 | 32.5 | 31.1 | 30.5 | 29.0 | 26.8 | 23.0 | 20.6 | 17.8 |

Residual rms 45 yr, first pulsar of each sky, median [ns]: white noise 101, faint background 2498, binaries outside the candidate list 2558, candidates 597.
