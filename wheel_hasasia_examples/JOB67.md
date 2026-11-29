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

---

# Job 67b — Two follow-ups (29 Nov 2026)

Same code, same 20 skies (100–119), 135 pulsars, spans 20 and 45 yr, same residuals, transform and template as Part 1.

## Short answer

- **The result does not depend on knowing the individual unmodelled binaries.** A covariance built from a smooth spectrum alone gives the same fraction right as the exact one, to within 0.004 (this pulsar's own spectrum), 0.008 (mean spectrum of 200 skies) and 0.014 (one power law).
- **Certification stays reliable** in all three versions: 93–100% of certified pulsars are right at p = 0.1, and every pulsar certified at p = 0.01 is right.
- **Sharing one Earth-term phase across pulsars changes nothing measurable.** Fraction right moves by 0.000 to +0.010, inside the sky-to-sky noise. The spread across skies is larger in three of four cases, by 4–28%.

## Verdicts

| | Expectation | Result |
|---|---|---|
| W1 | Version 1 within 0.02 of "correlations kept"; certification at least 90% right at p = 0.1 | **Holds.** Differences −0.001 to −0.004; certified 93–100% right, the same as the exact covariance. |
| W2 | Versions 2 and 3 somewhat worse; certification may no longer be reliable | **Mostly wrong.** They are worse by at most 0.008 and 0.014, inside the 95% ranges. Certification holds (93–100% right). The power law is the weakest: 94% right among certified and 92% agreement with the per-bin run at 45 yr, twelve known. |
| W3 | Part B within 0.01; spread the same or larger | **Holds, at the edge.** Largest change +0.010 (45 yr, twelve known; 95% range ±0.035). Spread larger in three of four cases. |

## Part A — covariance from the spectrum alone

Fraction right (residual fit, correlations between bins kept), by the covariance assumed for the unmodelled binaries:

| Span, known set | Per bin (paper run) | Exact (Job 67) | 1. Own smooth spectrum | 2. Population mean | 3. Power law | Timing model removed, exact | Timing model removed, version 1 |
|---|---|---|---|---|---|---|---|
| 20 yr, detectable | 0.025 | 0.026 | 0.025 | 0.024 | 0.026 | 0.025 | 0.024 |
| 20 yr, twelve | 0.087 | 0.083 | 0.079 | 0.082 | 0.080 | 0.081 | 0.080 |
| 45 yr, detectable | 0.091 | 0.091 | 0.089 | 0.085 | 0.087 | 0.093 | 0.091 |
| 45 yr, twelve | 0.205 | 0.213 | 0.210 | 0.205 | 0.199 | 0.213 | 0.208 |

Certified per sky at p = 0.1 (fraction of them right):

| Span, known set | Per bin | Exact | 1. Own | 2. Population | 3. Power law |
|---|---|---|---|---|---|
| 20 yr, detectable | 1.00 (1.000) | 1.00 (1.000) | 1.00 (1.000) | 0.95 (1.000) | 0.95 (1.000) |
| 20 yr, twelve | 1.40 (0.964) | 1.35 (0.926) | 1.35 (0.926) | 1.40 (0.929) | 1.60 (0.938) |
| 45 yr, detectable | 1.90 (1.000) | 1.90 (0.974) | 1.90 (0.974) | 1.70 (1.000) | 1.85 (1.000) |
| 45 yr, twelve | 5.00 (0.980) | 5.00 (0.980) | 4.70 (0.979) | 4.45 (0.978) | 5.40 (0.944) |

Full rows (95% ranges, p = 0.01, agreement with the per-bin run) are in the tables at the end.

**How each version was built.** White noise is exact in all three.

1. **Own smooth spectrum.** For each pulsar and known set, the residual variance of every unmodelled binary term (Earth and pulsar terms of binaries outside the candidate list and of the unknown candidates) is summed into bins k = round(f T). The spectrum is taken as flat in residual power within each bin and treated as a stationary Gaussian process (16 random-phase sinusoids per bin, passed through the same sampling and transform as the data). Bin 0 is everything below 0.5/T. Bins run to 12 above the fit's top bin and the last one takes everything higher. The faint background is kept exact, since it is already a smooth Gaussian component.
2. **Population mean.** The same, with the binned spectrum averaged over 200 skies and all 135 pulsars. The 200 skies are 100–299, the only ones with ranking files.
3. **Power law.** Residual power proportional to f^(−13/3) for binaries and faint background together, amplitude fitted by least squares in the log to the population-mean total over the fit's bins. The low cut-off is set so the law holds the mean power found below 0.5/T: 0.48/T at 20 yr, 0.50/T at 45 yr.

**Why even a poor spectrum works.** The variance per bin that the fit assumes, divided by the true value (median over pulsars, twelve known):

| Version | 20 yr, bin 1 | 20 yr, upper bins | 45 yr, bin 1 | 45 yr, upper bins |
|---|---|---|---|---|
| 1. Own | 1.00 | 0.79 | 0.99 | 0.99 |
| 2. Population | 0.98 | 0.78 | 0.98 | 0.99 |
| 3. Power law | 0.80 | 1.44 | 8.0 | 21 |

The power law overstates the variance 8 to 21 times at 45 yr and still loses only 0.014. The excess power is leakage from a few low-frequency terms, which has nearly the same pattern across bins whatever its size. A fit that knows the pattern removes it; the amount assumed matters little. This is my reading of the numbers; I did not test it separately.

## Part B — Earth terms common to all pulsars

Every binary's Earth term gets one phase per sky, shared by all pulsars; each pulsar keeps its own antenna response. Residual fit, exact covariance:

| Span, known set | Fraction right, independent phases | Shared phase | Certified per sky (p = 0.1), independent | Shared | Pulsars right per sky, s.d., independent | Shared |
|---|---|---|---|---|---|---|
| 20 yr, detectable | 0.026 | 0.026 | 1.00 | 0.90 | 1.85 | 2.37 |
| 20 yr, twelve | 0.083 | 0.084 | 1.35 | 1.45 | 3.82 | 4.12 |
| 45 yr, detectable | 0.091 | 0.088 | 1.90 | 2.05 | 8.81 | 9.53 |
| 45 yr, twelve | 0.213 | 0.223 | 5.00 | 5.65 | 10.97 | 10.55 |

The per-bin run with shared phases gives 0.026, 0.082, 0.089, 0.225, so the two fits still agree with each other. At 45 yr the fraction right among certified drops from 0.97–0.98 to 0.95 with shared phases, in both fits; that is two to six pulsars out of 40–110 and not distinguishable from a new phase draw with 20 skies.

## What the code shows to be wrong in the brief

- **"Extended below 1/T."** There is almost nothing there. The lowest unmodelled term in 200 skies is at 0.41/T (20 yr) and 0.93/T (45 yr). Power below 0.5/T is 16% of bin 1 at 20 yr and zero at 45 yr.
- **"A simple power law with the 13/3 index."** The unmodelled spectrum in the fit's band is not close to 13/3. A law fitted over all bins overstates the low bins 8 times at 45 yr. The result survives this, but the power law is not a description of these skies.
- **Part B can only show up in the spread.** Each pulsar is fitted on its own, so a shared phase cannot change an individual fit's quality, only how outcomes correlate across pulsars. A fit of all pulsars together could use the shared phase; that was not asked and not run.
- **I shared the phase for every binary**, known ones included, not only the unmodelled ones. The known Earth terms are in the template either way.

## Limits

- Twenty skies. Differences below about 0.01 in fraction right are not resolved.
- Version 1 uses each pulsar's own unmodelled spectrum, which an observer could only estimate. Version 2 is the closer match to what an observer knows.
- The spectrum is still taken from the simulation, not estimated from the data.
- The faint background is exact and built so it does not leak, as in Job 67.

## Time

113 minutes wall (23:14 28 Nov to 01:07 29 Nov, CST), 23 over the 90-minute box. The GPU was held by a Job 66 run from 23:15 to 00:44; my runs waited behind the shared lock and took 22 minutes (Part A 486 s + 233 s, Part B 327 s + 156 s, four workers). Spectrum collection for 200 skies ran on 8 CPU cores meanwhile (48 minutes). The Job 66 chain's next step started 22 minutes later than it would have.

Rerun: `job67_spec.py 4 45:100:300 20:100:300`, `job67_spec.py pop`, then `JOB67_FITS=bin,sm1,sm1tm,sm2,sm3 JOB67_SFX=_A job67_run.py 4 45:100:120 20:100:120`, `JOB67_COMMON=1 JOB67_FITS=bin,timec JOB67_SFX=_B job67_run.py 4 45:100:120 20:100:120`, `job67b_tables.py`.

## Full tables (Job 67b)

Checks 20 yr, Part A: per-bin flags or probabilities that differ between this run and Job 67's (same data): 0 of 5400; covariance built through time series against the closed form, largest relative error 4.4e-14.

**Part A, 20 yr, detectable (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Right among them | Same right/wrong as per bin |
|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.025 [0.020, 0.031] | 1.00 | 1.000 | 0.40 | 1.000 | 1.000 |
| Residuals, exact covariance (Job 67 'correlations kept') | 0.026 [0.021, 0.033] | 1.00 | 1.000 | 0.40 | 1.000 | 0.989 |
| 1. Covariance from this pulsar's own smooth spectrum | 0.025 [0.020, 0.031] | 1.00 | 1.000 | 0.40 | 1.000 | 0.990 |
| 2. Covariance from the population-mean spectrum | 0.024 [0.019, 0.029] | 0.95 | 1.000 | 0.45 | 1.000 | 0.987 |
| 3. Covariance from one 13/3 power law + white noise | 0.026 [0.020, 0.032] | 0.95 | 1.000 | 0.50 | 1.000 | 0.988 |
| Timing model removed, exact covariance (Job 67) | 0.025 [0.020, 0.031] | 1.00 | 1.000 | 0.35 | 1.000 | 0.990 |
| Timing model removed, version 1 | 0.024 [0.019, 0.030] | 1.00 | 1.000 | 0.35 | 1.000 | 0.990 |

**Part A, 20 yr, twelve loudest (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Right among them | Same right/wrong as per bin |
|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.087 [0.073, 0.101] | 1.40 | 0.964 | 0.90 | 1.000 | 1.000 |
| Residuals, exact covariance (Job 67 'correlations kept') | 0.083 [0.071, 0.095] | 1.35 | 0.926 | 0.80 | 1.000 | 0.969 |
| 1. Covariance from this pulsar's own smooth spectrum | 0.079 [0.068, 0.090] | 1.35 | 0.926 | 0.80 | 1.000 | 0.967 |
| 2. Covariance from the population-mean spectrum | 0.082 [0.070, 0.093] | 1.40 | 0.929 | 0.75 | 1.000 | 0.965 |
| 3. Covariance from one 13/3 power law + white noise | 0.080 [0.069, 0.091] | 1.60 | 0.938 | 0.80 | 1.000 | 0.958 |
| Timing model removed, exact covariance (Job 67) | 0.081 [0.069, 0.095] | 1.35 | 0.926 | 0.80 | 1.000 | 0.966 |
| Timing model removed, version 1 | 0.080 [0.069, 0.091] | 1.35 | 0.926 | 0.80 | 1.000 | 0.967 |

**20 yr: variance per bin the fit assumes divided by the true value (twelve known), median over pulsar cases**

| Version | bin 1 | bin 3 | bin 5 | bin 7 | bin 9 | bin 11 | bin 13 | bin 15 | bin 17 | bin 19 | bin 21 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sm1 | 1.00 | 1.03 | 0.86 | 0.82 | 0.80 | 0.79 | 0.79 | 0.79 | 0.79 | 0.79 | 0.79 |
| sm2 | 0.98 | 1.01 | 0.85 | 0.81 | 0.79 | 0.79 | 0.78 | 0.78 | 0.78 | 0.78 | 0.78 |
| sm3 | 0.80 | 1.17 | 1.36 | 1.41 | 1.43 | 1.44 | 1.44 | 1.44 | 1.44 | 1.44 | 1.43 |

**Part B, 20 yr, detectable (20 skies)**

| Earth-term phases | Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Pulsars right per sky, mean | Standard deviation across skies |
|---|---|---|---|---|---|---|---|
| Independent phase per pulsar (Job 67 Part 1) | per bin | 0.025 [0.020, 0.031] | 1.00 | 1.000 | 0.40 | 3.40 | 1.76 |
| Independent phase per pulsar (Job 67 Part 1) | residuals, correlations kept | 0.026 [0.021, 0.033] | 1.00 | 1.000 | 0.40 | 3.55 | 1.85 |
| One phase shared by all pulsars | per bin | 0.026 [0.020, 0.033] | 0.85 | 1.000 | 0.50 | 3.45 | 2.09 |
| One phase shared by all pulsars | residuals, correlations kept | 0.026 [0.019, 0.034] | 0.90 | 1.000 | 0.45 | 3.50 | 2.37 |

**Part B, 20 yr, twelve loudest (20 skies)**

| Earth-term phases | Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Pulsars right per sky, mean | Standard deviation across skies |
|---|---|---|---|---|---|---|---|
| Independent phase per pulsar (Job 67 Part 1) | per bin | 0.087 [0.073, 0.101] | 1.40 | 0.964 | 0.90 | 11.70 | 4.47 |
| Independent phase per pulsar (Job 67 Part 1) | residuals, correlations kept | 0.083 [0.071, 0.095] | 1.35 | 0.926 | 0.80 | 11.20 | 3.82 |
| One phase shared by all pulsars | per bin | 0.082 [0.068, 0.097] | 1.20 | 0.958 | 0.85 | 11.10 | 4.66 |
| One phase shared by all pulsars | residuals, correlations kept | 0.084 [0.071, 0.098] | 1.45 | 0.966 | 0.80 | 11.35 | 4.12 |

Check 20 yr, Part B: this job's per-bin data against job54_common.setup with the shared phases, largest relative error 1.8e-14.

Checks 45 yr, Part A: per-bin flags or probabilities that differ between this run and Job 67's (same data): 0 of 5400; covariance built through time series against the closed form, largest relative error 5.5e-14.

**Part A, 45 yr, detectable (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Right among them | Same right/wrong as per bin |
|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.091 [0.064, 0.122] | 1.90 | 1.000 | 0.95 | 1.000 | 1.000 |
| Residuals, exact covariance (Job 67 'correlations kept') | 0.091 [0.066, 0.119] | 1.90 | 0.974 | 1.15 | 1.000 | 0.968 |
| 1. Covariance from this pulsar's own smooth spectrum | 0.089 [0.063, 0.118] | 1.90 | 0.974 | 0.90 | 1.000 | 0.969 |
| 2. Covariance from the population-mean spectrum | 0.085 [0.063, 0.109] | 1.70 | 1.000 | 0.85 | 1.000 | 0.966 |
| 3. Covariance from one 13/3 power law + white noise | 0.087 [0.062, 0.113] | 1.85 | 1.000 | 0.95 | 1.000 | 0.970 |
| Timing model removed, exact covariance (Job 67) | 0.093 [0.067, 0.121] | 1.80 | 1.000 | 1.10 | 1.000 | 0.968 |
| Timing model removed, version 1 | 0.091 [0.066, 0.117] | 1.95 | 0.974 | 0.90 | 1.000 | 0.970 |

**Part A, 45 yr, twelve loudest (20 skies, 2700 pulsar cases)**

| Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Right among them | Same right/wrong as per bin |
|---|---|---|---|---|---|---|
| Per bin (paper run) | 0.205 [0.173, 0.240] | 5.00 | 0.980 | 1.90 | 1.000 | 1.000 |
| Residuals, exact covariance (Job 67 'correlations kept') | 0.213 [0.179, 0.248] | 5.00 | 0.980 | 2.05 | 1.000 | 0.948 |
| 1. Covariance from this pulsar's own smooth spectrum | 0.210 [0.177, 0.244] | 4.70 | 0.979 | 1.80 | 1.000 | 0.951 |
| 2. Covariance from the population-mean spectrum | 0.205 [0.171, 0.241] | 4.45 | 0.978 | 1.65 | 1.000 | 0.935 |
| 3. Covariance from one 13/3 power law + white noise | 0.199 [0.164, 0.234] | 5.40 | 0.944 | 2.05 | 1.000 | 0.916 |
| Timing model removed, exact covariance (Job 67) | 0.213 [0.182, 0.246] | 5.15 | 0.971 | 1.90 | 1.000 | 0.949 |
| Timing model removed, version 1 | 0.208 [0.174, 0.244] | 4.80 | 0.979 | 1.85 | 1.000 | 0.956 |

**45 yr: variance per bin the fit assumes divided by the true value (twelve known), median over pulsar cases**

| Version | bin 1 | bin 5 | bin 9 | bin 13 | bin 17 | bin 21 | bin 25 | bin 29 | bin 33 | bin 37 | bin 41 | bin 45 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sm1 | 0.99 | 1.05 | 1.01 | 1.00 | 1.00 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 |
| sm2 | 0.98 | 1.07 | 0.99 | 0.99 | 1.00 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.98 |
| sm3 | 8.00 | 6.52 | 13.54 | 18.23 | 20.37 | 21.04 | 21.52 | 21.59 | 21.61 | 21.59 | 21.47 | 21.02 |

**Part B, 45 yr, detectable (20 skies)**

| Earth-term phases | Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Pulsars right per sky, mean | Standard deviation across skies |
|---|---|---|---|---|---|---|---|
| Independent phase per pulsar (Job 67 Part 1) | per bin | 0.091 [0.064, 0.122] | 1.90 | 1.000 | 0.95 | 12.35 | 9.73 |
| Independent phase per pulsar (Job 67 Part 1) | residuals, correlations kept | 0.091 [0.066, 0.119] | 1.90 | 0.974 | 1.15 | 12.25 | 8.81 |
| One phase shared by all pulsars | per bin | 0.089 [0.064, 0.118] | 1.85 | 0.946 | 0.95 | 12.00 | 8.94 |
| One phase shared by all pulsars | residuals, correlations kept | 0.088 [0.061, 0.118] | 2.05 | 0.951 | 1.05 | 11.85 | 9.53 |

**Part B, 45 yr, twelve loudest (20 skies)**

| Earth-term phases | Fit | Fraction right [95%] | Certified per sky, p = 0.1 | Right among them | Certified per sky, p = 0.01 | Pulsars right per sky, mean | Standard deviation across skies |
|---|---|---|---|---|---|---|---|
| Independent phase per pulsar (Job 67 Part 1) | per bin | 0.205 [0.173, 0.240] | 5.00 | 0.980 | 1.90 | 27.70 | 10.72 |
| Independent phase per pulsar (Job 67 Part 1) | residuals, correlations kept | 0.213 [0.179, 0.248] | 5.00 | 0.980 | 2.05 | 28.70 | 10.97 |
| One phase shared by all pulsars | per bin | 0.225 [0.193, 0.261] | 5.15 | 0.942 | 1.85 | 30.35 | 11.03 |
| One phase shared by all pulsars | residuals, correlations kept | 0.223 [0.191, 0.257] | 5.65 | 0.947 | 1.85 | 30.05 | 10.55 |

Check 45 yr, Part B: this job's per-bin data against job54_common.setup with the shared phases, largest relative error 4.3e-14.

Population spectrum 20 yr, known set 12: 200 skies; power law amplitude 2.506e+06 ns^2 at f = 1/T per unit f T, low cut-off 0.484/T; mean power below 0.5/T is 0.16 of bin 1.

Population spectrum 20 yr, known set det: 200 skies; power law amplitude 3.02e+06 ns^2 at f = 1/T per unit f T, low cut-off 0.486/T; mean power below 0.5/T is 0.16 of bin 1.

Population spectrum 45 yr, known set 12: 200 skies; power law amplitude 3.541e+07 ns^2 at f = 1/T per unit f T, low cut-off 0.500/T; mean power below 0.5/T is 0.00 of bin 1.

Population spectrum 45 yr, known set det: 200 skies; power law amplitude 3.946e+07 ns^2 at f = 1/T per unit f T, low cut-off 0.500/T; mean power below 0.5/T is 0.00 of bin 1.
