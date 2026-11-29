# Job 66 interim tables (HEAD 2fcd956)

Appended as each item of the revised order lands. Final report: JOB66.md.

## Part 0 checks (sent 01:50, 28 Nov)

**Check 1 (new code, old behaviour forced, sky 100, 45 yr): PASS.** 11,340 right/wrong flags, 0 differ from Job 61; largest difference in probability outside the window 2.3e-12; diagnostics identical.

**Check 2 (20 yr, skies 100-119, timing x1): PASS** (all within 0.01).

| Known set | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), Job 61 -> Job 66 |
|---|---|---|---|---|
| Detectable | 0.024 | 0.025 | +0.001 | 1.00 -> 1.00 |
| Twelve loudest | 0.084 | 0.087 | +0.003 | 1.40 -> 1.40 |
| Every candidate | 0.303 | 0.302 | -0.002 | 7.60 -> 8.25 |

**Check 3 (picture): PAPER_figures/paper_v2/check3_old_vs_new_template.png (+ .json).** Pulsar J1629-6902, sky 100, realistic sky, twelve loudest binaries known together (not one binary), timing x1. Columns 15, 20, 30, 45 yr; top log-posterior, bottom log-likelihood; grey Job 61 template, red full template.

| Span (yr) | Job 61 template: peak minus truth (pc) | Full template: peak minus truth (pc) | Largest frequency change of a known binary across the prior range (bins) |
|---|---|---|---|
| 15 | +446.5 (wrong) | +264.2 (wrong) | 1.48 |
| 20 | +311.2 (wrong) | +0.1 (right) | 1.97 |
| 30 | +458.8 (wrong) | +393.6 (wrong) | 2.95 |
| 45 | +497.3 (wrong) | +81.8 (wrong) | 5.96 |

**Grid (step of Job 61 / step of Job 66, per pulsar, 200 skies at 45 yr; 98 skies at 20 yr so far).**

| Span (yr) | Median | Mean | 90th percentile | Largest | Pulsars with a finer grid | Median grid points | Pulsars whose range reaches zero distance |
|---|---|---|---|---|---|---|---|
| 45 | 1.00 | 1.04 | 1.14 | 1.80 | 37% | 29,982 | 7.1% |
| 20 | 1.00 | 1.02 | 1.08 | 1.77 | 20% | 29,141 | 7.2% |

**Time (wall, whole run, 200 skies).**

| Run | Job 61 (3 workers) | Job 66 (4 workers) | Ratio |
|---|---|---|---|
| 45 yr main (every arm) | 794 s (4.0 s per sky) | 6,649 s (33 s per sky) | 8.4 |
| 20 yr main | 475 s (2.4 s per sky) | about 9 s per sky (check skies: 182 s for 20) | 3.8 |

**Cost by known set.** The template is built once per pulsar, binary by binary in rank order; smaller sets are snapshots. Share of the template work (candidates per pulsar: median 730 at 45 yr, 443 at 20 yr):

| Span (yr) | Up to twelve | Up to N = 30 | Up to N = 100 | Every candidate |
|---|---|---|---|---|
| 45 | 1.6% | 4.1% | 13.7% | 100% (86% is beyond N = 100) |
| 20 | 2.7% | 6.8% | 22.5% | 100% (78% is beyond N = 100) |

## 45 yr main, timing x1, 200 skies (first look; full tables follow)

| Known set | Right, Job 61 | Right, Job 66 | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|
| Detectable | 0.064 | 0.080 | 1.71 -> 1.83 | 0.965 -> 0.965 |
| Twelve loudest | 0.160 | 0.191 | 3.45 -> 4.20 | 0.974 -> 0.975 |
| Twelve loudest, unknown Earth terms removed | 0.275 | 0.327 | 8.80 -> 12.44 | 0.970 -> 0.971 |

## Item 1: 20 yr main, timing x1, 200 skies (run 1,626 s; Job 61: 475 s)

**20 yr, unknown Earth terms removed, timing t1**

| Known set | Skies | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 200 | (not in Job 61) | 0.024 | | -> 1.01 | -> 0.985 |
| 12 loudest | 200 | (not in Job 61) | 0.116 | | -> 2.08 | -> 0.971 |

**20 yr, full sky, timing t1**

| Known set | Skies | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 200 | 0.020 | 0.021 | +0.001 | 0.97 -> 0.97 | 0.985 -> 0.985 |
| Detectable at 5 | 200 | 0.015 | 0.015 | +0.000 | 0.99 -> 0.99 | 0.975 -> 0.975 |
| 1 loudest | 200 | 0.016 | 0.016 | +0.000 | 0.96 -> 0.96 | 0.974 -> 0.974 |
| 3 loudest | 200 | 0.024 | 0.025 | +0.001 | 0.95 -> 0.95 | 0.989 -> 0.989 |
| 7 loudest | 200 | 0.043 | 0.044 | +0.001 | 1.12 -> 1.12 | 0.991 -> 0.991 |
| 12 loudest | 200 | 0.067 | 0.069 | +0.002 | 1.29 -> 1.31 | 0.992 -> 0.992 |
| 30 loudest | 200 | 0.119 | 0.123 | +0.004 | 1.97 -> 2.02 | 0.980 -> 0.980 |
| 100 loudest | 200 | 0.207 | 0.211 | +0.003 | 4.16 -> 4.24 | 0.966 -> 0.962 |
| Every candidate | 200 | 0.287 | 0.289 | +0.002 | 7.74 -> 7.97 | 0.967 -> 0.964 |

CSV: PAPER_figures/paper_v2/table1_headline_vs_job61.csv (45 yr rows included).

## New skies at the NANOGrav 15-yr amplitude (03:18, 28 Nov)

gsmf_phi0_log10 = -2.18 (was -2.0), everything else unchanged; 200 skies, new seeds (job66_holo_gen.py, job66_data/holo_ng15). Amplitude at 1/yr, median over 200 skies of the gamma = 13/3 fit (job66_amp.py): 2.433e-15 (16-84% 2.30e-15 to 2.64e-15); old skies 3.068e-15. Runs: 20 yr 714 s, 45 yr 1,298 s. Share on old skies stored only for twelve and detectable.

**20 yr, timing x1** (old skies -> new skies)

| Known set | Binaries known per sky | Fraction right [95%], old | Fraction right [95%], new | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 1.62 -> 1.57 | 0.021 [0.019, 0.023] | 0.022 [0.020, 0.024] | 0.97 -> 1.00 | 0.46 -> 0.52 | 0.985 -> 0.970 | 0.182 -> 0.199 |
| 1 loudest | 1.00 -> 1.00 | 0.016 [0.015, 0.017] | 0.016 [0.015, 0.017] | 0.96 -> 0.97 | 0.45 -> 0.46 | 0.974 -> 0.979 | n/a -> 0.187 |
| 3 loudest | 3.00 -> 3.00 | 0.025 [0.023, 0.026] | 0.027 [0.025, 0.029] | 0.95 -> 1.03 | 0.59 -> 0.68 | 0.989 -> 0.976 | n/a -> 0.131 |
| 7 loudest | 7.00 -> 7.00 | 0.044 [0.041, 0.047] | 0.049 [0.046, 0.052] | 1.12 -> 1.11 | 0.69 -> 0.77 | 0.991 -> 0.991 | n/a -> 0.087 |
| 12 loudest | 12.00 -> 12.00 | 0.069 [0.064, 0.073] | 0.070 [0.066, 0.074] | 1.31 -> 1.34 | 0.81 -> 0.88 | 0.992 -> 0.974 | 0.060 -> 0.061 |
| 30 loudest | 30.00 -> 30.00 | 0.123 [0.117, 0.129] | 0.124 [0.117, 0.130] | 2.02 -> 2.10 | 1.01 -> 1.10 | 0.980 -> 0.969 | n/a -> 0.029 |
| 100 loudest | 100.00 -> 100.00 | 0.211 [0.202, 0.220] | 0.206 [0.197, 0.217] | 4.24 -> 4.46 | 1.72 -> 1.73 | 0.962 -> 0.956 | n/a -> 0.008 |

**45 yr, timing x1** (old skies -> new skies)

| Known set | Binaries known per sky | Fraction right [95%], old | Fraction right [95%], new | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 4.59 -> 4.30 | 0.080 [0.072, 0.090] | 0.078 [0.070, 0.087] | 1.84 -> 1.96 | 1.00 -> 1.11 | 0.965 -> 0.974 | 0.232 -> 0.256 |
| 1 loudest | 1.00 -> 1.00 | 0.017 [0.016, 0.019] | 0.019 [0.018, 0.021] | 0.94 -> 0.99 | 0.49 -> 0.54 | 0.974 -> 0.980 | n/a -> 0.344 |
| 3 loudest | 3.00 -> 3.00 | 0.043 [0.040, 0.047] | 0.045 [0.041, 0.049] | 1.18 -> 1.27 | 0.75 -> 0.85 | 0.992 -> 0.988 | n/a -> 0.269 |
| 7 loudest | 7.00 -> 7.00 | 0.109 [0.102, 0.117] | 0.115 [0.107, 0.123] | 2.11 -> 2.29 | 1.14 -> 1.25 | 0.974 -> 0.976 | n/a -> 0.191 |
| 12 loudest | 12.00 -> 12.00 | 0.191 [0.180, 0.202] | 0.198 [0.186, 0.210] | 4.20 -> 4.71 | 1.84 -> 2.10 | 0.975 -> 0.969 | 0.138 -> 0.143 |
| 30 loudest | 30.00 -> 30.00 | 0.388 [0.372, 0.403] | 0.400 [0.383, 0.416] | 16.89 -> 17.74 | 6.94 -> 7.33 | 0.969 -> 0.971 | n/a -> 0.078 |
| 100 loudest | 100.00 -> 100.00 | 0.659 [0.643, 0.675] | 0.665 [0.649, 0.681] | 52.60 -> 52.73 | 29.85 -> 29.71 | 0.979 -> 0.982 | n/a -> 0.026 |

CSV: PAPER_figures/paper_v2/table1_headline_ng15_amplitude.csv. Amplitudes of every sky set: job66_data/amp_*.json.

## Decisions of 28 Nov, 23:10 — everything that remains runs on the new skies

- Population: new skies only (`gsmf_phi0_log10 = −2.18`, amplitude 2.433e-15 at 1/yr, 200 skies in `job66_data/holo_ng15/`). Not regenerated.
- Old skies: no further runs. One table from data in hand (below): the "louder population" row of the robustness table.
- Queue started 23:15 (`job66_logs/ng_chain3.sh`, then `ng_chain4.sh`): a. 45-yr main, full; b. 30- and 15-yr main; c. figure; d. tables; e. shares data of Jobs 62/63; f. variants and array sizes; g. 100/200-yr spans.

### Old skies (louder population, amplitude 3.07e-15): headline rows, full template, timing ×1, 200 skies

File: `PAPER_figures/paper_v2/table_robustness_louder_population.csv` (made by `job66_oldtable.py`; no new runs). Share stored on these skies only for the twelve loudest and the detectable set.

**45 yr, old skies (3.07e-15)**

| Known set | Binaries known per sky | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 4.59 | 0.080 [0.072, 0.090] | 1.84 | 1.00 | 0.965 | 0.232 |
| 1 loudest | 1.00 | 0.017 [0.016, 0.019] | 0.94 | 0.49 | 0.974 | n/a |
| 3 loudest | 3.00 | 0.043 [0.040, 0.046] | 1.18 | 0.75 | 0.992 | n/a |
| 7 loudest | 7.00 | 0.109 [0.102, 0.117] | 2.11 | 1.14 | 0.974 | n/a |
| 12 loudest | 12.00 | 0.191 [0.181, 0.201] | 4.20 | 1.84 | 0.975 | 0.138 |
| 30 loudest | 30.00 | 0.388 [0.372, 0.403] | 16.89 | 6.94 | 0.969 | n/a |
| 100 loudest | 100.00 | 0.659 [0.643, 0.673] | 52.60 | 29.85 | 0.979 | n/a |

**20 yr, old skies (3.07e-15)**

| Known set | Binaries known per sky | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 1.62 | 0.021 [0.019, 0.023] | 0.97 | 0.46 | 0.985 | 0.182 |
| 1 loudest | 1.00 | 0.016 [0.015, 0.017] | 0.96 | 0.45 | 0.974 | n/a |
| 3 loudest | 3.00 | 0.025 [0.023, 0.026] | 0.95 | 0.59 | 0.989 | n/a |
| 7 loudest | 7.00 | 0.044 [0.041, 0.046] | 1.12 | 0.69 | 0.991 | n/a |
| 12 loudest | 12.00 | 0.069 [0.064, 0.073] | 1.31 | 0.81 | 0.992 | 0.060 |
| 30 loudest | 30.00 | 0.123 [0.116, 0.130] | 2.02 | 1.01 | 0.980 | n/a |
| 100 loudest | 100.00 | 0.211 [0.202, 0.220] | 4.24 | 1.72 | 0.962 | n/a |

## Item a (new skies): 45-yr main, full — finished 00:44, 29 Nov; run 5,306 s

200 skies, 135 pulsars, full template. "of 135" = pulsars right per sky. ×1 rows for the detectable set and N = 1–100 reproduce the earlier new-sky run exactly. Detectable per sky: median 4 (10th–90th 2–6, mean 4.30); 1.0% of skies have none. File: `PAPER_figures/paper_v2/table1_headline.csv` (`job66_analysis.py`).

| Span | Timing | Known | Known per sky, median (10th–90th) | Fraction right [95%] | of 135 | Certified per sky, p = 0.1 | right among them | Certified per sky, p = 0.01 | right among them |
|---|---|---|---|---|---|---|---|---|---|
| 45 yr | ×1 | detectable set (SNR ≥ 3) | 4 (2–6) | 0.078 [0.070, 0.087] | 10.6 | 1.96 | 0.974 | 1.11 | 0.996 |
| 45 yr | ×1 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.031 [0.027, 0.035] | 4.2 | 1.17 | 0.983 | 0.62 | 0.984 |
| 45 yr | ×1 | 1 loudest | 1 (1–1) | 0.019 [0.018, 0.020] | 2.6 | 0.99 | 0.980 | 0.54 | 0.981 |
| 45 yr | ×1 | 3 loudest | 3 (3–3) | 0.045 [0.041, 0.049] | 6.1 | 1.27 | 0.988 | 0.85 | 1.000 |
| 45 yr | ×1 | 7 loudest | 7 (7–7) | 0.115 [0.107, 0.123] | 15.5 | 2.29 | 0.976 | 1.25 | 0.996 |
| 45 yr | ×1 | 12 loudest | 12 (12–12) | 0.198 [0.186, 0.210] | 26.7 | 4.71 | 0.969 | 2.10 | 1.000 |
| 45 yr | ×1 | 30 loudest | 30 (30–30) | 0.400 [0.383, 0.416] | 53.9 | 17.74 | 0.971 | 7.33 | 0.997 |
| 45 yr | ×1 | 100 loudest | 100 (100–100) | 0.665 [0.649, 0.679] | 89.7 | 52.73 | 0.982 | 29.71 | 0.999 |
| 45 yr | ×1 | every candidate | 550 (529–572) | 0.823 [0.811, 0.834] | 111.1 | 85.36 | 0.987 | 60.40 | 0.999 |
| 45 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 45 yr | ×10 | detectable set (SNR ≥ 3) | 4 (2–6) | 0.117 [0.103, 0.130] | 15.7 | 3.36 | 0.973 | 1.92 | 1.000 |
| 45 yr | ×10 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.039 [0.033, 0.045] | 5.3 | 1.31 | 0.989 | 0.74 | 0.993 |
| 45 yr | ×10 | 1 loudest | 1 (1–1) | 0.021 [0.019, 0.022] | 2.8 | 0.99 | 0.985 | 0.58 | 0.991 |
| 45 yr | ×10 | 3 loudest | 3 (3–3) | 0.061 [0.056, 0.067] | 8.2 | 1.49 | 0.987 | 1.05 | 1.000 |
| 45 yr | ×10 | 7 loudest | 7 (7–7) | 0.180 [0.167, 0.192] | 24.3 | 4.91 | 0.971 | 2.45 | 1.000 |
| 45 yr | ×10 | 12 loudest | 12 (12–12) | 0.300 [0.283, 0.316] | 40.5 | 12.25 | 0.977 | 5.63 | 0.997 |
| 45 yr | ×10 | 30 loudest | 30 (30–30) | 0.542 [0.523, 0.562] | 73.2 | 37.35 | 0.977 | 20.80 | 0.999 |
| 45 yr | ×10 | 100 loudest | 100 (100–100) | 0.780 [0.764, 0.794] | 105.3 | 77.19 | 0.987 | 55.17 | 0.999 |
| 45 yr | ×10 | every candidate | 550 (529–572) | 0.893 [0.883, 0.902] | 120.6 | 103.68 | 0.991 | 84.53 | 0.999 |
| 45 yr | perfect | detectable set (SNR ≥ 3) | 4 (2–6) | 0.118 [0.105, 0.132] | 16.0 | 3.44 | 0.972 | 1.95 | 1.000 |
| 45 yr | perfect | detectable set at SNR ≥ 5 | 1 (0–3) | 0.039 [0.033, 0.044] | 5.2 | 1.30 | 0.989 | 0.76 | 0.993 |
| 45 yr | perfect | 1 loudest | 1 (1–1) | 0.020 [0.019, 0.022] | 2.7 | 0.99 | 0.985 | 0.60 | 0.992 |
| 45 yr | perfect | 3 loudest | 3 (3–3) | 0.062 [0.057, 0.068] | 8.4 | 1.49 | 0.987 | 1.05 | 1.000 |
| 45 yr | perfect | 7 loudest | 7 (7–7) | 0.182 [0.169, 0.194] | 24.5 | 5.02 | 0.969 | 2.45 | 1.000 |
| 45 yr | perfect | 12 loudest | 12 (12–12) | 0.302 [0.285, 0.318] | 40.8 | 12.62 | 0.977 | 5.80 | 0.997 |
| 45 yr | perfect | 30 loudest | 30 (30–30) | 0.545 [0.525, 0.564] | 73.6 | 37.83 | 0.977 | 21.12 | 0.998 |
| 45 yr | perfect | 100 loudest | 100 (100–100) | 0.780 [0.764, 0.794] | 105.3 | 77.71 | 0.987 | 55.63 | 0.999 |
| 45 yr | perfect | every candidate | 550 (529–572) | 0.893 [0.883, 0.902] | 120.5 | 103.86 | 0.991 | 85.09 | 0.999 |
| 45 yr | ×1 | detectable set (SNR ≥ 3), unknown Earth terms removed | 4 (2–6) | 0.119 [0.106, 0.133] | 16.1 | 3.23 | 0.988 | 1.75 | 1.000 |
| 45 yr | ×1 | 12 loudest, unknown Earth terms removed | 12 (12–12) | 0.331 [0.314, 0.348] | 44.6 | 12.11 | 0.976 | 5.25 | 0.999 |
